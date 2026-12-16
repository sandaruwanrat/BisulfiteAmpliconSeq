"""Run the methylpy workflow and write bisulfite amplicon results."""

from datetime import datetime
from pathlib import Path
import re
import shlex
import subprocess

from .utils import get_bed_name, parse_master, plot_amplicon, write_log

CONTEXTS = (
    ("CG", re.compile(r"CG[ATCG]")),
    ("CHG", re.compile(r"C[ATC]G")),
    ("CHH", re.compile(r"C[ATC][ATC]")),
)


def _format_command(command):
    """Quote command arguments for logging on Python 3.7 and later."""
    return " ".join(shlex.quote(argument) for argument in command)


def initialize_output_files(output_dir):
    """Create the result tables with their original headers."""
    headers = {
        "output_matrix.txt": "amplicon\tcontext\tpercentage\tsites\treads\tstrand",
        "stats_conversion.txt": "genotype\tconversion rate",
        "stats_coverage.txt": (
            "amplicon\tstrand\t#totalCytosines\t#reportedCytosines\t"
            "%reportedCytosines\ttotalReads\tcoverage"
        ),
    }
    for filename, header in headers.items():
        (output_dir / filename).write_text(header + "\n")


def run_methylpy(arguments, log, verbose=False, detail_log=None):
    """Run a methylpy command and preserve its diagnostic output."""
    command = ["methylpy", *map(str, arguments)]
    write_log(log, f"\t{_format_command(command)}", verbose)
    try:
        if detail_log is None:
            subprocess.run(command, check=True)
        else:
            with detail_log.open("w") as handle:
                subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True)
    except subprocess.CalledProcessError as exc:
        message = f"methylpy {command[1]} failed with exit code {exc.returncode}."
        if detail_log is not None:
            message += f" See {detail_log}."
        raise RuntimeError(message) from exc


def run_build_reference(fasta_file, reference_prefix, processors, log, verbose):
    run_methylpy([
        "build-reference", "--num-procs", processors, "--input-files", fasta_file,
        "--output-prefix", reference_prefix, "--aligner", "bowtie2",
    ], log, verbose)
    if not reference_index_exists(reference_prefix):
        raise RuntimeError(f"Bowtie2 index is incomplete for {fasta_file}")


def reference_index_exists(reference_prefix):
    """Check for a complete forward and reverse Bowtie2 index."""
    shards = ("1", "2", "3", "4", "rev.1", "rev.2")
    return any(
        all(
            Path(f"{reference_prefix}_{direction}.{shard}.{extension}").is_file()
            for direction in ("f", "r")
            for shard in shards
        )
        for extension in ("bt2", "bt2l")
    )


def run_single_end_pipeline(sample, fastq_file, reference_prefix, fasta_file,
                            processors, output_dir, log, verbose):
    run_methylpy([
        "single-end-pipeline", "--read-files", fastq_file, "--sample", sample,
        "--forward-ref", f"{reference_prefix}_f", "--reverse-ref", f"{reference_prefix}_r",
        "--ref-fasta", fasta_file, "--num-procs", processors, "--min-cov", 3,
        "--remove-chr-prefix", "False", "--pbat", "False",
        "--adapter-seq", "CTGTCTCTTATACACATCT", "--compress-output", "False",
        "--path-to-output", output_dir,
    ], log, verbose, output_dir / f"mpy_er_{sample}.txt")


def filter_bam(sample, bam_file, filtered_prefix, fasta_file, minimum_ch_sites,
               threshold, log, verbose):
    run_methylpy([
        "bam-quality-filter", "--input-file", bam_file, "--output-file", filtered_prefix,
        "--ref-fasta", fasta_file, "--min-num-ch", minimum_ch_sites,
        "--max-mch-level", threshold,
    ], log, verbose, filtered_prefix.parent / f"filter_er_{sample}.txt")


def call_methylation_state(sample, filtered_bam, fasta_file, processors, output_dir,
                           log, verbose):
    run_methylpy([
        "call-methylation-state", "--input-file", filtered_bam, "--sample", sample,
        "--ref-fasta", fasta_file, "--num-procs", processors, "--min-cov", 3,
        "--remove-chr-prefix", "False", "--compress-output", "False",
        "--paired-end", "False", "--path-to-output", output_dir,
    ], log, verbose, output_dir / f"cms_er_{sample}.txt")


def cal_cytosine_cov(bed_file, fasta_file, log):
    """Count uppercase C and G bases in the reference intervals."""
    command = ["bedtools", "getfasta", "-fi", str(fasta_file), "-bed", str(bed_file), "-fo", "-"]
    write_log(log, f"\t{_format_command(command)}")
    result = subprocess.run(command, check=True, stdout=subprocess.PIPE, text=True)
    sequence = "".join(line for line in result.stdout.splitlines() if not line.startswith(">"))
    return sequence.count("C"), sequence.count("G")


def process_strand(allc_file, bed_file, strand, log):
    """Aggregate methylated reads, total reads, and sites by context in a BED region."""
    bed_rows = []
    with allc_file.open() as handle:
        for row_number, line in enumerate(handle, start=1):
            fields = line.split()
            if len(fields) < 6 or fields[2] != strand:
                continue
            chromosome, position, _, context, methylated, reads = fields[:6]
            bed_rows.append(
                f"{chromosome}\t{int(position) - 1}\t{position}\t{row_number}\t.\t"
                f"{strand}\t{context}\t{methylated}\t{reads}\n"
            )

    command = ["bedtools", "intersect", "-wa", "-a", "-", "-b", str(bed_file)]
    write_log(log, f"\t{_format_command(command)} (strand {strand})")
    overlaps = subprocess.run(command, input="".join(bed_rows), stdout=subprocess.PIPE,
                              text=True, check=True).stdout.splitlines()

    context_rows = []
    for context_name, pattern in CONTEXTS:
        methylated = reads = sites = 0
        for line in overlaps:
            fields = line.split("\t")
            if pattern.search(fields[6]):
                methylated += int(fields[7])
                reads += int(fields[8])
                sites += 1
        if reads > 0:
            context_rows.append((context_name, f"{methylated / reads:.6g}", sites, reads))
        else:
            context_rows.append((context_name, "0", 0, 0))
    return context_rows


def cal_cov_stats(fasta_file, sample, reference_dir, output_dir, log):
    """Append methylation and coverage results for one sample."""
    allc_file = output_dir / f"allc_{sample}.tsv"
    if not allc_file.is_file():
        raise FileNotFoundError(f"AllC file not found: {allc_file}")

    matrix_path = output_dir / "output_matrix.txt"
    coverage_path = output_dir / "stats_coverage.txt"
    with matrix_path.open("a") as matrix, coverage_path.open("a") as coverage:
        for amplicon in get_bed_name(fasta_file):
            bed_file = reference_dir / f"{amplicon}.bed"
            if not bed_file.is_file():
                raise FileNotFoundError(f"BED file not found for {sample}: {bed_file}")

            plus_total, minus_total = cal_cytosine_cov(bed_file, fasta_file, log)
            label = f"{amplicon}_{sample}"
            for strand, strand_name, total_cytosines in (
                ("+", "plus", plus_total), ("-", "minus", minus_total)
            ):
                rows = process_strand(allc_file, bed_file, strand, log)
                for context, percentage, sites, reads in rows:
                    print(label, context, percentage, sites, reads, strand, sep="\t", file=matrix)

                reported_cytosines = sum(row[2] for row in rows)
                total_reads = sum(row[3] for row in rows)
                reported_percentage = 100 * reported_cytosines / total_cytosines if total_cytosines else 0
                mean_coverage = total_reads / reported_cytosines if reported_cytosines else 0
                print(label, strand_name, total_cytosines, reported_cytosines,
                      f"{reported_percentage:.2f}", total_reads, f"{mean_coverage:.2f}",
                      sep="\t", file=coverage)


def main(*, reads_dir, reference_dir, master_file, output_dir, minimum_ch_sites,
         threshold, processors, verbose=False):
    """Run analysis from explicit inputs and return the resolved output path."""
    reads_dir = Path(reads_dir).resolve()
    reference_dir = Path(reference_dir).resolve()
    master_file = Path(master_file).resolve()
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    with (output_dir / "amplicon_seq.log").open("w") as log:
        write_log(log, f"Starting run at {datetime.now():%I:%M:%S}\n"
                  f"Input_reads_dir = {reads_dir}\nReference_dir = {reference_dir}\n"
                  f"Output_dir = {output_dir}\nMaster file = {master_file}\n"
                  f"Minimum number of CH sites for filtering = {minimum_ch_sites}\n"
                  f"Threshold for filtering reads = {threshold}\nNumber of processors = {processors}",
                  verbose)
        initialize_output_files(output_dir)

        for sample, reference in parse_master(master_file):
            write_log(log, f"Processing {sample}", verbose)
            fasta_file = reference_dir / f"{reference}.fa"
            if not fasta_file.is_file():
                raise FileNotFoundError(f"Reference FASTA not found for {sample}: {fasta_file}")
            reference_prefix = fasta_file.with_name(f"{fasta_file.stem}_methylpy")
            if not reference_index_exists(reference_prefix):
                run_build_reference(fasta_file, reference_prefix, processors, log, verbose)

            bam_file = output_dir / f"{sample}_processed_reads.bam"
            if bam_file.is_file():
                write_log(log, f"\tReusing alignment BAM for {sample}: {bam_file}", verbose)
            else:
                fastq_file = reads_dir / f"{sample}.fastq.gz"
                if not fastq_file.is_file():
                    raise FileNotFoundError(f"FASTQ file not found for {sample}: {fastq_file}")
                run_single_end_pipeline(sample, fastq_file, reference_prefix, fasta_file,
                                        processors, output_dir, log, verbose)
                if not bam_file.is_file():
                    raise FileNotFoundError(f"Alignment BAM not found for {sample}: {bam_file}")

            filtered_prefix = output_dir / f"{sample}_filtered_reads"
            filter_bam(sample, bam_file, filtered_prefix, fasta_file, minimum_ch_sites,
                       threshold, log, verbose)
            filtered_bam = output_dir / f"{sample}_filtered_reads.bam"
            if not filtered_bam.is_file():
                raise FileNotFoundError(f"Filtered BAM not found for {sample}: {filtered_bam}")

            call_methylation_state(sample, filtered_bam, fasta_file, processors, output_dir, log, verbose)
            write_log(log, "\tCalculating methylation and coverage statistics", verbose)
            cal_cov_stats(fasta_file, sample, reference_dir, output_dir, log)

        write_log(log, "\tPlotting output matrix results", verbose)
        plot_amplicon(reference_dir, output_dir)
        write_log(log, "Analysis pipeline completed successfully!", verbose)

    print(f"Results saved to: {output_dir}")
    return output_dir
