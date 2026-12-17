# BisulfiteAmpliconSeq

BisulfiteAmpliconSeq analyzes single-end bisulfite amplicon sequencing reads. It uses methylpy to trim and align reads, filter alignments by CH methylation, and call methylation at individual cytosines. It reports methylation and coverage for CG, CHG, and CHH contexts and creates a barplot and output a PDF for each amplicon.

Version 0.1.0 uses Python 3.7.12, methylpy 1.4.3, Cutadapt 1.18, and Bowtie2 2.4.5 in the locked container environment. The examples target Linux x86-64.

<img src="https://github.com/user-attachments/assets/d57f001a-c34d-428f-954c-8b51ab77a97a" alt="Bisulfite AmpliconSeq analysis Workflow" style="width:50%; height:auto;">

## Install with Conda

On Linux x86-64, create an environment using the [Bioconda package](https://anaconda.org/bioconda/bisulfiteampliconseq).

```bash
conda create -n bsas --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda bisulfiteampliconseq=0.1.0
conda activate bsas
BisulfiteAmpliconseq --help
```

## Prepare the inputs

```text
analysis/
├── reads/
│   ├── sample_1.fastq.gz
│   └── sample_2.fastq.gz
├── reference/
│   ├── target_loci_ref1.fa
|   ├── target_loci_ref2.fa
│   └── amplicon_A.bed
|   └── amplicon_B.bed
|   └── amplicon_C.bed
|   └── amplicon_D.bed
└── master.txt
```

The master file pairs a sample name with its reference FASTA filename. Separate the columns with a tab.

```text
sample_1	target_loci_ref.fa
sample_2	target_loci_ref.fa
sample_3	target_loci_ref.fa
```

- Name each gzip-compressed FASTQ `<sample>.fastq.gz`.
- Provide one `<amplicon_id>.bed` file per FASTA record. For a FASTA header starting with `>amplicon_one`, use `amplicon_one.bed` with `amplicon_one` in its first column. Use zero-based, half-open BED coordinates.
- Give the pipeline write access to the reference directory so it can create Bowtie2 and FASTA indexes. It also needs write access to the output directory.

From `analysis/`, run the installed command.

```bash
BisulfiteAmpliconseq -S reads -F reference -M master.tsv -o results
```

## Docker

### Build the image

Clone the release and download the published Conda package into `dist/noarch/`. The Dockerfile installs the exact dependencies in `runtime-linux-64.lock` and the package archive from that directory.

```bash
git clone --branch v0.1.0 --depth 1 \
  https://github.com/sandaruwanrat/BisulfiteAmpliconSeq.git
cd BisulfiteAmpliconSeq

mkdir -p dist/noarch
curl -fL \
  https://conda.anaconda.org/bioconda/noarch/bisulfiteampliconseq-0.1.0-pyhdfd78af_0.conda \
  -o dist/noarch/bisulfiteampliconseq-0.1.0-pyhdfd78af_0.conda

docker build --platform linux/amd64 -t bisulfiteampliconseq:0.1.0 .
docker run --rm --platform linux/amd64 bisulfiteampliconseq:0.1.0 --help
```

### Run the pipeline

From `analysis/`, bind the current directory to `/data` inside the container. The image starts `BisulfiteAmpliconseq` with the arguments after the image name.

```bash
docker run --rm --platform linux/amd64 --user "$(id -u):$(id -g)" \
  -v "$PWD:/data" -w /data \
  bisulfiteampliconseq:0.1.0 \
  -S reads -F reference -M master.tsv -o results
```

## Apptainer

### Build the SIF

From the repository root on the machine with the Docker image, save the archive under the filename used by `bisulfiteampliconseq.def`.

```bash
docker save -o bisulfiteampliconseq-docker.tar bisulfiteampliconseq:0.1.0
```

Put the `.tar` and `.def` files together on a Linux x86-64 host with Apptainer. Run the build from that directory. The command below uses Apptainer's `--fakeroot` build mode.

```bash
apptainer build --fakeroot bisulfiteampliconseq.sif bisulfiteampliconseq.def
apptainer run bisulfiteampliconseq.sif --help
```

### Run the pipeline

From `analysis/`, bind the data directory and use the path to your SIF.

```bash
apptainer run --cleanenv --bind "$PWD:/data" --pwd /data \
  /path/to/bisulfiteampliconseq.sif \
  -S reads -F reference -M master.tsv -o results
```

To work interactively, open a shell with the same bind mount.

```bash
apptainer shell --cleanenv --bind "$PWD:/data" --pwd /data \
  /path/to/bisulfiteampliconseq.sif
```

Inside the shell, run `BisulfiteAmpliconseq -S reads -F reference -M master.tsv -o results`. For both Docker and Apptainer, the `results/` directory is written under `analysis/` on the host.

## Command-line options

| Flag | Purpose | Default |
| --- | --- | --- |
| `-S`, `--sequences` | Directory of `<sample>.fastq.gz` files | Required |
| `-F`, `--files` | Directory of reference FASTA and BED files | Required |
| `-M`, `--master` | Tab-separated sample and reference filename pairs | Required |
| `-o`, `--output` | Output directory | `output_<timestamp>` |
| `-n`, `--numberOfCHSites` | Minimum number of CH sites per read for methylation filtering | `5` |
| `-t`, `--threshold` | Maximum methylated CH fraction. Use `101` to disable this threshold. | `0.95` |
| `-p`, `--processors` | Number of processors passed to methylpy | `2` |
| `-v`, `--verbose` | Echo pipeline log messages to standard error | Off |

The runner reuses existing Bowtie2 indexes and processed BAMs. Use a fresh output directory after changing a sample's reads and a fresh reference directory after changing a FASTA.

## Outputs

| File | Contents |
| --- | --- |
| `<sample>_processed_reads.bam` | Aligned reads before CH methylation filtering |
| `<sample>_filtered_reads.bam` | Alignments retained after filtering |
| `allc_<sample>.tsv` | Per-site methylation calls and read counts |
| `output_matrix.txt` | Methylation fractions, site counts, and read counts by amplicon, sample, context, and strand. The `percentage` column stores fractions from 0 to 1. |
| `stats_coverage.txt` | Reference and reported cytosine counts, proportion of reference cytosines reported as a percentage, and mean coverage by strand |
| `<amplicon>_plot.pdf` | Plus-strand methylation percentages with Wilson 95% confidence intervals for groups with coverage |
| `stats_conversion.txt` | Conversion-rate table header. Version 0.1.0 writes the header only. |
| `amplicon_seq.log` and `*_er_<sample>.txt` | Pipeline log and per-sample diagnostics from the methylpy steps |

## License

Distributed under the [MIT License](LICENSE).
