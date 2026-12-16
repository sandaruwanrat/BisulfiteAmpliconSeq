"""File, logging, and plotting helpers for the BSA workflow."""

from datetime import datetime
from inspect import signature
from pathlib import Path
import re
import sys


def timestamp_fn():
    return datetime.now().strftime("%Y_%m_%d_%H_%M_%S")


def write_log(log, message, verbose=False):
    print(message, file=log, flush=True)
    if verbose:
        print(message, file=sys.stderr)


def parse_master(master_file):
    """Yield sample names and reference file stems from the master TSV."""
    with Path(master_file).open() as handle:
        for line in handle:
            match = re.match(r"(\S+)\t(\S+)\.fa", line.strip())
            if match:
                yield match.group(1), match.group(2)


def get_bed_name(fasta_file):
    """Read amplicon IDs from the first field of each FASTA header."""
    amplicons = []
    with Path(fasta_file).open() as handle:
        for line in handle:
            match = re.match(r"^>(\S+)", line.strip())
            if match:
                amplicons.append(match.group(1))
    return amplicons


def get_amplicon_list(ref_dir):
    """Return distinct amplicon IDs in reference-file order."""
    return list(dict.fromkeys(
        amplicon
        for fasta_file in Path(ref_dir).glob("*.fa")
        for amplicon in get_bed_name(fasta_file)
    ))


def cal_wilson_CI(output_dir):
    """Load plus-strand results and calculate Wilson 95% confidence intervals."""
    import pandas as pd
    from statsmodels.stats.proportion import proportion_confint

    matrix = pd.read_csv(Path(output_dir) / "output_matrix.txt", sep="\t")
    plus_strand = matrix.loc[matrix["strand"] == "+"].copy()
    plus_strand["Per"] = plus_strand["percentage"] * 100
    plus_strand["lower"] = float("nan")
    plus_strand["upper"] = float("nan")

    covered = plus_strand["reads"] > 0
    read_counts = plus_strand.loc[covered, "reads"]
    methylated_counts = plus_strand.loc[covered, "percentage"] * read_counts
    lower, upper = proportion_confint(methylated_counts, read_counts, method="wilson")
    plus_strand.loc[covered, "lower"] = lower * 100
    plus_strand.loc[covered, "upper"] = upper * 100
    return plus_strand


def plot_amplicon(ref_dir, output_dir):
    """Save a plus-strand methylation PDF for each amplicon with results."""
    from matplotlib.figure import Figure
    import seaborn as sns

    amplicons = get_amplicon_list(ref_dir)
    plot_data = cal_wilson_CI(output_dir)
    if not amplicons or plot_data.empty:
        return

    # Match known FASTA IDs so underscores in sample names are retained.
    prefixes = "|".join(re.escape(amplicon) for amplicon in sorted(amplicons, key=len, reverse=True))
    plot_data["Amp"] = plot_data["amplicon"].str.extract(rf"^({prefixes})_", expand=False)
    contexts = ["CG", "CHG", "CHH"]
    palette = ["#EE3624", "#42A9DF", "#00A850"]
    # Older Seaborn supplies the bar width internally. Use its default for the offsets.
    width = 0.8
    if "errorbar" in signature(sns.barplot).parameters:
        interval_options = {"errorbar": None}
    else:
        interval_options = {"ci": None}

    for amplicon in amplicons:
        subset = plot_data.loc[plot_data["Amp"] == amplicon]
        if subset.empty:
            continue

        figure = Figure(figsize=(10, 6))
        axes = figure.subplots()
        labels = subset["amplicon"].unique()
        positions = {label: index for index, label in enumerate(labels)}
        sns.barplot(data=subset, x="amplicon", y="Per", hue="context", order=labels,
                    hue_order=contexts, palette=palette, ax=axes, **interval_options)

        for index, context in enumerate(contexts):
            group = subset.loc[(subset["context"] == context) & (subset["reads"] > 0)]
            offset = (index - 1) * width / len(contexts)
            axes.errorbar(
                x=group["amplicon"].map(positions) + offset,
                y=group["Per"],
                yerr=[(group["Per"] - group["lower"]).clip(lower=0),
                      (group["upper"] - group["Per"]).clip(lower=0)],
                fmt="none", capsize=4, color="black", elinewidth=1,
            )

        axes.axhline(0, color="black", linewidth=1)
        axes.set(ylim=(0, 100), ylabel="Percentage", xlabel=f"Amplicon : {amplicon}")
        axes.tick_params(axis="x", labelrotation=90)
        axes.legend(title="Context")
        figure.tight_layout()
        figure.savefig(Path(output_dir) / f"{amplicon}_plot.pdf", bbox_inches="tight")
