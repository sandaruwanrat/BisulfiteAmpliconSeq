#!/usr/bin/env python3
"""Command-line entry point for bisulfite amplicon sequencing analysis."""

import argparse
from pathlib import Path
import subprocess
import sys
import time

from . import bsa_runner
from .utils import timestamp_fn


def cli(argv=None):
    """Parse and validate inputs, then run the analysis."""
    parser = argparse.ArgumentParser(
        description="Analyze Bisulfite Amplicon sequencing reads - map reads using methylpy, generate allC files, report methylation percentage, coverage,stats, and plots."
    )
    parser.add_argument("-S", "--sequences", type=Path, required=True,
                        help="Directory containing <sample>.fastq.gz reads.")
    parser.add_argument("-F", "--files", type=Path, required=True,
                        help="Directory containing reference FASTA and BED files.")
    parser.add_argument("-M", "--master", type=Path, required=True,
                        help="Master file : Tab-separated sample names and reference .fa filenames.")
    parser.add_argument("-o", "--output", type=Path,
                        help="Output directory (default: output_<timestamp>).")
    parser.add_argument("-n", "--numberOfCHSites", type=int, default=5,
                        help="Minimum CH sites per read for mCH filtering (default: 5).")
    parser.add_argument("-t", "--threshold", type=float, default=0.95,
                        help="Maximum mCH fraction (default: 0.95). Use 101 to disable.")
    parser.add_argument("-p", "--processors", type=int, default=2,
                        help="Number of processors for methylpy (default: 2).")
    parser.add_argument("-v", "--verbose", action="store_true",
                        help="Echo pipeline log messages to standard error.")
    args = parser.parse_args(argv)

    if not args.sequences.is_dir():
        parser.error(f"Reads directory does not exist: {args.sequences}")
    if not args.files.is_dir():
        parser.error(f"Reference directory does not exist: {args.files}")
    if not args.master.is_file():
        parser.error(f"Master file does not exist: {args.master}")

    start_time = time.monotonic()
    try:
        bsa_runner.main(
            reads_dir=args.sequences,
            reference_dir=args.files,
            master_file=args.master,
            output_dir=args.output or Path(f"output_{timestamp_fn()}"),
            minimum_ch_sites=args.numberOfCHSites,
            threshold=args.threshold,
            processors=args.processors,
            verbose=args.verbose,
        )
    except (OSError, RuntimeError, subprocess.CalledProcessError, ImportError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    print("Analysis pipeline End")
    print(f"Elapsed time: {time.monotonic() - start_time:.4f} seconds")
    return 0


if __name__ == "__main__":
    raise SystemExit(cli())
