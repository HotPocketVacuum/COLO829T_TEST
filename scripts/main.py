#!/usr/bin/env python3
# main.py - per-base CRAM coverage analysis
#
# Usage:
#   python main.py -c sample.cram -r reference.fa -o output_dir/
#   python main.py --help

import argparse
import logging
import sys
from pathlib import Path

from val import check_tool, validate_inputs
from cov import get_chromosomes_from_header, run_samtools_depth, compute_stats, write_tsv
from plots import render_all


def setup_logging(log_path: Path) -> logging.Logger:
    """Log to stdout and to a file in the output directory."""
    fmt = "%(asctime)s [%(levelname)s] %(message)s"
    datefmt = "%Y-%m-%dT%H:%M:%S"
    handlers = [
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(log_path),
    ]
    logging.basicConfig(level=logging.INFO, format=fmt, datefmt=datefmt, handlers=handlers)
    return logging.getLogger("cram_coverage")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Define and parse command-line arguments."""
    parser = argparse.ArgumentParser(
        prog="main.py",
        description="Per-base coverage statistics for each chromosome in a CRAM file.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-c", "--cram",      required=True, help="input CRAM file")
    parser.add_argument("-r", "--reference", required=True, help="reference FASTA (.fa/.fasta)")
    parser.add_argument("-o", "--outdir",    required=True, help="output directory")
    parser.add_argument("--min-mapq", type=int, default=0,  metavar="INT", help="min mapping quality")
    parser.add_argument("--min-baseq", type=int, default=0, metavar="INT", help="min base quality")
    parser.add_argument("--threads",  type=int, default=8,  metavar="INT", help="samtools threads")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Run the coverage pipeline."""
    args   = parse_args(argv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    log = setup_logging(outdir / "run.log")
    log.info("cram: %s", args.cram)
    log.info("ref:  %s", args.reference)
    log.info("out:  %s", args.outdir)

    try:
        samtools = check_tool("samtools")
    except RuntimeError as exc:
        log.error("%s", exc)
        return 1

    try:
        validate_inputs(args, log)
    except (FileNotFoundError, ValueError) as exc:
        log.error("%s", exc)
        return 1

    depth_dir = outdir / "depth_files"
    depth_dir.mkdir(exist_ok=True)

    try:
        chromosomes = get_chromosomes_from_header(args.cram, samtools, log)
    except RuntimeError as exc:
        log.error("%s", exc)
        return 1

    stats_list: list[dict] = []
    failed:     list[str]  = []

    for chrom in chromosomes:
        depth_file = depth_dir / f"{chrom}.depth.tsv"
        try:
            run_samtools_depth(
                cram=args.cram, reference=args.reference, chrom=chrom,
                min_mapq=args.min_mapq, min_baseq=args.min_baseq,
                threads=args.threads, samtools=samtools,
                out_path=depth_file, log=log,
            )
            stats = compute_stats(depth_file, chrom, log)
            stats_list.append(stats)
            log.info("%s  mean=%.1fx  >=1x=%.1f%%  >=20x=%.1f%%",
                     chrom, stats["mean_depth"],
                     stats["pct_covered_1x"], stats["pct_covered_20x"])
        except RuntimeError as exc:
            log.error("failed %s: %s", chrom, exc)
            failed.append(chrom)
        finally:
            if depth_file.exists():
                depth_file.unlink()

    if not stats_list:
        log.error("no chromosomes processed")
        return 1

    if failed:
        log.warning("failed: %s", ", ".join(failed))

    try:
        depth_dir.rmdir()
    except OSError:
        pass

    tsv_path = outdir / "coverage_summary.tsv"
    try:
        summary_df = write_tsv(stats_list, tsv_path, log)
    except Exception as exc:
        log.error("failed to write TSV: %s", exc)
        return 1

    render_all(summary_df, outdir, log)

    log.info("done - %d chromosomes, mean depth %.1fx", len(stats_list), summary_df["mean_depth"].mean())
    log.info("log saved: %s", outdir / "run.log")
    return 0


if __name__ == "__main__":
    sys.exit(main())