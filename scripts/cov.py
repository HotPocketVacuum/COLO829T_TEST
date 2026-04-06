# cov.py - samtools depth wrapper, per-chromosome statistics, and TSV output

import logging
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd


def get_chromosomes_from_header(cram: str, samtools: str, log: logging.Logger) -> list[str]:
    """Parse @SQ lines from the CRAM header and return sequence names."""
    cmd = [samtools, "view", "-H", cram]
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)

    chroms: list[str] = []
    for line in result.stdout.splitlines():
        if line.startswith("@SQ"):
            parts = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
            if "SN" in parts:
                chroms.append(parts["SN"])

    if not chroms:
        raise RuntimeError("no @SQ lines found in CRAM header")
    log.info("%d chromosomes found in header", len(chroms))
    return chroms


def run_samtools_depth(
    cram: str, reference: str, chrom: str,
    min_mapq: int, min_baseq: int, threads: int,
    samtools: str, out_path: Path, log: logging.Logger,
) -> None:
    """Run samtools depth for one chromosome and write output to out_path.

    Uses -a to include zero-coverage positions so breadth stats are accurate.
    """
    cmd = [
        samtools, "depth",
        "-a",               # report all positions including zero coverage
        "-r", chrom,
        "-q", str(min_baseq),
        "-Q", str(min_mapq),
        "--reference", reference,
        "--threads", str(threads),
        cram,
    ]
    with open(out_path, "w") as fh:
        result = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"samtools depth failed for {chrom}: {result.stderr.strip()}")


def compute_stats(depth_file: Path, chrom: str, log: logging.Logger) -> dict:
    """Read a samtools depth file and return summary statistics for chrom."""
    try:
        df = pd.read_csv(
            depth_file, sep="\t", header=None,
            names=["chrom", "pos", "depth"],
            dtype={"chrom": str, "pos": np.int64, "depth": np.int64},
        )
    except Exception as exc:
        raise RuntimeError(f"failed to parse depth file {depth_file}: {exc}") from exc

    if df.empty:
        log.warning("no depth data for %s", chrom)
        return {
            "chromosome": chrom, "length_bp": 0,
            "mean_depth": 0.0, "median_depth": 0.0, "std_depth": 0.0,
            "min_depth": 0, "max_depth": 0,
            "pct_covered_1x": 0.0, "pct_covered_10x": 0.0,
            "pct_covered_20x": 0.0, "pct_covered_30x": 0.0,
        }

    depths = df["depth"].values
    return {
        "chromosome":      chrom,
        "length_bp":       int(len(depths)),
        "mean_depth":      float(np.mean(depths)),
        "median_depth":    float(np.median(depths)),
        "std_depth":       float(np.std(depths)),
        "min_depth":       int(depths.min()),
        "max_depth":       int(depths.max()),
        "pct_covered_1x":  float(np.mean(depths >= 1)  * 100),
        "pct_covered_10x": float(np.mean(depths >= 10) * 100),
        "pct_covered_20x": float(np.mean(depths >= 20) * 100),
        "pct_covered_30x": float(np.mean(depths >= 30) * 100),
    }


COLUMN_ORDER: list[str] = [
    "chromosome", "length_bp", "mean_depth", "median_depth", "std_depth",
    "min_depth", "max_depth",
    "pct_covered_1x", "pct_covered_10x", "pct_covered_20x", "pct_covered_30x",
]


def write_tsv(stats_list: list[dict], out_path: Path, log: logging.Logger) -> pd.DataFrame:
    """Write per-chromosome stats to a TSV file and return the DataFrame."""
    df = pd.DataFrame(stats_list, columns=COLUMN_ORDER)
    df.to_csv(out_path, sep="\t", index=False, float_format="%.4f")
    log.info("TSV: %s", out_path)
    return df