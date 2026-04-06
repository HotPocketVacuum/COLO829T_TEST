# plots.py — matplotlib figures for per-chromosome coverage statistics

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _chrom_sort_key(name: str) -> tuple:
    """Return a sort key for natural genomic chromosome ordering."""
    order = {str(i): i for i in range(1, 23)}
    order.update({"X": 23, "Y": 24, "M": 25, "MT": 25})
    stripped = name.replace("chr", "")
    return (order.get(stripped, 99), name)


def _sort_df(df: pd.DataFrame) -> pd.DataFrame:
    """Return df sorted by chromosome in natural genomic order."""
    return df.sort_values("chromosome", key=lambda s: s.map(_chrom_sort_key))


def _split_groups(df: pd.DataFrame) -> tuple:
    """Split df into canonical chroms, random contigs, and unplaced/other."""
    canonical_names = {f"chr{i}" for i in list(range(1, 23)) + ["X", "Y", "M", "MT"]}
    is_canonical = df["chromosome"].isin(canonical_names)
    is_random    = df["chromosome"].str.contains("_random", na=False)
    canonical = df[is_canonical]
    random    = df[is_random]
    other     = df[~is_canonical & ~is_random]
    return canonical, random, other


def _save_three(canonical, random, other, out_stem, plot_fn):
    """Save three PNGs — one per group — given a plotting function."""
    groups = [
        (canonical, out_stem.parent / f"{out_stem.name}_canonical.png", "canonical chromosomes"),
        (random,    out_stem.parent / f"{out_stem.name}_random.png",    "random contigs"),
        (other,     out_stem.parent / f"{out_stem.name}_other.png",     "unplaced / other"),
    ]
    saved = []
    for gdf, path, label in groups:
        if gdf.empty:
            continue
        sdf = _sort_df(gdf)
        plot_fn(sdf, path, label)
        saved.append(path)
    return saved


def plot_mean_depth(df: pd.DataFrame, outdir: Path) -> list[Path]:
    """Bar chart of mean depth — linear and log+1 scale, split into three groups each.

    Also saves no-chrM variants of the canonical plots.
    """
    canonical, random, other = _split_groups(df)
    canonical_no_chrM = canonical[~canonical["chromosome"].isin({"chrM", "chrMT"})]
    genome_mean = df["mean_depth"].mean()
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    def _plot_linear(sdf, path, label):
        fig, ax = plt.subplots(figsize=(max(8, len(sdf) * 0.45), 5))
        ax.bar(range(len(sdf)), sdf["mean_depth"], color=colors[0])
        ax.axhline(genome_mean, color=colors[1], linewidth=1.5, linestyle="--",
                   label=f"overall mean: {genome_mean:.1f}x")
        ax.set_xticks(range(len(sdf)))
        ax.set_xticklabels(sdf["chromosome"], rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("Mean Depth (x)", fontsize=10)
        ax.set_title(f"Mean Depth — {label}", fontsize=11)
        ax.legend(fontsize=8)
        ax.grid(axis="y", linestyle=":", alpha=0.5)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)

    def _plot_log(sdf, path, label):
        fig, ax = plt.subplots(figsize=(max(8, len(sdf) * 0.45), 5))
        ax.bar(range(len(sdf)), sdf["mean_depth"] + 1, color=colors[0])
        ax.axhline(genome_mean + 1, color=colors[1], linewidth=1.5, linestyle="--",
                   label=f"overall mean: {genome_mean:.1f}x")
        ax.set_yscale("log")
        ax.set_xticks(range(len(sdf)))
        ax.set_xticklabels(sdf["chromosome"], rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("Mean Depth +1 (log scale)", fontsize=10)
        ax.set_title(f"Mean Depth log+1 — {label}", fontsize=11)
        ax.legend(fontsize=8)
        ax.grid(axis="y", linestyle=":", alpha=0.5)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)

    saved = []
    saved += _save_three(canonical, random, other, outdir / "mean_depth",     _plot_linear)
    saved += _save_three(canonical, random, other, outdir / "mean_depth_log", _plot_log)

    # no-chrM canonical variants so autosomes and sex chromosomes are readable
    if not canonical_no_chrM.empty:
        sdf = _sort_df(canonical_no_chrM)
        p = outdir / "mean_depth_canonical_no_chrM.png"
        _plot_linear(sdf, p, "canonical chromosomes (no chrM)")
        saved.append(p)
        p = outdir / "mean_depth_log_canonical_no_chrM.png"
        _plot_log(sdf, p, "canonical chromosomes (no chrM)")
        saved.append(p)

    return saved


def plot_coverage_breadth(df: pd.DataFrame, outdir: Path) -> list[Path]:
    """Grouped bar chart of coverage breadth at 1x/10x/20x/30x, split into three groups."""
    canonical, random, other = _split_groups(df)
    thresholds = ["pct_covered_1x", "pct_covered_10x", "pct_covered_20x", "pct_covered_30x"]
    labels     = [">= 1x", ">= 10x", ">= 20x", ">= 30x"]
    colors     = plt.rcParams["axes.prop_cycle"].by_key()["color"][:4]
    width      = 0.2

    def _plot(sdf, path, label):
        x = np.arange(len(sdf))
        fig, ax = plt.subplots(figsize=(max(8, len(sdf) * 0.5), 5))
        for i, (col, lbl, color) in enumerate(zip(thresholds, labels, colors)):
            ax.bar(x + i * width, sdf[col], width, label=lbl, color=color)
        ax.set_xticks(x + width * 1.5)
        ax.set_xticklabels(sdf["chromosome"], rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("Bases Covered (%)", fontsize=10)
        ax.set_title(f"Coverage Breadth — {label}", fontsize=11)
        ax.set_ylim(0, 105)
        ax.legend(fontsize=8, loc="lower right")
        ax.grid(axis="y", linestyle=":", alpha=0.5)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)

    return _save_three(canonical, random, other, outdir / "coverage_breadth", _plot)


def plot_depth_distribution(df: pd.DataFrame, outdir: Path) -> list[Path]:
    """Mean +/- SD scatter with median overlay — linear and log+1 scale, split into three groups each.

    Also saves no-chrM variants of the canonical plots.
    """
    canonical, random, other = _split_groups(df)
    canonical_no_chrM = canonical[~canonical["chromosome"].isin({"chrM", "chrMT"})]
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    def _plot_linear(sdf, path, label):
        x = np.arange(len(sdf))
        fig, ax = plt.subplots(figsize=(max(8, len(sdf) * 0.45), 5))
        ax.errorbar(x, sdf["mean_depth"], yerr=sdf["std_depth"],
                    fmt="o", color=colors[0], ecolor="gray",
                    elinewidth=1.2, capsize=3, markersize=5, label="mean +/- SD")
        ax.scatter(x, sdf["median_depth"], marker="D", s=30,
                   color=colors[1], zorder=5, label="median")
        ax.set_xticks(x)
        ax.set_xticklabels(sdf["chromosome"], rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("Depth (x)", fontsize=10)
        ax.set_title(f"Depth Distribution — {label}", fontsize=11)
        ax.legend(fontsize=8)
        ax.grid(axis="y", linestyle=":", alpha=0.5)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)

    def _plot_log(sdf, path, label):
        x = np.arange(len(sdf))
        fig, ax = plt.subplots(figsize=(max(8, len(sdf) * 0.45), 5))
        mean_vals   = sdf["mean_depth"] + 1
        median_vals = sdf["median_depth"] + 1
        # clip lower error bar so it stays positive in log space
        err_lo = np.minimum(sdf["std_depth"], mean_vals - 1)
        err_hi = sdf["std_depth"]
        ax.errorbar(x, mean_vals, yerr=[err_lo, err_hi],
                    fmt="o", color=colors[0], ecolor="gray",
                    elinewidth=1.2, capsize=3, markersize=5, label="mean +/- SD")
        ax.scatter(x, median_vals, marker="D", s=30,
                   color=colors[1], zorder=5, label="median")
        ax.set_yscale("log")
        ax.set_xticks(x)
        ax.set_xticklabels(sdf["chromosome"], rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("Depth +1 (log scale)", fontsize=10)
        ax.set_title(f"Depth Distribution log+1 — {label}", fontsize=11)
        ax.legend(fontsize=8)
        ax.grid(axis="y", linestyle=":", alpha=0.5)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)

    saved = []
    saved += _save_three(canonical, random, other, outdir / "depth_distribution",     _plot_linear)
    saved += _save_three(canonical, random, other, outdir / "depth_distribution_log", _plot_log)

    # no-chrM canonical variants so autosomes and sex chromosomes are readable
    if not canonical_no_chrM.empty:
        sdf = _sort_df(canonical_no_chrM)
        p = outdir / "depth_distribution_canonical_no_chrM.png"
        _plot_linear(sdf, p, "canonical chromosomes (no chrM)")
        saved.append(p)
        p = outdir / "depth_distribution_log_canonical_no_chrM.png"
        _plot_log(sdf, p, "canonical chromosomes (no chrM)")
        saved.append(p)

    return saved


def plot_chromosome_length(df: pd.DataFrame, outdir: Path) -> list[Path]:
    """Horizontal bar chart of chromosome lengths, split into three groups."""
    canonical, random, other = _split_groups(df)
    color = plt.rcParams["axes.prop_cycle"].by_key()["color"][0]

    def _plot(sdf, path, label):
        fig, ax = plt.subplots(figsize=(7, max(4, len(sdf) * 0.3)))
        ax.barh(range(len(sdf)), sdf["length_bp"] / 1e6, color=color)
        ax.set_yticks(range(len(sdf)))
        ax.set_yticklabels(sdf["chromosome"], fontsize=7)
        ax.set_xlabel("Length (Mbp)", fontsize=10)
        ax.set_title(f"Chromosome Lengths — {label}", fontsize=11)
        ax.grid(axis="x", linestyle=":", alpha=0.5)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)

    return _save_three(canonical, random, other, outdir / "chromosome_lengths", _plot)


def render_all(df: pd.DataFrame, outdir: Path, log) -> None:
    """Render all plots into outdir, one set of three PNGs per figure type."""
    for func in [plot_mean_depth, plot_coverage_breadth,
                 plot_depth_distribution, plot_chromosome_length]:
        try:
            paths = func(df, outdir)
            for p in paths:
                log.info("plot: %s", p.name)
        except Exception as exc:
            log.warning("%s failed: %s", func.__name__, exc)