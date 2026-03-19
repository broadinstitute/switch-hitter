#!/usr/bin/env python3
"""Analyze and visualize switch error results.

Produces stratified analyses and figures from the aggregated switch
error summary. Reads the merged summary TSV (with ancestry data) and
generates publication-quality figures.

Usage:
    python analyze_switch_errors.py \
        --summary switch_error_summary.tsv \
        --all-results all_compare_results.tsv \
        --switcherror-bed switcherror_positions.bed.gz \
        --output-dir figures/
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


def plot_switch_error_by_ancestry(merged: pd.DataFrame, ancestry_col: str, output_dir: Path):
    """Violin plot of switch error rate by genetic ancestry group."""
    fig, ax = plt.subplots(figsize=(10, 6))
    order = merged.groupby(ancestry_col)["switch_error_rate"].median().sort_values().index
    sns.violinplot(data=merged, x=ancestry_col, y="switch_error_rate",
                   order=order, inner="box", ax=ax)
    ax.set_xlabel("Genetic Ancestry Group")
    ax.set_ylabel("Switch Error Rate")
    ax.set_title("Switch Error Rate by Genetic Ancestry Group")
    plt.tight_layout()
    fig.savefig(output_dir / "switch_error_by_ancestry.png", dpi=150)
    plt.close(fig)
    print("  -> switch_error_by_ancestry.png", file=sys.stderr)


def plot_switch_error_by_afr_fraction(merged: pd.DataFrame, output_dir: Path):
    """Scatter/box plot of switch error rate vs AFR admixture fraction."""
    afr_col = None
    for c in merged.columns:
        if "afr" in c.lower() and "ancestry" in c.lower():
            afr_col = c
            break

    if not afr_col:
        print("  WARNING: No AFR ancestry fraction column found, skipping", file=sys.stderr)
        return

    # Scatter plot with regression line
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))

    ax = axes[0]
    ax.scatter(merged[afr_col], merged["switch_error_rate"], alpha=0.3, s=5)
    # Fit and plot regression line
    mask = merged[[afr_col, "switch_error_rate"]].dropna().index
    if len(mask) > 10:
        z = np.polyfit(merged.loc[mask, afr_col], merged.loc[mask, "switch_error_rate"], 1)
        p = np.poly1d(z)
        x_line = np.linspace(merged[afr_col].min(), merged[afr_col].max(), 100)
        ax.plot(x_line, p(x_line), "r-", linewidth=2, label=f"slope={z[0]:.4f}")
        ax.legend()
    ax.set_xlabel("AFR Ancestry Fraction")
    ax.set_ylabel("Switch Error Rate")
    ax.set_title("Switch Error Rate vs. AFR Fraction")

    # Binned box plot
    ax = axes[1]
    merged["afr_bin"] = pd.cut(merged[afr_col], bins=[0, 0.2, 0.4, 0.6, 0.8, 1.0])
    sns.boxplot(data=merged, x="afr_bin", y="switch_error_rate", ax=ax)
    ax.set_xlabel("AFR Ancestry Fraction (binned)")
    ax.set_ylabel("Switch Error Rate")
    ax.set_title("Switch Error Rate by AFR Fraction Bin")
    plt.xticks(rotation=45)

    plt.tight_layout()
    fig.savefig(output_dir / "switch_error_by_afr_fraction.png", dpi=150)
    plt.close(fig)
    print("  -> switch_error_by_afr_fraction.png", file=sys.stderr)


def plot_switch_error_by_chrom(all_results: pd.DataFrame, output_dir: Path):
    """Box plot of switch error rate by chromosome."""
    if "chrom" not in all_results.columns:
        print("  WARNING: No chrom column, skipping chromosome plot", file=sys.stderr)
        return

    # Compute per-sample per-chrom rate
    switch_col = None
    pairs_col = None
    for c in all_results.columns:
        cl = c.lower()
        if "switch" in cl and "rate" not in cl and "flip" not in cl:
            switch_col = c
        if "assess" in cl or ("all" in cl and "pair" in cl):
            pairs_col = c

    if not switch_col or not pairs_col:
        print("  WARNING: Cannot detect rate columns for per-chrom plot", file=sys.stderr)
        return

    all_results["per_chrom_rate"] = all_results[switch_col] / all_results[pairs_col]
    all_results["chrom"] = all_results["chrom"].astype(int)

    fig, ax = plt.subplots(figsize=(14, 6))
    chrom_order = sorted(all_results["chrom"].unique())
    sns.boxplot(data=all_results, x="chrom", y="per_chrom_rate",
                order=chrom_order, ax=ax)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel("Switch Error Rate")
    ax.set_title("Switch Error Rate by Chromosome")
    plt.tight_layout()
    fig.savefig(output_dir / "switch_error_by_chrom.png", dpi=150)
    plt.close(fig)
    print("  -> switch_error_by_chrom.png", file=sys.stderr)


def plot_genomic_distribution(bed_path: Path, output_dir: Path):
    """Heatmap of switch error density across genome in 1Mb bins."""
    try:
        errors = pd.read_csv(
            bed_path, sep="\t", compression="gzip",
            names=["chrom", "start", "end", "sample_id"],
            header=None
        )
    except Exception as e:
        print(f"  WARNING: Could not load BED file: {e}", file=sys.stderr)
        return

    if errors.empty:
        print("  WARNING: BED file is empty, skipping genomic distribution", file=sys.stderr)
        return

    errors["mb_bin"] = errors["start"] // 1_000_000

    # Count errors per chrom per 1Mb bin, normalized by sample count
    n_samples = errors["sample_id"].nunique()
    hotspots = errors.groupby(["chrom", "mb_bin"]).size().reset_index(name="n_errors")
    hotspots["errors_per_sample"] = hotspots["n_errors"] / n_samples

    # Plot top chromosomes
    fig, axes = plt.subplots(4, 1, figsize=(16, 12), sharex=False)

    # Select a few chromosomes to display
    chroms_to_plot = ["chr1", "chr6", "chr11", "chr20"]
    available_chroms = hotspots["chrom"].unique()
    chroms_to_plot = [c for c in chroms_to_plot if c in available_chroms]
    if not chroms_to_plot:
        chroms_to_plot = list(available_chroms[:4])

    for ax, chrom in zip(axes, chroms_to_plot):
        chrom_data = hotspots[hotspots["chrom"] == chrom].sort_values("mb_bin")
        ax.bar(chrom_data["mb_bin"], chrom_data["errors_per_sample"], width=1, color="steelblue")
        ax.set_ylabel("Errors/sample")
        ax.set_title(chrom)

    axes[-1].set_xlabel("Genomic Position (Mb)")
    plt.suptitle("Switch Error Genomic Distribution (1Mb bins)", fontsize=14)
    plt.tight_layout()
    fig.savefig(output_dir / "switch_error_genomic_distribution.png", dpi=150)
    plt.close(fig)
    print("  -> switch_error_genomic_distribution.png", file=sys.stderr)


def plot_block_n50(merged: pd.DataFrame, ancestry_col: str, output_dir: Path):
    """ECDF of block N50 by ancestry group."""
    n50_col = None
    for c in merged.columns:
        if "n50" in c.lower():
            n50_col = c
            break

    if not n50_col:
        print("  WARNING: No block N50 column found, skipping", file=sys.stderr)
        return

    fig, ax = plt.subplots(figsize=(10, 6))
    for group in sorted(merged[ancestry_col].dropna().unique()):
        data = merged[merged[ancestry_col] == group][n50_col].dropna()
        if len(data) > 0:
            sorted_data = np.sort(data)
            ecdf = np.arange(1, len(sorted_data) + 1) / len(sorted_data)
            ax.plot(sorted_data, ecdf, label=group)

    ax.set_xlabel("Block N50 (bp)")
    ax.set_ylabel("Cumulative Proportion")
    ax.set_title("Phase Block N50 by Ancestry Group")
    ax.set_xscale("log")
    ax.legend()
    plt.tight_layout()
    fig.savefig(output_dir / "block_n50_by_ancestry.png", dpi=150)
    plt.close(fig)
    print("  -> block_n50_by_ancestry.png", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description="Analyze and visualize switch error results")
    parser.add_argument("--summary", required=True, type=Path,
                        help="Per-sample switch error summary TSV (with ancestry)")
    parser.add_argument("--all-results", required=True, type=Path,
                        help="All per-sample per-chromosome results TSV")
    parser.add_argument("--switcherror-bed", type=Path, default=None,
                        help="Gzipped BED of switch error positions")
    parser.add_argument("--output-dir", required=True, type=Path,
                        help="Output directory for figures")
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)

    print("Loading data...", file=sys.stderr)
    merged = pd.read_csv(args.summary, sep="\t", dtype={"sample_id": str})
    all_results = pd.read_csv(args.all_results, sep="\t", dtype={"sample_id": str})

    # Detect ancestry group column
    ancestry_col = None
    for c in merged.columns:
        if "ancestry" in c.lower() and "group" in c.lower():
            ancestry_col = c
            break

    print("Generating figures...", file=sys.stderr)

    # 1. Switch error by ancestry group
    if ancestry_col and "switch_error_rate" in merged.columns:
        plot_switch_error_by_ancestry(merged, ancestry_col, args.output_dir)
    else:
        print("  Skipping ancestry group plot (missing columns)", file=sys.stderr)

    # 2. Switch error by AFR fraction
    if "switch_error_rate" in merged.columns:
        plot_switch_error_by_afr_fraction(merged, args.output_dir)

    # 3. Switch error by chromosome
    plot_switch_error_by_chrom(all_results, args.output_dir)

    # 4. Genomic distribution
    if args.switcherror_bed and args.switcherror_bed.exists():
        plot_genomic_distribution(args.switcherror_bed, args.output_dir)

    # 5. Block N50
    if ancestry_col:
        plot_block_n50(merged, ancestry_col, args.output_dir)

    # Summary stats to JSON
    if "switch_error_rate" in merged.columns:
        stats = {
            "n_samples": int(len(merged)),
            "median_switch_error_rate": float(merged["switch_error_rate"].median()),
            "mean_switch_error_rate": float(merged["switch_error_rate"].mean()),
            "std_switch_error_rate": float(merged["switch_error_rate"].std()),
            "min_switch_error_rate": float(merged["switch_error_rate"].min()),
            "max_switch_error_rate": float(merged["switch_error_rate"].max()),
        }

        if ancestry_col:
            stats["by_ancestry"] = {}
            for group, gdf in merged.groupby(ancestry_col):
                stats["by_ancestry"][str(group)] = {
                    "n": int(len(gdf)),
                    "mean": float(gdf["switch_error_rate"].mean()),
                    "median": float(gdf["switch_error_rate"].median()),
                    "std": float(gdf["switch_error_rate"].std()) if len(gdf) > 1 else 0.0,
                }

        with open(args.output_dir / "summary_stats.json", "w") as f:
            json.dump(stats, f, indent=2)
        print("  -> summary_stats.json", file=sys.stderr)

    print("Analysis complete.", file=sys.stderr)


if __name__ == "__main__":
    main()
