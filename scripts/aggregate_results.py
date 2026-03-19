#!/usr/bin/env python3
"""Aggregate per-sample per-chromosome WhatsHap compare results.

Combines individual TSV files into a single table, joins with ancestry
data, and produces per-sample summary statistics.

Usage:
    python aggregate_results.py \
        --input-dir results/ \
        --ancestry-file ancestry_fractions.tsv \
        --output-dir output/
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def load_compare_tsvs(input_dir: Path) -> pd.DataFrame:
    """Load and concatenate all *_compare.tsv files."""
    files = sorted(input_dir.glob("*_compare.tsv"))
    if not files:
        print(f"ERROR: No *_compare.tsv files found in {input_dir}", file=sys.stderr)
        sys.exit(1)

    print(f"Loading {len(files)} compare TSV files...", file=sys.stderr)
    dfs = []
    for f in files:
        df = pd.read_csv(f, sep="\t")
        # Extract sample_id and chrom from filename if not in columns
        if "sample_id" not in df.columns:
            parts = f.stem.split("_")
            # Expected: {sample_id}_chr{chrom}_compare
            df["sample_id"] = parts[0]
            df["chrom"] = parts[1].replace("chr", "")
        dfs.append(df)

    return pd.concat(dfs, ignore_index=True)


def compute_per_sample_summary(df: pd.DataFrame) -> pd.DataFrame:
    """Compute per-sample switch error rate across all chromosomes."""
    # Detect whatshap output column names
    switch_col = None
    pairs_col = None
    hamming_col = None
    blockn50_col = None

    for c in df.columns:
        cl = c.lower().replace(" ", "_")
        if "switch" in cl and "flip" not in cl:
            if "rate" not in cl:
                switch_col = c
        if "assess" in cl or ("all" in cl and "pair" in cl):
            pairs_col = c
        if "hamming" in cl and "rate" not in cl:
            hamming_col = c
        if "n50" in cl:
            blockn50_col = c

    if not switch_col or not pairs_col:
        print(f"WARNING: Could not auto-detect switch/pairs columns from: {list(df.columns)}", file=sys.stderr)
        print("Returning raw data without summary aggregation", file=sys.stderr)
        return df

    print(f"Using columns: switch_errors='{switch_col}', assessed_pairs='{pairs_col}'", file=sys.stderr)

    agg_dict = {
        switch_col: "sum",
        pairs_col: "sum",
        "chrom": "nunique",
    }
    if "common_het_count" in df.columns:
        agg_dict["common_het_count"] = "sum"
    if hamming_col:
        agg_dict[hamming_col] = "sum"

    summary = df.groupby("sample_id").agg(**{
        "total_switch_errors": (switch_col, "sum"),
        "total_assessed_pairs": (pairs_col, "sum"),
        "chromosomes_evaluated": ("chrom", "nunique"),
        **({"total_common_hets": ("common_het_count", "sum")} if "common_het_count" in df.columns else {}),
    }).reset_index()

    summary["switch_error_rate"] = summary["total_switch_errors"] / summary["total_assessed_pairs"]

    if blockn50_col:
        # Weighted mean block N50 across chromosomes
        n50_summary = df.groupby("sample_id").agg(
            mean_block_n50=(blockn50_col, "mean")
        ).reset_index()
        summary = summary.merge(n50_summary, on="sample_id")

    return summary


def main():
    parser = argparse.ArgumentParser(description="Aggregate switch error analysis results")
    parser.add_argument("--input-dir", required=True, type=Path,
                        help="Directory containing *_compare.tsv files")
    parser.add_argument("--ancestry-file", required=True, type=Path,
                        help="TSV with per-sample ancestry fractions")
    parser.add_argument("--output-dir", required=True, type=Path,
                        help="Output directory for aggregated results")
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)

    # Load results
    results = load_compare_tsvs(args.input_dir)
    results.to_csv(args.output_dir / "all_compare_results.tsv", sep="\t", index=False)
    print(f"Combined results: {len(results)} rows", file=sys.stderr)

    # Per-sample summary
    summary = compute_per_sample_summary(results)

    # Join ancestry
    ancestry = pd.read_csv(args.ancestry_file, sep="\t", dtype={"sample_id": str})
    summary["sample_id"] = summary["sample_id"].astype(str)
    ancestry["sample_id"] = ancestry["sample_id"].astype(str)
    merged = summary.merge(ancestry, on="sample_id", how="left")
    merged.to_csv(args.output_dir / "switch_error_summary.tsv", sep="\t", index=False)
    print(f"Per-sample summary: {len(merged)} samples", file=sys.stderr)

    # QC flags
    if "total_common_hets" in merged.columns:
        flagged = merged[merged["total_common_hets"] < 5000 * merged["chromosomes_evaluated"]]
        flagged[["sample_id", "total_common_hets", "chromosomes_evaluated"]].to_csv(
            args.output_dir / "qc_flags.tsv", sep="\t", index=False
        )
        print(f"QC flagged: {len(flagged)} samples with low het counts", file=sys.stderr)

    # Top-line summary stats
    if "switch_error_rate" in merged.columns:
        stats = {
            "n_samples": int(len(merged)),
            "median_switch_error_rate": float(merged["switch_error_rate"].median()),
            "mean_switch_error_rate": float(merged["switch_error_rate"].mean()),
            "std_switch_error_rate": float(merged["switch_error_rate"].std()),
            "q25_switch_error_rate": float(merged["switch_error_rate"].quantile(0.25)),
            "q75_switch_error_rate": float(merged["switch_error_rate"].quantile(0.75)),
        }

        # By ancestry group if available
        ancestry_col = None
        for c in merged.columns:
            if "ancestry" in c.lower() and "group" in c.lower():
                ancestry_col = c
                break

        if ancestry_col:
            by_ancestry = merged.groupby(ancestry_col)["switch_error_rate"].agg(
                ["mean", "median", "std", "count"]
            ).to_dict(orient="index")
            stats["by_ancestry_group"] = {
                k: {kk: float(vv) if not np.isnan(vv) else None for kk, vv in v.items()}
                for k, v in by_ancestry.items()
            }

        with open(args.output_dir / "summary_stats.json", "w") as f:
            json.dump(stats, f, indent=2)
        print(f"Summary stats written", file=sys.stderr)

    print("Aggregation complete.", file=sys.stderr)


if __name__ == "__main__":
    main()
