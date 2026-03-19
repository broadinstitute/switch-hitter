#!/usr/bin/env python3
"""Build sample manifest for switch error analysis.

Generates a TSV linking sample IDs to their truth VCF paths,
evaluation callset availability, and ancestry fractions.

Usage:
    python build_manifest.py \
        --truth-base-path gs://your-bucket/truth/ \
        --ancestry-file ancestry_fractions.tsv \
        --output manifest.tsv
"""

import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd


def list_truth_samples(truth_base_path: str) -> list[str]:
    """List sample IDs that have truth output directories."""
    result = subprocess.run(
        ["gsutil", "ls", truth_base_path + "/"],
        capture_output=True, text=True, check=True
    )
    sample_ids = []
    for line in result.stdout.strip().split("\n"):
        line = line.rstrip("/")
        sample_id = line.split("/")[-1]
        if sample_id and sample_id.isdigit():
            sample_ids.append(sample_id)
    return sorted(sample_ids)


def check_truth_vcf_exists(truth_base_path: str, sample_id: str) -> bool:
    """Check that the expected truth VCF exists for a sample."""
    vcf_path = f"{truth_base_path}/{sample_id}/variants_snv.vcf.gz"
    result = subprocess.run(
        ["gsutil", "ls", vcf_path],
        capture_output=True, text=True
    )
    return result.returncode == 0


def check_eval_sample(sample_id: str, eval_vcf_path: str) -> bool:
    """Check that a sample exists in the evaluation phased VCF header."""
    result = subprocess.run(
        ["bcftools", "query", "-l", eval_vcf_path],
        capture_output=True, text=True
    )
    if result.returncode != 0:
        return False
    samples = set(result.stdout.strip().split("\n"))
    return sample_id in samples


def main():
    parser = argparse.ArgumentParser(description="Build switch error analysis sample manifest")
    parser.add_argument("--truth-base-path", required=True,
                        help="GCS base path for truth callset directories (one per sample)")
    parser.add_argument("--ancestry-file", required=True,
                        help="TSV with per-sample ancestry fractions")
    parser.add_argument("--eval-vcf", default=None,
                        help="Path to one evaluation phased VCF (e.g. chr20) for sample ID verification")
    parser.add_argument("--output", required=True,
                        help="Output manifest TSV path")
    parser.add_argument("--spot-check", type=int, default=10,
                        help="Number of samples to spot-check for truth VCF existence")
    args = parser.parse_args()

    print("Listing truth sample directories...", file=sys.stderr)
    sample_ids = list_truth_samples(args.truth_base_path)
    print(f"Found {len(sample_ids)} truth sample directories", file=sys.stderr)

    # Build base manifest
    manifest = pd.DataFrame({"sample_id": sample_ids})
    manifest["truth_path"] = manifest["sample_id"].apply(
        lambda sid: f"{args.truth_base_path}/{sid}/variants_snv.vcf.gz"
    )

    # Spot-check truth VCF existence
    print(f"Spot-checking {args.spot_check} samples for truth VCF existence...", file=sys.stderr)
    check_samples = sample_ids[:args.spot_check]
    for sid in check_samples:
        exists = check_truth_vcf_exists(args.truth_base_path, sid)
        status = "OK" if exists else "MISSING"
        print(f"  {sid}: {status}", file=sys.stderr)
        if not exists:
            print(f"  WARNING: Truth VCF not found for {sid}, check filename convention", file=sys.stderr)

    # Check evaluation callset availability
    if args.eval_vcf:
        print("Checking evaluation callset sample availability...", file=sys.stderr)
        manifest["eval_available"] = manifest["sample_id"].apply(
            lambda sid: check_eval_sample(sid, args.eval_vcf)
        )
        n_available = manifest["eval_available"].sum()
        print(f"  {n_available}/{len(manifest)} samples found in evaluation VCF", file=sys.stderr)
    else:
        manifest["eval_available"] = True
        print("Skipping evaluation callset check (no --eval-vcf provided)", file=sys.stderr)

    # Join ancestry data
    print("Joining ancestry fractions...", file=sys.stderr)
    ancestry = pd.read_csv(args.ancestry_file, sep="\t", dtype={"sample_id": str})
    # Ensure sample_id is string in both
    manifest["sample_id"] = manifest["sample_id"].astype(str)
    ancestry["sample_id"] = ancestry["sample_id"].astype(str)

    manifest = manifest.merge(ancestry, on="sample_id", how="left")
    n_with_ancestry = manifest.dropna(subset=ancestry.columns.difference(["sample_id"]).tolist()[:1]).shape[0]
    print(f"  {n_with_ancestry}/{len(manifest)} samples matched to ancestry data", file=sys.stderr)

    # Write output
    manifest.to_csv(args.output, sep="\t", index=False)
    print(f"Manifest written to {args.output} ({len(manifest)} samples)", file=sys.stderr)


if __name__ == "__main__":
    main()
