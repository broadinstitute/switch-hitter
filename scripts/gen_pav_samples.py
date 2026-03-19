#!/usr/bin/env python3
"""List PAV sample IDs and generate input files for extract_single_samples.py.

Queries the PAV output directory to find all sample IDs, then produces:
1. A samples file (one ID per line) for Hail extraction
2. An MT manifest (chrom<tab>mt_path) for the requested chromosomes

Usage:
    python gen_pav_samples.py \
        --pav-base gs://your-bucket/truth/ \
        --mt-base gs://your-bucket/matrix_tables/ \
        --mt-pattern 'chr{chrom}.phased.mt' \
        --chroms 20 \
        --output-dir manifests/

    # Produces:
    #   manifests/pav_samples.tsv      — sample IDs
    #   manifests/mt_manifest.tsv      — chrom<tab>mt_path
"""

import argparse
import subprocess
import sys
from pathlib import Path


def list_pav_samples(pav_base: str) -> list[str]:
    """List sample IDs from PAV output directory."""
    result = subprocess.run(
        ["gsutil", "ls", pav_base.rstrip("/") + "/"],
        capture_output=True, text=True, check=True,
    )
    sample_ids = []
    for line in result.stdout.strip().split("\n"):
        line = line.rstrip("/")
        sample_id = line.split("/")[-1]
        if sample_id and sample_id.isdigit():
            sample_ids.append(sample_id)
    return sorted(sample_ids)


def main():
    parser = argparse.ArgumentParser(
        description="Generate sample list and MT manifest from PAV directory listing."
    )
    parser.add_argument("--pav-base", required=True,
                        help="GCS base path for PAV output directories")
    parser.add_argument("--mt-base", required=True,
                        help="GCS base path for per-chromosome MatrixTables")
    parser.add_argument("--mt-pattern", default="chr{chrom}.aou.v9.phased.mt",
                        help="MT filename pattern with {chrom} placeholder (default: chr{chrom}.aou.v9.phased.mt)")
    parser.add_argument("--chroms", nargs="+", default=[str(i) for i in range(1, 23)],
                        help="Chromosomes to include (default: 1-22)")
    parser.add_argument("--output-dir", required=True, type=Path,
                        help="Output directory for manifest files")
    parser.add_argument("--max-samples", type=int, default=None,
                        help="Limit to first N samples (useful for pilot runs)")
    parser.add_argument("--spot-check", type=int, default=5,
                        help="Number of samples to spot-check for PAV VCF existence")
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)

    # List PAV samples
    print("Listing PAV sample directories...", file=sys.stderr)
    sample_ids = list_pav_samples(args.pav_base)
    print(f"Found {len(sample_ids)} samples", file=sys.stderr)

    if not sample_ids:
        print("ERROR: No samples found", file=sys.stderr)
        sys.exit(1)

    if args.max_samples:
        sample_ids = sample_ids[:args.max_samples]
        print(f"Limited to first {args.max_samples} samples", file=sys.stderr)

    # Spot-check
    for sid in sample_ids[:args.spot_check]:
        vcf_path = f"{args.pav_base.rstrip('/')}/{sid}/pav_{sid}.vcf.gz"
        result = subprocess.run(["gsutil", "ls", vcf_path], capture_output=True, text=True)
        status = "OK" if result.returncode == 0 else "MISSING"
        print(f"  {sid}: {status}", file=sys.stderr)

    # Write samples file
    samples_path = args.output_dir / "pav_samples.tsv"
    with open(samples_path, "w") as f:
        for sid in sample_ids:
            f.write(f"{sid}\n")
    print(f"Wrote {len(sample_ids)} samples to {samples_path}", file=sys.stderr)

    # Write MT manifest
    mt_manifest_path = args.output_dir / "mt_manifest.tsv"
    mt_base = args.mt_base.rstrip("/")
    with open(mt_manifest_path, "w") as f:
        for chrom in args.chroms:
            mt_filename = args.mt_pattern.format(chrom=chrom)
            mt_path = f"{mt_base}/{mt_filename}"
            f.write(f"{chrom}\t{mt_path}\n")
    print(f"Wrote {len(args.chroms)} chromosome entries to {mt_manifest_path}", file=sys.stderr)

    # Print summary
    print(f"\nNext steps:", file=sys.stderr)
    print(f"  1. Upload to GCS if needed:", file=sys.stderr)
    print(f"     gsutil cp {samples_path} gs://your-bucket/manifests/", file=sys.stderr)
    print(f"     gsutil cp {mt_manifest_path} gs://your-bucket/manifests/", file=sys.stderr)
    print(f"  2. Run via hailrunner:", file=sys.stderr)
    print(f"     See examples/extract_single_samples.inputs.json", file=sys.stderr)


if __name__ == "__main__":
    main()
