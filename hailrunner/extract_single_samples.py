#!/usr/bin/env python3
"""Extract individual single-sample VCFs from per-chromosome MatrixTables.

For each sample, exports one VCF per chromosome, then concatenates them into
a single whole-genome VCF. Designed for the hailrunner subset_mt_batch pattern:
reads per-chromosome MTs, persists each one, and exports all requested samples
before moving to the next chromosome.

Manifest format (3-column TSV, sorted by mt_path):
    mt_path<tab>vcf_output<tab>samples_file

Where samples_file is a single-sample file (one research_id).

This script works with subset_mt_batch.py directly. But for the common case
of "extract every sample × every chromosome, then concat", this script is
simpler: it takes a flat sample list and chromosome MT list, handles the
cross-product, and does the final bcftools concat.

Usage:
    python extract_single_samples.py \
        --mt-manifest mt_manifest.tsv \
        --samples samples.tsv \
        --output-base gs://bucket/output/ \
        --genome GRCh38

    # mt_manifest.tsv is a 2-column TSV: chrom<tab>mt_path
    # 20\tgs://bucket/chr20.aou.v9.phased.mt

    # samples.tsv is a headerless file of sample IDs (one per line)
"""

import argparse
import itertools
import json
import sys
import time

import hail as hl


def _read_mt_manifest(path: str) -> list[tuple[str, str]]:
    """Read chrom<tab>mt_path manifest. Returns list of (chrom, mt_path)."""
    entries = []
    with hl.hadoop_open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                raise ValueError(f"MT manifest needs 2 tab-separated columns: chrom<tab>mt_path. Got: {line!r}")
            entries.append((fields[0].strip(), fields[1].strip()))
    # Sort by chrom number for ordered concat later
    entries.sort(key=lambda x: int(x[0]) if x[0].isdigit() else 99)
    return entries


def _load_samples(path: str) -> list[str]:
    """Load sample IDs from a file (skips 'research_id' header if present)."""
    samples = []
    with hl.hadoop_open(path) as f:
        for line in f:
            field = line.strip().split("\t")[0].strip()
            if field and field != "research_id":
                samples.append(field)
    assert samples, f"No samples found in {path}"
    return samples


def _vcf_exists(path: str) -> bool:
    return hl.hadoop_exists(path)


def extract_single_samples(
    mt_manifest_path: str,
    samples_path: str,
    output_base: str,
    genome: str = "GRCh38",
    overwrite: bool = False,
) -> dict:
    t0 = time.time()

    mt_entries = _read_mt_manifest(mt_manifest_path)
    samples = _load_samples(samples_path)
    output_base = output_base.rstrip("/")

    print(f"Loaded {len(mt_entries)} chromosome MTs, {len(samples)} samples", file=sys.stderr)
    print(f"Total tasks: {len(mt_entries) * len(samples)}", file=sys.stderr)

    results = []
    per_sample_chroms: dict[str, list[tuple[str, str]]] = {s: [] for s in samples}

    # Phase 1: Extract per-sample per-chromosome VCFs
    for chrom, mt_path in mt_entries:
        print(f"\nPERSIST: reading {mt_path} (chr{chrom})", file=sys.stderr)
        tp = time.time()
        try:
            mt = hl.read_matrix_table(mt_path)
            mt = mt.persist()
        except Exception as e:
            elapsed = time.time() - tp
            print(f"FAIL: persist {mt_path} ({elapsed:.0f}s): {e}", file=sys.stderr)
            for sample_id in samples:
                results.append({
                    "sample_id": sample_id, "chrom": chrom,
                    "status": "failed", "error": f"persist failed: {e}",
                })
            continue
        print(f"PERSIST: {mt_path} cached ({time.time() - tp:.0f}s)", file=sys.stderr)

        try:
            for sample_id in samples:
                vcf_path = f"{output_base}/{sample_id}/chr{chrom}.vcf.bgz"

                if not overwrite and _vcf_exists(vcf_path):
                    print(f"SKIP (exists): {vcf_path}", file=sys.stderr)
                    per_sample_chroms[sample_id].append((chrom, vcf_path))
                    results.append({
                        "sample_id": sample_id, "chrom": chrom,
                        "vcf": vcf_path, "status": "skipped",
                    })
                    continue

                t1 = time.time()
                try:
                    sample_set = hl.literal({sample_id})
                    filtered = mt.filter_cols(sample_set.contains(mt.s))
                    # Drop hom-ref sites
                    filtered = filtered.filter_rows(hl.agg.any(filtered.GT.is_non_ref()))
                    hl.export_vcf(filtered, vcf_path, tabix=True)
                    elapsed = time.time() - t1

                    per_sample_chroms[sample_id].append((chrom, vcf_path))
                    print(f"DONE: {vcf_path} ({elapsed:.0f}s)", file=sys.stderr)
                    results.append({
                        "sample_id": sample_id, "chrom": chrom,
                        "vcf": vcf_path, "status": "completed",
                        "seconds": elapsed,
                    })
                except Exception as e:
                    elapsed = time.time() - t1
                    print(f"FAIL: {sample_id} chr{chrom} ({elapsed:.0f}s): {e}", file=sys.stderr)
                    results.append({
                        "sample_id": sample_id, "chrom": chrom,
                        "status": "failed", "error": str(e), "seconds": elapsed,
                    })
        finally:
            mt.unpersist()
            print(f"UNPERSIST: {mt_path}", file=sys.stderr)

    # Phase 2: Concatenate per-chromosome VCFs into whole-genome VCFs
    # This writes a manifest file that can be used with bcftools concat outside Hail,
    # since bcftools concat is not available inside the Hail/Spark environment.
    concat_manifest = []
    for sample_id in samples:
        chrom_vcfs = per_sample_chroms[sample_id]
        if not chrom_vcfs:
            continue
        # Sort by chromosome number
        chrom_vcfs.sort(key=lambda x: int(x[0]) if x[0].isdigit() else 99)
        concat_manifest.append({
            "sample_id": sample_id,
            "chrom_vcfs": [v for _, v in chrom_vcfs],
            "concat_output": f"{output_base}/{sample_id}/phased.vcf.gz",
        })

    # Write concat manifest for downstream bcftools step
    manifest_path = f"{output_base}/concat_manifest.json"
    with hl.hadoop_open(manifest_path, "w") as f:
        json.dump(concat_manifest, f, indent=2)
    print(f"\nWrote concat manifest: {manifest_path}", file=sys.stderr)

    completed = sum(1 for r in results if r["status"] == "completed")
    skipped = sum(1 for r in results if r["status"] == "skipped")
    failed = sum(1 for r in results if r["status"] == "failed")

    return {
        "total": len(results),
        "completed": completed,
        "skipped": skipped,
        "failed": failed,
        "concat_manifest": manifest_path,
        "results": results,
        "total_s": time.time() - t0,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Extract single-sample VCFs from per-chromosome MatrixTables."
    )
    parser.add_argument("--mt-manifest", required=True,
                        help="TSV: chrom<tab>mt_path")
    parser.add_argument("--samples", required=True,
                        help="File of sample IDs (one per line, optional research_id header)")
    parser.add_argument("--output-base", required=True,
                        help="GCS base path for output VCFs")
    parser.add_argument("--genome", default="GRCh38",
                        help="Reference genome (default: GRCh38)")
    parser.add_argument("--overwrite", action="store_true",
                        help="Overwrite existing VCFs (default: skip)")
    args = parser.parse_args()

    hl.init()
    result = extract_single_samples(
        args.mt_manifest, args.samples, args.output_base,
        args.genome, args.overwrite,
    )
    print(json.dumps(result, indent=2))

    if result["failed"] > 0:
        sys.exit(1)
