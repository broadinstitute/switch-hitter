# Switch Error Analysis Pipeline

Compare phasing accuracy between an evaluation callset and a truth callset, measuring switch error rates per sample per chromosome using WhatsHap.

## Quick Start

### 1. Build Docker image
```bash
docker build -t switch-error-pipeline .
```

### 2. Run pilot test (single sample, chr20)
```bash
bash tests/test_pilot_samples.sh \
    --sample-id SAMPLE_ID \
    --truth-base gs://your-bucket/truth/ \
    --eval-base gs://your-bucket/eval/phased \
    --chrom 20
```

### 3. Build sample manifest
```bash
python scripts/build_manifest.py \
    --truth-base-path gs://your-bucket/truth/ \
    --ancestry-file ancestry_fractions.tsv \
    --output manifest.tsv
```

### 4. Run WDL on Cromwell / Terra
Upload `wdl/switch_error_analysis.wdl` and the appropriate inputs JSON.

- **Pilot:** `wdl/inputs/pilot_inputs.json` (1 sample, chr20)
- **Full run:** `wdl/inputs/full_run_inputs.json` (all samples, all autosomes)

### 5. Analyze results
```bash
python scripts/aggregate_results.py \
    --input-dir results/ \
    --ancestry-file ancestry_fractions.tsv \
    --output-dir output/

python scripts/analyze_switch_errors.py \
    --summary output/switch_error_summary.tsv \
    --all-results output/all_compare_results.tsv \
    --switcherror-bed output/switcherror_positions.bed.gz \
    --output-dir figures/
```

## Pipeline Steps

1. **Extract** single sample from multi-sample evaluation phased VCF
2. **Prepare** truth VCF (PASS SNVs only)
3. **Filter** to sites heterozygous in both callsets
4. **Compare** phasing with `whatshap compare`
5. **Aggregate** per-sample per-chromosome results and stratify by ancestry

## Key Outputs

| File | Description |
|------|-------------|
| `all_compare_results.tsv` | Full table: sample x chromosome x metrics |
| `switch_error_summary.tsv` | Per-sample summary with ancestry |
| `switcherror_positions.bed.gz` | All switch error positions |
| `figures/` | Stratified analysis plots |
| `summary_stats.json` | Top-line statistics |

## References

- [WhatsHap](https://whatshap.readthedocs.io)
