#!/usr/bin/env bash
# Smoke test for the switch error pipeline on pilot samples.
#
# Runs the pipeline steps manually on a single sample + single chromosome
# to validate that all tools work correctly before launching the full WDL.
#
# Prerequisites:
#   - bcftools, whatshap, tabix installed
#   - Access to GCS buckets (gsutil configured)
#
# Usage:
#   bash test_pilot_samples.sh \
#       --sample-id SAMPLE_ID \
#       --truth-base gs://your-bucket/truth/ \
#       --eval-base gs://your-bucket/eval/phased \
#       [--chrom 20]

set -euo pipefail

# --- Parse arguments ---
CHROM=20
while [[ $# -gt 0 ]]; do
    case "$1" in
        --sample-id) SAMPLE_ID="$2"; shift 2 ;;
        --truth-base) TRUTH_BASE="$2"; shift 2 ;;
        --eval-base) EVAL_BASE="$2"; shift 2 ;;
        --chrom) CHROM="$2"; shift 2 ;;
        *) echo "Unknown argument: $1"; exit 1 ;;
    esac
done

: "${SAMPLE_ID:?--sample-id is required}"
: "${TRUTH_BASE:?--truth-base is required}"
: "${EVAL_BASE:?--eval-base is required}"

WORKDIR="pilot_test_${SAMPLE_ID}_chr${CHROM}"
mkdir -p "${WORKDIR}"
cd "${WORKDIR}"

echo "=== Switch Error Pipeline Pilot Test ==="
echo "Sample: ${SAMPLE_ID}"
echo "Chromosome: ${CHROM}"
echo "Truth base: ${TRUTH_BASE}"
echo "Eval base: ${EVAL_BASE}"
echo "Working directory: $(pwd)"
echo ""

PASS=0
FAIL=0

check() {
    local desc="$1"
    shift
    echo -n "  [CHECK] ${desc}... "
    if "$@"; then
        echo "PASS"
        PASS=$((PASS + 1))
    else
        echo "FAIL"
        FAIL=$((FAIL + 1))
    fi
}

# --- Step 0: Verify data access ---
echo "--- Step 0: Verify data access ---"

check "Truth VCF exists" \
    gsutil ls "${TRUTH_BASE}/${SAMPLE_ID}/variants_snv.vcf.gz"

check "Eval phased VCF exists" \
    gsutil ls "${EVAL_BASE}/chr${CHROM}.vcf.gz"

# --- Step 1: Extract single sample from evaluation callset ---
echo ""
echo "--- Step 1: Extract single sample from evaluation callset ---"

echo "  Extracting ${SAMPLE_ID} from chr${CHROM} eval VCF..."
bcftools view \
    -s "${SAMPLE_ID}" \
    -r "chr${CHROM}" \
    --min-ac 1 \
    -O z -o "eval_${SAMPLE_ID}_chr${CHROM}.vcf.gz" \
    "${EVAL_BASE}/chr${CHROM}.vcf.gz"

bcftools index -t "eval_${SAMPLE_ID}_chr${CHROM}.vcf.gz"

EVAL_COUNT=$(bcftools view -H "eval_${SAMPLE_ID}_chr${CHROM}.vcf.gz" | wc -l)
echo "  Eval variants extracted: ${EVAL_COUNT}"
check "Eval callset has variants" [ "${EVAL_COUNT}" -gt 0 ]

# Verify contig naming
echo "  Checking contig naming convention..."
bcftools view -h "eval_${SAMPLE_ID}_chr${CHROM}.vcf.gz" | grep "^##contig" | head -3

# --- Step 2: Prepare truth VCF ---
echo ""
echo "--- Step 2: Prepare truth VCF ---"

echo "  Downloading and filtering truth VCF..."
gsutil cp "${TRUTH_BASE}/${SAMPLE_ID}/variants_snv.vcf.gz" "raw_truth_${SAMPLE_ID}.vcf.gz"
gsutil cp "${TRUTH_BASE}/${SAMPLE_ID}/variants_snv.vcf.gz.tbi" "raw_truth_${SAMPLE_ID}.vcf.gz.tbi" 2>/dev/null || \
    bcftools index -t "raw_truth_${SAMPLE_ID}.vcf.gz"

bcftools view \
    -r "chr${CHROM}" \
    -v snps \
    -f PASS \
    -O z -o "truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz" \
    "raw_truth_${SAMPLE_ID}.vcf.gz"

bcftools index -t "truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz"

TRUTH_COUNT=$(bcftools view -H "truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz" | wc -l)
echo "  Truth PASS SNVs on chr${CHROM}: ${TRUTH_COUNT}"
check "Truth callset has variants" [ "${TRUTH_COUNT}" -gt 0 ]

# Verify contig naming matches
echo "  Checking truth contig naming..."
bcftools view -h "truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz" | grep "^##contig" | head -3

# --- Step 3: Filter to common het sites ---
echo ""
echo "--- Step 3: Filter to common heterozygous sites ---"

bcftools isec \
    -n=2 \
    -w1,2 \
    -O z \
    -p isec_out \
    "truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz" \
    "eval_${SAMPLE_ID}_chr${CHROM}.vcf.gz"

bcftools view -g het -O z -o "common_het_truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz" isec_out/0000.vcf.gz
bcftools view -g het -O z -o "common_het_eval_${SAMPLE_ID}_chr${CHROM}.vcf.gz" isec_out/0001.vcf.gz
bcftools index -t "common_het_truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz"
bcftools index -t "common_het_eval_${SAMPLE_ID}_chr${CHROM}.vcf.gz"

COMMON_HET_COUNT=$(bcftools view -H "common_het_truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz" | wc -l)
echo "  Common heterozygous sites: ${COMMON_HET_COUNT}"
check "Common het count > 5000" [ "${COMMON_HET_COUNT}" -gt 5000 ]

# --- Step 4: Run WhatsHap compare ---
echo ""
echo "--- Step 4: Run WhatsHap compare ---"

# Check sample name consistency
EVAL_SAMPLE=$(bcftools query -l "common_het_eval_${SAMPLE_ID}_chr${CHROM}.vcf.gz" | head -1)
TRUTH_SAMPLE=$(bcftools query -l "common_het_truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz" | head -1)
echo "  Eval sample name: ${EVAL_SAMPLE}"
echo "  Truth sample name: ${TRUTH_SAMPLE}"

check "Sample IDs match" [ "${EVAL_SAMPLE}" = "${TRUTH_SAMPLE}" ]

# Reheader if needed
TRUTH_INPUT="common_het_truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz"
if [ "${EVAL_SAMPLE}" != "${TRUTH_SAMPLE}" ]; then
    echo "  Reheadering truth VCF to match eval sample name..."
    echo "${EVAL_SAMPLE}" > sample_name.txt
    bcftools reheader -s sample_name.txt -o "reheadered_truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz" "${TRUTH_INPUT}"
    bcftools index -t "reheadered_truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz"
    TRUTH_INPUT="reheadered_truth_${SAMPLE_ID}_chr${CHROM}.vcf.gz"
fi

echo "  Running whatshap compare..."
whatshap compare \
    --names eval,truth \
    --tsv-pairwise "${SAMPLE_ID}_chr${CHROM}_compare.tsv" \
    --switch-error-bed "${SAMPLE_ID}_chr${CHROM}_switcherrors.bed" \
    "common_het_eval_${SAMPLE_ID}_chr${CHROM}.vcf.gz" \
    "${TRUTH_INPUT}" \
    --sample "${EVAL_SAMPLE}"

check "WhatsHap compare completed" [ -f "${SAMPLE_ID}_chr${CHROM}_compare.tsv" ]
check "Switch error BED exists" [ -f "${SAMPLE_ID}_chr${CHROM}_switcherrors.bed" ]

# --- Step 5: Validate outputs ---
echo ""
echo "--- Step 5: Validate outputs ---"

echo "  Compare TSV contents:"
cat "${SAMPLE_ID}_chr${CHROM}_compare.tsv"

BED_LINES=$(wc -l < "${SAMPLE_ID}_chr${CHROM}_switcherrors.bed")
echo "  Switch error BED lines: ${BED_LINES}"
check "Switch error BED is non-empty" [ "${BED_LINES}" -gt 0 ]

# Parse switch error rate
if command -v python3 &>/dev/null; then
    SWITCH_RATE=$(python3 -c "
import csv
with open('${SAMPLE_ID}_chr${CHROM}_compare.tsv') as f:
    reader = csv.DictReader(f, delimiter='\t')
    for row in reader:
        for k, v in row.items():
            kl = k.lower()
            if 'switch' in kl and 'rate' in kl:
                rate = float(v)
                print(f'{rate:.6f}')
                break
        break
")
    echo "  Switch error rate: ${SWITCH_RATE}"
    check "Switch error rate in plausible range (0-5%)" \
        python3 -c "r=${SWITCH_RATE}; assert 0 <= r <= 0.05, f'Rate {r} out of range'"
fi

# --- Summary ---
echo ""
echo "=== PILOT TEST SUMMARY ==="
echo "  PASSED: ${PASS}"
echo "  FAILED: ${FAIL}"
echo ""

if [ "${FAIL}" -gt 0 ]; then
    echo "  *** SOME CHECKS FAILED — review output above before running at scale ***"
    exit 1
else
    echo "  All checks passed. Pipeline is ready for full-scale run."
    exit 0
fi
