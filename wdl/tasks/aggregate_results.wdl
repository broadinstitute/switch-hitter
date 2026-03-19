version 1.0

task AggregateResults {
    input {
        Array[File] compare_tsvs
        Array[File] switcherror_beds
        Array[String] sample_ids
        Array[Int] common_het_counts
        Array[String] qc_flags

        String docker_image
        Int mem_gb = 8
        Int disk_gb = 50
        Int cpu = 2
    }

    command <<<
        set -euo pipefail

        # Aggregate compare TSVs
        FIRST=true
        for f in ~{sep=' ' compare_tsvs}; do
            if [ "$FIRST" = true ]; then
                cat "$f" > all_compare_results.tsv
                FIRST=false
            else
                tail -n +2 "$f" >> all_compare_results.tsv
            fi
        done

        # Aggregate switch error BED files
        for f in ~{sep=' ' switcherror_beds}; do
            if [ -s "$f" ]; then
                cat "$f" >> all_switcherror_positions.bed
            fi
        done
        touch all_switcherror_positions.bed

        # Sort and compress BED
        sort -k1,1 -k2,2n all_switcherror_positions.bed | \
            bgzip > switcherror_positions.bed.gz
        tabix -p bed switcherror_positions.bed.gz

        # Build QC flags file
        echo -e "sample_id\tcommon_het_count\tqc_flag" > qc_flags.tsv
        SAMPLE_IDS=(~{sep=' ' sample_ids})
        HET_COUNTS=(~{sep=' ' common_het_counts})
        QC_FLAGS=(~{sep=' ' qc_flags})
        for i in "${!SAMPLE_IDS[@]}"; do
            if [ "${QC_FLAGS[$i]}" = "FLAGGED" ]; then
                echo -e "${SAMPLE_IDS[$i]}\t${HET_COUNTS[$i]}\t${QC_FLAGS[$i]}" >> qc_flags.tsv
            fi
        done

        # Generate per-sample summary using python
        python3 << 'PYEOF'
import pandas as pd
import sys

df = pd.read_csv('all_compare_results.tsv', sep='\t')

# Check expected columns exist
required = ['sample_id', 'chrom']
for col in required:
    if col not in df.columns:
        print(f"Warning: column '{col}' not found in results", file=sys.stderr)
        sys.exit(0)

# Identify the switch error and assessed pairs columns from whatshap output
# whatshap compare --tsv-pairwise columns vary by version; detect dynamically
switch_col = None
pairs_col = None
for c in df.columns:
    cl = c.lower()
    if 'switch' in cl and 'error' in cl and 'rate' not in cl:
        switch_col = c
    if 'assess' in cl or 'pair' in cl:
        pairs_col = c

if switch_col and pairs_col:
    summary = df.groupby('sample_id').agg(
        total_switch_errors=(switch_col, 'sum'),
        total_assessed_pairs=(pairs_col, 'sum'),
        chromosomes_evaluated=('chrom', 'nunique')
    ).reset_index()
    summary['switch_error_rate'] = summary['total_switch_errors'] / summary['total_assessed_pairs']
    summary.to_csv('switch_error_summary.tsv', sep='\t', index=False)
else:
    print("Could not identify switch error columns; writing raw aggregation", file=sys.stderr)
    df.to_csv('switch_error_summary.tsv', sep='\t', index=False)
PYEOF
    >>>

    output {
        File all_compare_results = "all_compare_results.tsv"
        File switch_error_summary = "switch_error_summary.tsv"
        File switcherror_positions_bed = "switcherror_positions.bed.gz"
        File switcherror_positions_bed_index = "switcherror_positions.bed.gz.tbi"
        File qc_flags = "qc_flags.tsv"
    }

    runtime {
        docker: docker_image
        memory: "~{mem_gb} GB"
        disks: "local-disk ~{disk_gb} HDD"
        cpu: cpu
    }
}
