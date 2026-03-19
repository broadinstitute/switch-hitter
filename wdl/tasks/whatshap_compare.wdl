version 1.0

task WhatshapCompare {
    input {
        String sample_id
        Int chrom
        File eval_vcf
        File eval_vcf_index
        File truth_vcf
        File truth_vcf_index
        Int common_het_count

        String docker_image
        Int mem_gb = 4
        Int disk_gb = 20
        Int cpu = 1
    }

    String compare_tsv = "~{sample_id}_chr~{chrom}_compare.tsv"
    String switcherror_bed = "~{sample_id}_chr~{chrom}_switcherrors.bed"

    command <<<
        set -euo pipefail

        # Check if sample names match between VCFs; reheader if needed
        EVAL_SAMPLE=$(bcftools query -l ~{eval_vcf} | head -1)
        TRUTH_SAMPLE=$(bcftools query -l ~{truth_vcf} | head -1)

        TRUTH_INPUT=~{truth_vcf}
        if [ "$EVAL_SAMPLE" != "$TRUTH_SAMPLE" ]; then
            echo "Reheadering truth VCF: ${TRUTH_SAMPLE} -> ${EVAL_SAMPLE}"
            echo "${EVAL_SAMPLE}" > sample_name.txt
            bcftools reheader -s sample_name.txt -o reheadered_truth.vcf.gz ~{truth_vcf}
            bcftools index -t reheadered_truth.vcf.gz
            TRUTH_INPUT=reheadered_truth.vcf.gz
        fi

        whatshap compare \
            --names eval,truth \
            --tsv-pairwise ~{compare_tsv} \
            --switch-error-bed ~{switcherror_bed} \
            ~{eval_vcf} \
            ${TRUTH_INPUT} \
            --sample ${EVAL_SAMPLE}

        # Append metadata columns to the compare TSV for downstream aggregation
        if [ -f ~{compare_tsv} ]; then
            # Add sample_id and chrom columns
            awk -v sid="~{sample_id}" -v chr="~{chrom}" -v nhets="~{common_het_count}" \
                'BEGIN{OFS="\t"} NR==1{print $0, "sample_id", "chrom", "common_het_count"} NR>1{print $0, sid, chr, nhets}' \
                ~{compare_tsv} > tmp_compare.tsv
            mv tmp_compare.tsv ~{compare_tsv}
        fi

        # Ensure BED file exists even if empty
        touch ~{switcherror_bed}
    >>>

    output {
        File compare_output = compare_tsv
        File switcherror_output = switcherror_bed
    }

    runtime {
        docker: docker_image
        memory: "~{mem_gb} GB"
        disks: "local-disk ~{disk_gb} HDD"
        cpu: cpu
    }
}
