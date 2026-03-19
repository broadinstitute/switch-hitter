version 1.0

task PrepareVcf {
    input {
        String sample_id
        Int chrom
        String base_path
        String vcf_filename  # e.g. "phased.vcf.gz" or "pav_SAMPLE.vcf.gz"
        Boolean snps_only = false
        Boolean pass_only = false

        String docker_image
        String label  # "eval" or "truth", used for output naming
        Int mem_gb = 4
        Int disk_gb = 20
        Int cpu = 1
    }

    String output_vcf = "~{label}_~{sample_id}_chr~{chrom}.vcf.gz"

    command <<<
        set -euo pipefail

        # Resolve vcf_filename template: replace literal SAMPLE with sample_id
        RESOLVED_FILENAME=$(echo "~{vcf_filename}" | sed "s/SAMPLE/~{sample_id}/g")
        REMOTE_VCF="~{base_path}/~{sample_id}/${RESOLVED_FILENAME}"

        # Copy VCF locally
        gsutil cp "${REMOTE_VCF}" input.vcf.gz
        gsutil cp "${REMOTE_VCF}.tbi" input.vcf.gz.tbi 2>/dev/null || \
            bcftools index -t input.vcf.gz

        bcftools view \
            -r chr~{chrom} \
            ~{if snps_only then "-v snps" else ""} \
            ~{if pass_only then "-f PASS" else ""} \
            --min-ac 1 \
            -O z -o ~{output_vcf} \
            input.vcf.gz

        bcftools index -t ~{output_vcf}
    >>>

    output {
        File vcf = output_vcf
        File vcf_index = "~{output_vcf}.tbi"
    }

    runtime {
        docker: docker_image
        memory: "~{mem_gb} GB"
        disks: "local-disk ~{disk_gb} HDD"
        cpu: cpu
    }
}

task FilterCommonHets {
    input {
        String sample_id
        Int chrom
        File truth_vcf
        File truth_vcf_index
        File eval_vcf
        File eval_vcf_index

        String docker_image
        Int mem_gb = 4
        Int disk_gb = 20
        Int cpu = 1
    }

    String output_truth = "common_het_truth_~{sample_id}_chr~{chrom}.vcf.gz"
    String output_eval = "common_het_eval_~{sample_id}_chr~{chrom}.vcf.gz"

    command <<<
        set -euo pipefail

        # Find sites present in both VCFs
        bcftools isec \
            -n=2 \
            -w1,2 \
            -O z \
            -p isec_out \
            ~{truth_vcf} \
            ~{eval_vcf}

        # Filter each to heterozygous sites only
        bcftools view -g het -O z -o ~{output_truth} isec_out/0000.vcf.gz
        bcftools index -t ~{output_truth}

        bcftools view -g het -O z -o ~{output_eval} isec_out/0001.vcf.gz
        bcftools index -t ~{output_eval}

        # QC: count common het sites
        COMMON_HET_COUNT=$(bcftools view -H ~{output_truth} | wc -l)
        echo "${COMMON_HET_COUNT}" > common_het_count.txt

        # Flag if too few sites
        if [ "$COMMON_HET_COUNT" -lt 5000 ] && [ "~{chrom}" -eq 20 ]; then
            echo "WARNING: Only ${COMMON_HET_COUNT} common het sites for ~{sample_id} chr~{chrom}" >&2
            echo "FLAGGED" > qc_flag.txt
        else
            echo "PASS" > qc_flag.txt
        fi
    >>>

    output {
        File filtered_truth_vcf = output_truth
        File filtered_truth_vcf_index = "~{output_truth}.tbi"
        File filtered_eval_vcf = output_eval
        File filtered_eval_vcf_index = "~{output_eval}.tbi"
        Int common_het_count = read_int("common_het_count.txt")
        String qc_flag = read_string("qc_flag.txt")
    }

    runtime {
        docker: docker_image
        memory: "~{mem_gb} GB"
        disks: "local-disk ~{disk_gb} HDD"
        cpu: cpu
    }
}
