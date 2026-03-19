version 1.0

import "https://raw.githubusercontent.com/broadinstitute/hailrunner/refs/heads/main/hailrunner/wdl/hailrunner_run.wdl" as hailrunner

workflow extract_eval_vcfs {
    input {
        # ---- extraction inputs (required) ----
        String mt_manifest       # GCS path to TSV: chrom<tab>mt_path
        String samples           # GCS path to sample IDs file (one per line)
        String output_base       # GCS base path for output VCFs

        # ---- extraction inputs (optional) ----
        String genome = "GRCh38"
        Boolean overwrite = false

        # ---- script URL ----
        String extract_script = "https://raw.githubusercontent.com/broadinstitute/switch-hitter/refs/heads/main/hailrunner/extract_single_samples.py"

        # ---- hailrunner cluster config ----
        String staging_bucket
        String? project
        String region = "us-central1"
        String subnet = "subnetwork"
        Int workers = 16
        Int preemptibles = 32
        String worker_type = "n1-highmem-8"
        String driver_type = "n1-highmem-32"
        Int worker_disk_gb = 500
        Int driver_disk_gb = 1024
        String disk_type = "pd-standard"
        Int max_idle = 30
        Int max_age = 2880
        String? cluster_name
        String? service_account

        # ---- hailrunner spark config ----
        Int executor_cores = 4
        String executor_memory = "26g"
        Int driver_cores = 4
        String driver_memory = "26g"

        # ---- hailrunner WDL runtime ----
        String hailrunner_memory = "4GB"
        Int hailrunner_disk_size_gb = 50
        Int hailrunner_cpu = 2
        String hailrunner_docker = "us-docker.pkg.dev/broad-dsde-methods/hailrunner/hailrunner:0.1.0"

        # ---- concat task runtime ----
        String concat_docker = "us-docker.pkg.dev/broad-dsde-methods/switch-hitter/switch-hitter:0.1.0"
        String concat_memory = "8GB"
        Int concat_disk_gb = 100
    }

    # ================================================================
    # Build script_args
    # ================================================================
    Array[String] required_args = [
        "--mt-manifest", mt_manifest,
        "--samples", samples,
        "--output-base", output_base,
        "--genome", genome
    ]

    Array[String] overwrite_args = if overwrite then ["--overwrite"] else []

    Array[String] all_script_args = flatten([
        required_args,
        overwrite_args
    ])

    # ================================================================
    # Phase 1: Extract per-chrom single-sample VCFs via hailrunner
    # ================================================================
    call hailrunner.hailrunner_run as extraction {
        input:
            project          = project,
            staging_bucket   = staging_bucket,
            script           = extract_script,
            script_args      = all_script_args,
            region           = region,
            subnet           = subnet,
            workers          = workers,
            preemptibles     = preemptibles,
            worker_type      = worker_type,
            driver_type      = driver_type,
            worker_disk_gb   = worker_disk_gb,
            driver_disk_gb   = driver_disk_gb,
            disk_type        = disk_type,
            max_idle         = max_idle,
            max_age          = max_age,
            cluster_name     = cluster_name,
            service_account  = service_account,
            executor_cores   = executor_cores,
            executor_memory  = executor_memory,
            driver_cores     = driver_cores,
            driver_memory    = driver_memory,
            total_memory     = hailrunner_memory,
            disk_size_gb     = hailrunner_disk_size_gb,
            cpu              = hailrunner_cpu,
            docker_image     = hailrunner_docker
    }

    # ================================================================
    # Phase 2: Concatenate per-chrom VCFs into whole-genome per sample
    # ================================================================
    call concat_chrom_vcfs {
        input:
            extraction_outputs = extraction.output_files,
            concat_manifest    = output_base + "/concat_manifest.json",
            docker             = concat_docker,
            memory             = concat_memory,
            disk_gb            = concat_disk_gb
    }

    output {
        Array[File] extraction_files = extraction.output_files
        File concat_log = concat_chrom_vcfs.log
    }
}

# ================================================================
# Concat per-chromosome VCFs using the manifest from Phase 1
# ================================================================
task concat_chrom_vcfs {
    input {
        Array[File] extraction_outputs   # forces dependency on Phase 1
        String concat_manifest           # GCS path to concat_manifest.json
        String docker
        String memory = "8GB"
        Int disk_gb = 100
    }

    command <<<
        set -euo pipefail

        gsutil cp "~{concat_manifest}" concat_manifest.json

        TOTAL=$(python3 -c "import json; print(len(json.load(open('concat_manifest.json'))))")
        echo "Processing ${TOTAL} samples"

        IDX=0
        python3 -c "
import json
for entry in json.load(open('concat_manifest.json')):
    vcfs = ' '.join(entry['chrom_vcfs'])
    print(f\"{entry['sample_id']}\t{entry['concat_output']}\t{vcfs}\")
" | while IFS=$'\t' read -r SAMPLE_ID OUTPUT CHROM_VCFS; do
            IDX=$((IDX + 1))

            if gsutil -q stat "${OUTPUT}" 2>/dev/null; then
                echo "[${IDX}/${TOTAL}] SKIP (exists): ${OUTPUT}"
                continue
            fi

            echo "[${IDX}/${TOTAL}] CONCAT: ${SAMPLE_ID} -> ${OUTPUT}"

            TMPDIR=$(mktemp -d)
            FILE_LIST="${TMPDIR}/file_list.txt"
            for vcf in ${CHROM_VCFS}; do
                LOCAL="${TMPDIR}/$(basename ${vcf})"
                gsutil cp "${vcf}" "${LOCAL}"
                gsutil cp "${vcf}.tbi" "${LOCAL}.tbi" 2>/dev/null || bcftools index -t "${LOCAL}"
                echo "${LOCAL}" >> "${FILE_LIST}"
            done

            bcftools concat \
                -f "${FILE_LIST}" \
                -O z -o "${TMPDIR}/concat.vcf.gz"
            bcftools index -t "${TMPDIR}/concat.vcf.gz"

            gsutil cp "${TMPDIR}/concat.vcf.gz" "${OUTPUT}"
            gsutil cp "${TMPDIR}/concat.vcf.gz.tbi" "${OUTPUT}.tbi"

            rm -rf "${TMPDIR}"
            echo "[${IDX}/${TOTAL}] DONE: ${OUTPUT}"
        done

        echo "All samples concatenated." | tee concat.log
    >>>

    output {
        File log = "concat.log"
    }

    runtime {
        docker: docker
        memory: memory
        disks: "local-disk ~{disk_gb} SSD"
        cpu: 2
    }
}
