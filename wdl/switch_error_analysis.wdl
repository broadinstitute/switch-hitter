version 1.0

import "tasks/prepare_vcfs.wdl" as PrepareVcfs
import "tasks/whatshap_compare.wdl" as Whatshap
import "tasks/aggregate_results.wdl" as Aggregate

workflow SwitchErrorAnalysis {
    input {
        Array[String] sample_ids
        Array[Int] chromosomes = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22]

        # Both callsets: base_path/{sample_id}/{vcf_filename}
        # vcf_filename supports SAMPLE as a placeholder for the sample ID
        # e.g. "pav_SAMPLE.vcf.gz" resolves to "pav_1000234.vcf.gz"
        String eval_base_path
        String eval_vcf_filename = "phased.vcf.gz"
        String truth_base_path
        String truth_vcf_filename = "pav_SAMPLE.vcf.gz"

        String docker_image
    }

    scatter (sample_id in sample_ids) {
        scatter (chrom in chromosomes) {
            call PrepareVcfs.PrepareVcf as PrepareEval {
                input:
                    sample_id = sample_id,
                    chrom = chrom,
                    base_path = eval_base_path,
                    vcf_filename = eval_vcf_filename,
                    label = "eval",
                    docker_image = docker_image
            }

            call PrepareVcfs.PrepareVcf as PrepareTruth {
                input:
                    sample_id = sample_id,
                    chrom = chrom,
                    base_path = truth_base_path,
                    vcf_filename = truth_vcf_filename,
                    snps_only = true,
                    pass_only = true,
                    label = "truth",
                    docker_image = docker_image
            }

            call PrepareVcfs.FilterCommonHets {
                input:
                    sample_id = sample_id,
                    chrom = chrom,
                    truth_vcf = PrepareTruth.vcf,
                    truth_vcf_index = PrepareTruth.vcf_index,
                    eval_vcf = PrepareEval.vcf,
                    eval_vcf_index = PrepareEval.vcf_index,
                    docker_image = docker_image
            }

            call Whatshap.WhatshapCompare {
                input:
                    sample_id = sample_id,
                    chrom = chrom,
                    eval_vcf = FilterCommonHets.filtered_eval_vcf,
                    eval_vcf_index = FilterCommonHets.filtered_eval_vcf_index,
                    truth_vcf = FilterCommonHets.filtered_truth_vcf,
                    truth_vcf_index = FilterCommonHets.filtered_truth_vcf_index,
                    common_het_count = FilterCommonHets.common_het_count,
                    docker_image = docker_image
            }
        }
    }

    call Aggregate.AggregateResults {
        input:
            compare_tsvs = flatten(flatten([WhatshapCompare.compare_output])),
            switcherror_beds = flatten(flatten([WhatshapCompare.switcherror_output])),
            sample_ids = flatten(flatten([FilterCommonHets.qc_flag])),
            common_het_counts = flatten(flatten([FilterCommonHets.common_het_count])),
            qc_flags = flatten(flatten([FilterCommonHets.qc_flag])),
            docker_image = docker_image
    }

    output {
        File all_compare_results = AggregateResults.all_compare_results
        File switch_error_summary = AggregateResults.switch_error_summary
        File switcherror_positions_bed = AggregateResults.switcherror_positions_bed
        File switcherror_positions_bed_index = AggregateResults.switcherror_positions_bed_index
        File qc_flags = AggregateResults.qc_flags
    }

    meta {
        description: "Phasing comparison pipeline measuring switch error rates between an evaluation callset and a truth callset using WhatsHap compare."
    }
}
