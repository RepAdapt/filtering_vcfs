#!/bin/bash
#SBATCH --time=0-00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --output=submit_second_summary_statistics.out
# =============================================================================
# 05_second_summary_statistics.sh   (submitter)
#
# Computes summary statistics on the VCFs produced by
# 04_second_site_filtering.sh, using the same statistics as
# 02_initial_summary_statistics.sh. Submits a SLURM job array that runs
# second_summary_statistics.sh on every rawgXXXX*.vcf.gz in FILTERED_VCF_DIR
# (one task per dataset), then a merge job that combines the dataset-level
# results into one table. No filtering is done here.
#
# Usage:
#   sbatch 01_scripts/05_second_summary_statistics.sh
#
# Output:
#   second_vcf_summary_statistics.tsv        dataset-level stats, one row per dataset
#   04_summary_statistics/second_samples/    <ID>_samples.tsv   (sample-level stats)
#   04_summary_statistics/second_sites/      <ID>_sites.tsv.gz  (site-level stats)
#   04_summary_statistics/second_datasets/   per-dataset rows, array logs, vcf_list.txt
#   merge_second_summary_statistics.out      success/failure summary
#
# =============================================================================

module load apptainer/1.3.5

# ---- Paths ------------------------------------------------------------------
FILTERED_VCF_DIR=06_second_site_filtered_vcfs
SCRIPT=01_scripts/second_summary_statistics.sh
TEMP_DIR=04_summary_statistics/second_datasets          # per-dataset rows + array logs + vcf_list.txt
SAMPLES_DIR=04_summary_statistics/second_samples
SITES_DIR=04_summary_statistics/second_sites
OUT=second_vcf_summary_statistics.tsv

# ---- Guard: input directory must be set -------------------------------------
if [[ -z "$FILTERED_VCF_DIR" ]]; then
    echo "ERROR: FILTERED_VCF_DIR is not set." >&2
    echo "       Set it to the directory holding the second-round filtered" >&2
    echo "       rawgXXXX.second_filtered.vcf.gz files." >&2
    exit 1
fi

# =============================================================================
# Build sorted list of VCFs matching the rawgXXXX naming
# =============================================================================
VCF_LIST=()
SKIPPED=()
for F in $(ls "${FILTERED_VCF_DIR}"/*vcf.gz 2>/dev/null | sort); do
    BASENAME=$(basename "$F")
    if [[ "$BASENAME" =~ ^rawg[0-9]{4} ]]; then
        VCF_LIST+=("$F")
    else
        SKIPPED+=("$BASENAME")
    fi
done

if [[ ${#VCF_LIST[@]} -eq 0 ]]; then
    echo "ERROR: No .vcf.gz files matching rawgXXXX found in ${FILTERED_VCF_DIR}" >&2
    echo "       Did the second site-filtering step finish?" >&2
    exit 1
fi

if [[ ${#SKIPPED[@]} -gt 0 ]]; then
    echo "Skipping ${#SKIPPED[@]} file(s) not matching rawgXXXX naming convention:"
    for f in "${SKIPPED[@]}"; do echo "  $f"; done
    echo ""
fi

N_FILES=${#VCF_LIST[@]}
echo "Found ${N_FILES} second-filtered VCF files. Submitting job array..."

# Write sorted VCF list so array tasks can index into it
mkdir -p "$TEMP_DIR" "$SAMPLES_DIR" "$SITES_DIR"
printf '%s\n' "${VCF_LIST[@]}" > "${TEMP_DIR}/vcf_list.txt"

# =============================================================================
# Step 1: job array, one task per VCF. Each task writes a dataset-level row,
#   a sample-level TSV and a gzipped site-level TSV.
#   1 CPU: the statistics are computed in a single awk stream.
# =============================================================================
ARRAY_JOB_ID=$(sbatch \
    --parsable \
    --job-name=second_stats_array \
    --array=1-${N_FILES} \
    --time=3-06:00:00 \
    --cpus-per-task=1 \
    --mem-per-cpu=2G \
    --output="${TEMP_DIR}/array_%A_%a.out" \
    --wrap="
        VCF=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" ${TEMP_DIR}/vcf_list.txt)
        BASENAME=\$(basename \"\$VCF\")
        ID=\"\${BASENAME:0:8}\"
        bash ${SCRIPT} \"\$VCF\" \"${TEMP_DIR}/\${ID}.tsv\" \"${SAMPLES_DIR}/\${ID}_samples.tsv\" \"${SITES_DIR}/\${ID}_sites.tsv.gz\"
    ")

echo "Array job submitted: ${ARRAY_JOB_ID} (${N_FILES} tasks)"
echo "Per-dataset sample stats: ${SAMPLES_DIR}/"
echo "Per-dataset site stats:   ${SITES_DIR}/ (gzipped)"

# =============================================================================
# Step 2: merge job, runs after all array tasks finish (success or failure).
#   Combines the per-dataset rows, sorted by RepAdaptID, into OUT and prints
#   a success/failure summary.
# =============================================================================
MERGE_JOB_ID=$(sbatch \
    --parsable \
    --job-name=second_stats_merge \
    --dependency=afterany:${ARRAY_JOB_ID} \
    --time=0-00:30:00 \
    --cpus-per-task=1 \
    --mem-per-cpu=4G \
    --output=merge_second_summary_statistics.out \
    --wrap="
        set -uo pipefail

        TEMP_DIR=\"${TEMP_DIR}\"
        OUT=\"${OUT}\"

        # Combine all per-dataset rows and sort by RepAdaptID
        {
            echo -e 'RepAdaptID\tn_snps\tn_individuals\tmean_site_missingness\tsd_site_missingness\tn_snps_sitemiss00\tn_snps_sitemiss01\tn_snps_sitemiss05\tn_snps_sitemiss10\tn_snps_sitemiss20\tn_snps_sitemiss30\tn_snps_sitemiss50\tmean_dp_site\tn_snps_dp_missing\tmean_dp_site_per_sample\tmean_dp_sample\tn_snps_dp1\tn_snps_dp2\tn_snps_dp3\tn_snps_dp4\tn_snps_dp5\tn_snps_dp10\tn_snps_dp15\tn_snps_maf01\tn_snps_maf02\tn_snps_maf03\tn_snps_maf04\tn_snps_maf05\tn_snps_maf075\tn_snps_maf10\tn_snps_mac1\tn_snps_mac2\tn_snps_mac3\tn_snps_mq30\tn_snps_mq40\tn_snps_mq50\tn_snps_mq60\tmean_gq\tn_snps_gq10\tn_snps_gq20\tn_snps_gq30\tn_snps_gq40\tn_snps_gq50'
            sort -k1,1 \"\${TEMP_DIR}\"/rawg*.tsv
        } > \"\$OUT\"

        # Count successes and failures from the array logs
        N_OK=\$(grep -l '^Processing:.*OK\$' \"\${TEMP_DIR}\"/array_*.out 2>/dev/null | wc -l)
        N_FAILED=\$(grep -l 'ERROR' \"\${TEMP_DIR}\"/array_*.out 2>/dev/null | wc -l)

        SUCCESSFUL=\$(grep 'OK\$' \"\${TEMP_DIR}\"/array_*.out 2>/dev/null | sed 's/.*Processing: //' | sed 's/ \.\.\. OK//' | sort)
        FAILED_LIST=\$(grep 'ERROR' \"\${TEMP_DIR}\"/array_*.out 2>/dev/null | sed 's/.*Processing: //' | sed 's/ \.\.\. ERROR.*//' | sort)

        echo ''
        echo '=================================================='
        echo 'SECOND SUMMARY STATISTICS — SUMMARY'
        echo '=================================================='

        echo \"Successful (\${N_OK}):\"
        echo \"\$SUCCESSFUL\" | while read -r f; do [[ -n \"\$f\" ]] && echo \"  \$f\"; done

        echo ''
        echo \"Failed (\${N_FAILED}):\"
        if [[ \$N_FAILED -eq 0 ]]; then
            echo '  None'
        else
            echo \"\$FAILED_LIST\" | while read -r f; do [[ -n \"\$f\" ]] && echo \"  \$f\"; done
        fi

        echo ''
        echo \"Results written to: \$OUT\"
        echo \"Sample-level files: ${SAMPLES_DIR}/*_samples.tsv\"
        echo \"Site-level files:   ${SITES_DIR}/*_sites.tsv.gz\"
        echo '=================================================='

        # Optional: remove the temporary directory
        #rm -rf \"\$TEMP_DIR\"
    ")

echo "Merge job submitted: ${MERGE_JOB_ID} (runs after all array tasks finish)"
echo "Final summary will be written to: merge_second_summary_statistics.out"
