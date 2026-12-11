#!/bin/bash
#SBATCH --time=0-00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --output=submit_second_site_filtering.out
# =============================================================================
# 04_second_site_filtering.sh   (submitter)
#
# Second site-level filtering pass, applied to the VCFs from
# 03_filter_outlier_individuals.sh (outlier individuals removed). Submits a
# SLURM job array that runs second_site_filtering.sh on each VCF (one task per
# dataset), then a report job that lists successful and failed datasets.
#
# Filters (see second_site_filtering.sh):
#   - SNPs only, QUAL >= 30
#   - Genotypes with GQ < 20 set to missing
#   - Sites with >= 50% missing genotypes removed
#   - Sites no longer polymorphic among the remaining samples removed
#   INFO/AC, AN, AF and DP are recalculated for the remaining samples.
#
# Usage:
#   sbatch 01_scripts/04_second_site_filtering.sh
#
# Optional subset:
#   Uncomment DATASETS_FILE below and list one rawgXXXX ID per line in that
#   file (blank lines and # comments are ignored). Otherwise, or if the file
#   is absent or empty, all rawgXXXX VCFs in PATH_VCF are filtered.
#
# Output:
#   <FILTERED_VCF_DIR>/<ID>.second_filtered.vcf.gz (+ .csi index)
#   02_output/second_site_filtering/    array logs + vcf_list.txt
#   report_second_site_filtering.out    success/failure summary
#
# =============================================================================

module load apptainer/1.3.5

# ---- Paths ------------------------------------------------------------------
PATH_VCF=05_individual_filtered_vcfs
SCRIPT=01_scripts/second_site_filtering.sh
FILTERED_VCF_DIR=06_second_site_filtered_vcfs
#DATASETS_FILE=00_infofiles/datasets.txt             # optional subset list
TEMP_DIR=02_output/second_site_filtering            # array logs + vcf_list.txt

# ---- Guard: output directory must be set ------------------------------------
if [[ -z "$FILTERED_VCF_DIR" ]]; then
    echo "ERROR: FILTERED_VCF_DIR is not set." >&2
    echo "       Edit this script and set it to the directory where the" >&2
    echo "       second-pass filtered VCFs should be written." >&2
    exit 1
fi

# =============================================================================
# Build the VCF list
#   - DATASETS_FILE present and non-empty -> resolve each rawgXXXX ID to a VCF
#   - otherwise                           -> all rawgXXXX*.vcf.gz in PATH_VCF
# =============================================================================
VCF_LIST=()
SKIPPED=()

if [[ -s "$DATASETS_FILE" ]]; then
    echo "Using dataset subset list: $DATASETS_FILE"
    while IFS= read -r line || [[ -n "$line" ]]; do
        id="${line%%#*}"                            # strip inline comments
        id="$(echo "$id" | tr -d '[:space:]')"      # strip all whitespace
        [[ -z "$id" ]] && continue                  # skip blank / comment-only lines

        # Resolve this ID to a VCF in PATH_VCF
        matches=( $(ls "${PATH_VCF}/${id}"*.vcf.gz 2>/dev/null | sort) )
        if [[ ${#matches[@]} -eq 0 ]]; then
            echo "  WARNING: no VCF found for ID '$id' in ${PATH_VCF} — skipping"
            SKIPPED+=("$id")
        elif [[ ${#matches[@]} -gt 1 ]]; then
            echo "  WARNING: ID '$id' matches multiple files — skipping (ambiguous):"
            for m in "${matches[@]}"; do echo "      $(basename "$m")"; done
            SKIPPED+=("$id")
        else
            VCF_LIST+=("${matches[0]}")
        fi
    done < "$DATASETS_FILE"
else
    echo "No datasets.txt found (or empty) — filtering ALL rawgXXXX datasets."
    for F in $(ls "${PATH_VCF}"/*vcf.gz 2>/dev/null | sort); do
        BASENAME=$(basename "$F")
        if [[ "$BASENAME" =~ ^rawg[0-9]{4} ]]; then
            VCF_LIST+=("$F")
        else
            SKIPPED+=("$BASENAME")
        fi
    done
fi

# Sort for deterministic array indexing
if [[ ${#VCF_LIST[@]} -gt 0 ]]; then
    IFS=$'\n' VCF_LIST=($(printf '%s\n' "${VCF_LIST[@]}" | sort)); unset IFS
fi

if [[ ${#SKIPPED[@]} -gt 0 ]]; then
    echo "Skipped ${#SKIPPED[@]} entr(y/ies):"
    for s in "${SKIPPED[@]}"; do echo "  $s"; done
    echo ""
fi

N_FILES=${#VCF_LIST[@]}
if [[ $N_FILES -eq 0 ]]; then
    echo "ERROR: no VCFs selected to filter." >&2
    exit 1
fi
echo "Selected ${N_FILES} VCF file(s). Submitting second site-filtering job array..."

mkdir -p "$TEMP_DIR" "$FILTERED_VCF_DIR"
printf '%s\n' "${VCF_LIST[@]}" > "${TEMP_DIR}/vcf_list.txt"

# =============================================================================
# Step 1: job array, one task per VCF -> <ID>.second_filtered.vcf.gz
#   4 CPUs are used for the threaded bgzip compression of the output.
# =============================================================================
ARRAY_JOB_ID=$(sbatch \
    --parsable \
    --job-name=second_site_filtering_array \
    --array=1-${N_FILES} \
    --time=3-00:00:00 \
    --cpus-per-task=4 \
    --mem-per-cpu=2G \
    --output="${TEMP_DIR}/array_%A_%a.out" \
    --wrap="
        VCF=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" ${TEMP_DIR}/vcf_list.txt)
        BASENAME=\$(basename \"\$VCF\")
        ID=\"\${BASENAME:0:8}\"
        bash ${SCRIPT} \"\$VCF\" \"${FILTERED_VCF_DIR}/\${ID}.second_filtered.vcf.gz\"
    ")

echo "Array job submitted: ${ARRAY_JOB_ID} (${N_FILES} tasks)"
echo "Second-pass filtered VCFs -> ${FILTERED_VCF_DIR}/"

# =============================================================================
# Step 2: report job, runs after all array tasks finish (success or failure).
#   Lists OK/ERROR datasets from the array logs.
# =============================================================================
REPORT_JOB_ID=$(sbatch \
    --parsable \
    --job-name=second_site_filtering_report \
    --dependency=afterany:${ARRAY_JOB_ID} \
    --time=0-00:10:00 \
    --cpus-per-task=1 \
    --mem-per-cpu=1G \
    --output=report_second_site_filtering.out \
    --wrap="
        set -uo pipefail
        TEMP_DIR=\"${TEMP_DIR}\"
        FILTERED_VCF_DIR=\"${FILTERED_VCF_DIR}\"

        N_OK=\$(grep -l 'OK\$'    \"\${TEMP_DIR}\"/array_*.out 2>/dev/null | wc -l)
        N_FAILED=\$(grep -l 'ERROR' \"\${TEMP_DIR}\"/array_*.out 2>/dev/null | wc -l)

        SUCCESSFUL=\$(grep 'OK\$'  \"\${TEMP_DIR}\"/array_*.out 2>/dev/null | sed 's/.*Processing: //' | sed 's/ \.\.\. OK//' | sort)
        FAILED_LIST=\$(grep 'ERROR' \"\${TEMP_DIR}\"/array_*.out 2>/dev/null | sed 's/.*Processing: //' | sed 's/ \.\.\. ERROR.*//' | sort)

        echo ''
        echo '=================================================='
        echo 'SECOND SITE FILTERING — SUMMARY'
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
        echo \"Second-pass filtered VCFs in: \${FILTERED_VCF_DIR}/\"
        echo 'Next: run 05_second_summary_statistics.sh.'
        echo '=================================================='
    ")

echo "Report job submitted: ${REPORT_JOB_ID} (runs after the array finishes)"
echo "Report -> report_second_site_filtering.out"
