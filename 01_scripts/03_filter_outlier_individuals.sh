#!/bin/bash
#SBATCH --time=0-00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --output=submit_filter_outlier_individuals.out
# =============================================================================
# 03_filter_outlier_individuals.sh   (submitter)
#
# Removes outlier individuals from each VCF produced by 01_initial_filtering.sh,
# using the sample-level statistics from 02_initial_summary_statistics.sh.
# Submits a SLURM job array (one task per dataset), then a merge job that
# combines the per-dataset removal summaries.
#
# Each array task:
#   1. runs filter_outlier_individuals.R on <ID>_samples.tsv -> <ID>.remove.txt
#   2. removes those samples with bcftools and recalculates INFO/AC, AN, AF
#   3. writes the indexed VCF to REFILTERED_VCF_DIR
#
# Outlier rule: an individual is removed if it is an outlier on prop_missing
# OR on n_singletons. For each metric, the cutoff is set at a large gap
# (> MULT_CUT x MAD) in the top 10% of the sorted values; see
# filter_outlier_individuals.R. Many datasets have no individuals removed.
#
# Sites are not re-filtered here; this is done by 04_second_site_filtering.sh.
#
# Usage:
#   sbatch 01_scripts/03_filter_outlier_individuals.sh
#
# Output:
#   <REFILTERED_VCF_DIR>/<ID>.vcf.gz (+ .tbi index)
#   04_summary_statistics/individual_filtering/   <ID>.remove.txt, <ID>.sum, array logs
#   individual_filtering_summary.tsv              removal summary, one row per dataset
#   merge_filter_outlier_individuals.out          summary of the run
#
# Edit the paths below and --mail-user before running.
# =============================================================================

# This submitter only builds the file list and calls sbatch; R is loaded
# inside the array task.

# ---- Paths ------------------------------------------------------------------
FILTERED_VCF_DIR=03_filtered_vcfs                  # input: VCFs from 01_initial_filtering.sh
REFILTERED_VCF_DIR=05_individual_filtered_vcfs     # output: VCFs with outliers removed
SAMPLES_DIR=04_summary_statistics/initial_samples                                   # input: <ID>_samples.tsv from 02_initial_summary_statistics.sh
RSCRIPT=01_scripts/filter_outlier_individuals.R
TEMP_DIR=04_summary_statistics/individual_filtering                                 # remove lists + per-dataset .sum + array logs + vcf_list.txt
OUT=individual_filtering_summary.tsv                                                # merged removal summary (one row per dataset)
MULT_CUT=5                                                                          # MAD multiplier for the outlier cutoff

# ---- bcftools ---------------------------------------------------------------
# The apptainer module cannot be loaded together with r/4.6.1, so apptainer is
# called by its full path. /home and /scratch are bound explicitly because
# this is normally done by the module.
BCFTOOLS="/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Core/apptainer/1.3.5/bin/apptainer exec -B /home -B /scratch /home/justinb/repadapt_apptainer.dir/bcftools_1.16.sif bcftools"

# ---- Guard ------------------------------------------------------------------
if [[ -z "$FILTERED_VCF_DIR" ]]; then
    echo "ERROR: FILTERED_VCF_DIR is not set." >&2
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
    exit 1
fi

if [[ ${#SKIPPED[@]} -gt 0 ]]; then
    echo "Skipping ${#SKIPPED[@]} file(s) not matching rawgXXXX naming convention:"
    for f in "${SKIPPED[@]}"; do echo "  $f"; done
    echo ""
fi

N_FILES=${#VCF_LIST[@]}
echo "Found ${N_FILES} filtered VCF files. Submitting job array..."

mkdir -p "$TEMP_DIR" "$REFILTERED_VCF_DIR"
printf '%s\n' "${VCF_LIST[@]}" > "${TEMP_DIR}/vcf_list.txt"

# =============================================================================
# Step 1: job array, one task per dataset.
#   R identifies outliers -> bcftools removes them -> indexed VCF.
# =============================================================================
ARRAY_JOB_ID=$(sbatch \
    --parsable \
    --job-name=indiv_filter_array \
    --array=1-${N_FILES} \
    --time=1-00:00:00 \
    --cpus-per-task=1 \
    --mem-per-cpu=4096M \
    --output="${TEMP_DIR}/array_%A_%a.out" \
    --wrap="
        source /etc/profile 2>/dev/null || true   # initialise the module system
        module load StdEnv/2026 r/4.6.1           # for Rscript
        set -uo pipefail

        VCF=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" ${TEMP_DIR}/vcf_list.txt)
        BASENAME=\$(basename \"\$VCF\")
        ID=\"\${BASENAME:0:8}\"

        SAMPLES=\"${SAMPLES_DIR}/\${ID}_samples.tsv\"
        REMOVE=\"${TEMP_DIR}/\${ID}.remove.txt\"
        SUM=\"${TEMP_DIR}/\${ID}.sum\"
        OUT_VCF=\"${REFILTERED_VCF_DIR}/\${ID}.vcf.gz\"

        # No samples file: copy the VCF unchanged and report ERROR
        if [[ ! -s \"\$SAMPLES\" ]]; then
            echo \"Processing: \${ID} ... ERROR (no samples file: \$SAMPLES)\"
            ${BCFTOOLS} view \"\$VCF\" -Oz -o \"\$OUT_VCF\" && ${BCFTOOLS} index -t \"\$OUT_VCF\"
            printf '%s\t%s\t%s\t%s\t%s\n' \"\$ID\" NA 0 none none > \"\$SUM\"
            exit 0
        fi

        # 1) Identify outlier individuals (summary line -> .sum)
        Rscript ${RSCRIPT} \"\$SAMPLES\" \"\$REMOVE\" \"\$ID\" ${MULT_CUT} > \"\$SUM\"
        N_REMOVE=0
        [[ -s \"\$REMOVE\" ]] && N_REMOVE=\$(grep -c . \"\$REMOVE\")

        # 2) Remove them (or copy unchanged if none) and recalculate AC/AN/AF
        if [[ \"\$N_REMOVE\" -eq 0 ]]; then
            ${BCFTOOLS} view \"\$VCF\" -Oz -o \"\$OUT_VCF\"
        else
            # -S ^FILE excludes the listed samples; +fill-tags updates AC/AN/AF
            ${BCFTOOLS} view -S \"^\${REMOVE}\" --force-samples \"\$VCF\" -Ou \
                | ${BCFTOOLS} +fill-tags -Oz -o \"\$OUT_VCF\" -- -t AC,AN,AF
        fi
        ${BCFTOOLS} index -t \"\$OUT_VCF\"

        echo \"Processing: \${ID} ... OK (removed \${N_REMOVE})\"
    ")

echo "Array job submitted: ${ARRAY_JOB_ID} (${N_FILES} tasks)"
echo "Re-filtered VCFs:  ${REFILTERED_VCF_DIR}/"
echo "Remove-lists:      ${TEMP_DIR}/<ID>.remove.txt"

# =============================================================================
# Step 2: merge job, runs after all array tasks finish (success or failure).
#   Combines the per-dataset .sum rows into OUT and prints a summary.
# =============================================================================
MERGE_JOB_ID=$(sbatch \
    --parsable \
    --job-name=indiv_filter_merge \
    --dependency=afterany:${ARRAY_JOB_ID} \
    --time=0-00:30:00 \
    --cpus-per-task=1 \
    --mem-per-cpu=2048M \
    --output=merge_filter_outlier_individuals.out \
    --wrap="
        set -uo pipefail

        TEMP_DIR=\"${TEMP_DIR}\"
        OUT=\"${OUT}\"

        # Combine all per-dataset summary rows and sort by ID
        {
            echo -e 'RepAdaptID\tn_individuals\tn_removed\tmissing_cut\tsingleton_cut'
            cat \"\${TEMP_DIR}\"/rawg*.sum 2>/dev/null | sort -k1,1
        } > \"\$OUT\"

        N_OK=\$(grep -l 'OK\$' \"\${TEMP_DIR}\"/array_*.out 2>/dev/null | wc -l)
        N_FAILED=\$(grep -l 'ERROR' \"\${TEMP_DIR}\"/array_*.out 2>/dev/null | wc -l)

        # Datasets where at least one individual was removed
        WITH_REMOVAL=\$(awk -F'\t' 'NR>1 && \$3+0 > 0 {printf \"  %s: %s removed\n\", \$1, \$3}' \"\$OUT\" | sort)
        TOTAL_REMOVED=\$(awk -F'\t' 'NR>1 {s+=\$3} END {print s+0}' \"\$OUT\")

        echo ''
        echo '=================================================='
        echo 'INDIVIDUAL OUTLIER FILTERING — SUMMARY'
        echo '=================================================='
        echo \"Tasks OK:     \${N_OK}\"
        echo \"Tasks ERROR:  \${N_FAILED}  (see \${TEMP_DIR}/array_*.out)\"
        echo \"Total individuals removed across all datasets: \${TOTAL_REMOVED}\"
        echo ''
        echo 'Datasets with removals:'
        if [[ -z \"\$WITH_REMOVAL\" ]]; then echo '  None'; else echo \"\$WITH_REMOVAL\"; fi
        echo ''
        echo \"Summary table:    \$OUT\"
        echo \"Re-filtered VCFs: ${REFILTERED_VCF_DIR}/\"
        echo '=================================================='
    ")

echo "Merge job submitted: ${MERGE_JOB_ID} (runs after all array tasks finish)"
echo "Final summary will be written to: merge_filter_outlier_individuals.out"
