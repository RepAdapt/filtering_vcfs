#!/bin/bash
#SBATCH --time=0-00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --output=submit_compare_plots.out
# =============================================================================
# 06_compare_plots.sh   (submitter)
#
# Before/after filtering QC plots. Submits a SLURM job array that draws one
# page per dataset comparing the site-level statistics from
# 02_initial_summary_statistics.sh (before) and 05_second_summary_statistics.sh
# (after), then a merge job that combines all pages into one PDF.
#
# Each page has 2 rows x 5 columns: before (top) and after (bottom) for
# heterozygosity vs allelic ratio, mapping quality, allelic ratio,
# missingness and depth. Each before/after pair shares the same histogram
# breaks and x-axis range. See plot_compare_site_stats.R.
#
# Datasets are matched by RepAdaptID (first 8 characters of the file name).
# A dataset present on only one side still gets a page, with a "(no file)"
# placeholder for the missing side.
#
# Usage:
#   sbatch 01_scripts/06_compare_plots.sh
#
# Output (in 07_compare_plots/):
#   rawgXXXX_compare_plots.pdf       one page per dataset
#   all_datasets_compare_plots.pdf   all pages combined, sorted by ID
#                                    (datasets whose task failed are left out)
#   merge_all_compare_plots.out      datasets missing from the combined PDF and
#                                    the reason (OOM, time limit, R error, ...)
# =============================================================================

module load StdEnv/2023 StdEnv/2026 r/4.6.1

BEFORE_DIR=04_summary_statistics/initial_sites
AFTER_DIR=04_summary_statistics/second_sites
SCRIPT=01_scripts/plot_compare_site_stats.R
PLOTS_DIR=07_compare_plots

mkdir -p "$PLOTS_DIR"

# =============================================================================
# Build the sorted list of datasets (union of IDs in BEFORE_DIR and AFTER_DIR)
# as a 3-column TSV: ID, before file, after file (NONE if missing). Each array
# task reads one line.
# =============================================================================
declare -A BEFORE_FILE AFTER_FILE

for F in "${BEFORE_DIR}"/rawg[0-9][0-9][0-9][0-9]*_sites.tsv.gz; do
    [[ -e "$F" ]] || continue
    ID=$(basename "$F"); ID="${ID:0:8}"
    BEFORE_FILE[$ID]="$F"
done

for F in "${AFTER_DIR}"/rawg[0-9][0-9][0-9][0-9]*_sites.tsv.gz; do
    [[ -e "$F" ]] || continue
    ID=$(basename "$F"); ID="${ID:0:8}"
    AFTER_FILE[$ID]="$F"
done

IDS=$(printf '%s\n' "${!BEFORE_FILE[@]}" "${!AFTER_FILE[@]}" | grep -v '^$' | sort -u)

if [[ -z "$IDS" ]]; then
    echo "ERROR: no rawgXXXX*_sites.tsv.gz files found in ${BEFORE_DIR} or ${AFTER_DIR}" >&2
    exit 1
fi

LIST_FILE="${PLOTS_DIR}/compare_list.tsv"
: > "$LIST_FILE"
N_ONLY_BEFORE=0
N_ONLY_AFTER=0
for ID in $IDS; do
    B="${BEFORE_FILE[$ID]:-NONE}"
    A="${AFTER_FILE[$ID]:-NONE}"
    [[ "$A" == NONE ]] && { echo "  WARNING: ${ID} has no AFTER file (page will show a placeholder)";  N_ONLY_BEFORE=$((N_ONLY_BEFORE + 1)); }
    [[ "$B" == NONE ]] && { echo "  WARNING: ${ID} has no BEFORE file (page will show a placeholder)"; N_ONLY_AFTER=$((N_ONLY_AFTER + 1)); }
    printf '%s\t%s\t%s\n' "$ID" "$B" "$A" >> "$LIST_FILE"
done

N_FILES=$(wc -l < "$LIST_FILE")
echo "Found ${N_FILES} datasets (${#BEFORE_FILE[@]} before, ${#AFTER_FILE[@]} after;" \
     "${N_ONLY_BEFORE} before-only, ${N_ONLY_AFTER} after-only). Submitting job array..."

# =============================================================================
# Job array: one task per dataset, each writes a single-page PDF.
#   Both sites files are held in memory at once (CHROM/POS are not loaded).
# =============================================================================
ARRAY_JOB_ID=$(sbatch \
    --parsable \
    --job-name=compare_plots \
    --array=1-${N_FILES} \
    --time=0-01:00:00 \
    --cpus-per-task=1 \
    --mem-per-cpu=30G \
    --output="${PLOTS_DIR}/compare_%A_%a.out" \
    --wrap="
        LINE=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" ${LIST_FILE})
        ID=\$(echo \"\$LINE\"     | cut -f1)
        BEFORE=\$(echo \"\$LINE\" | cut -f2)
        AFTER=\$(echo \"\$LINE\"  | cut -f3)
        PDF=\"${PLOTS_DIR}/\${ID}_compare_plots.pdf\"
        # Write to a temporary file and rename only on success, so a failed
        # or interrupted task never leaves a truncated or outdated PDF.
        rm -f \"\$PDF\" \"\$PDF.tmp\"
        Rscript ${SCRIPT} \"\$BEFORE\" \"\$AFTER\" \"\$PDF.tmp\" \"\$ID\" && mv \"\$PDF.tmp\" \"\$PDF\"
    ")

echo "Job array submitted: ${ARRAY_JOB_ID} (${N_FILES} tasks)"
echo "Per-dataset PDFs will appear in: ${PLOTS_DIR}/"

# =============================================================================
# Merge job: runs after all array tasks finish (success or failure).
#
# Merges the per-dataset PDFs that exist (qpdf, else pdfunite, else gs) and
# lists each missing dataset with the reason, taken from SLURM accounting
# (sacct) or, failing that, from the task log. The job fails only if there is
# nothing to merge or the merge tool fails.
#
# The merge logic is written to a separate script (regenerated on every run)
# to avoid the escaping needed in an inline --wrap.
# =============================================================================
MERGE_SCRIPT="${PLOTS_DIR}/merge_compare_plots.sh"
cat > "$MERGE_SCRIPT" <<'MERGE_EOF'
#!/bin/bash
# Generated by 06_compare_plots.sh -- overwritten on every submission.
# Usage: merge_compare_plots.sh <plots_dir> <list_file> <array_job_id>
PLOTS_DIR=$1
LIST_FILE=$2
ARRAY_JOB_ID=$3
OUT="${PLOTS_DIR}/all_datasets_compare_plots.pdf"

# Final SLURM state of each array task: STATE[task_index] = COMPLETED, OUT_OF_MEMORY, ...
declare -A STATE
if command -v sacct >/dev/null 2>&1; then
    while IFS='|' read -r JOBID ST; do
        TASK=${JOBID#*_}
        [[ $TASK =~ ^[0-9]+$ ]] && STATE[$TASK]=${ST%% *}   # "CANCELLED by 123" -> CANCELLED
    done < <(sacct -j "$ARRAY_JOB_ID" -X -n -P --format=JobID,State 2>/dev/null)
fi

# Reason why array task $1 (log file $2) did not produce a PDF
reason_for() {
    local task=$1 log=$2 st=${STATE[$1]:-} err
    # No accounting record: infer from the task log instead
    if [[ -z $st && -f $log ]]; then
        if   grep -qiE 'oom.kill|out of memory' "$log"; then st=OUT_OF_MEMORY
        elif grep -q 'DUE TO TIME LIMIT' "$log";        then st=TIMEOUT
        elif grep -q '^Error' "$log";                   then st=FAILED
        fi
    fi
    case $st in
        OUT_OF_MEMORY) echo "out of memory (OOM-killed)" ;;
        TIMEOUT)       echo "hit the time limit" ;;
        FAILED)        err=$(grep -m1 '^Error' "$log" 2>/dev/null)
                       echo "R error${err:+: ${err:0:70}}" ;;
        CANCELLED)     echo "cancelled" ;;
        COMPLETED)     echo "task completed but wrote no PDF (see log)" ;;
        "")            [[ -f $log ]] && echo "unknown (see log)" || echo "task never ran (no log)" ;;
        *)             echo "$st" ;;
    esac
}

PDFS=()
MISSING=()
N_TOTAL=0
while IFS=$'\t' read -r ID BEFORE AFTER; do
    N_TOTAL=$((N_TOTAL + 1))          # line number in LIST_FILE == array task index
    PDF="${PLOTS_DIR}/${ID}_compare_plots.pdf"
    LOG="${PLOTS_DIR}/compare_${ARRAY_JOB_ID}_${N_TOTAL}.out"
    # A complete PDF ends with %%EOF; anything else is truncated and would break the merge
    if [[ -s $PDF ]] && tail -c 64 "$PDF" | grep -q '%%EOF'; then
        PDFS+=("$PDF")
    else
        REASON=$(reason_for "$N_TOTAL" "$LOG")
        [[ -e $PDF ]] && REASON="truncated PDF; ${REASON}"
        MISSING+=("$(printf '  %-9s %-6s %-40s %s' "$ID" "$N_TOTAL" "$LOG" "$REASON")")
    fi
done < "$LIST_FILE"

echo "Array job ${ARRAY_JOB_ID}: ${N_TOTAL} datasets, ${#PDFS[@]} with a PDF, ${#MISSING[@]} missing"

if (( ${#MISSING[@]} > 0 )); then
    echo ""
    echo "MISSING from $(basename "$OUT") (${#MISSING[@]}):"
    printf '  %-9s %-6s %-40s %s\n' "dataset" "task" "log" "reason"
    printf '%s\n' "${MISSING[@]}"
    echo ""
fi

if (( ${#PDFS[@]} == 0 )); then
    echo "ERROR: no per-dataset PDFs to merge" >&2
    exit 1
fi

# Merge into a temporary file, so a failed merge leaves any previous combined PDF intact
TMP="${OUT%.pdf}.tmp.pdf"
if command -v qpdf >/dev/null 2>&1; then
    echo "Merging ${#PDFS[@]} PDFs with qpdf..."
    qpdf --empty --pages "${PDFS[@]}" -- "$TMP"; RC=$?
    (( RC == 3 )) && RC=0             # qpdf exit 3 = succeeded with warnings
elif command -v pdfunite >/dev/null 2>&1; then
    echo "Merging ${#PDFS[@]} PDFs with pdfunite..."
    pdfunite "${PDFS[@]}" "$TMP"; RC=$?
elif command -v gs >/dev/null 2>&1; then
    echo "Merging ${#PDFS[@]} PDFs with Ghostscript (slower)..."
    gs -dBATCH -dNOPAUSE -q -sDEVICE=pdfwrite -sOutputFile="$TMP" "${PDFS[@]}"; RC=$?
else
    echo "ERROR: none of qpdf / pdfunite / gs found on PATH -- cannot merge" >&2
    exit 1
fi

if (( RC != 0 )); then
    echo "ERROR: merge failed (exit code ${RC}); previous $(basename "$OUT") (if any) left unchanged" >&2
    rm -f "$TMP"
    exit 1
fi

mv "$TMP" "$OUT"
echo "Combined PDF written to: ${OUT} (${#PDFS[@]} of ${N_TOTAL} datasets)"
MERGE_EOF

MERGE_JOB_ID=$(sbatch \
    --parsable \
    --job-name=compare_plots_merge \
    --dependency=afterany:${ARRAY_JOB_ID} \
    --time=0-02:00:00 \
    --cpus-per-task=1 \
    --mem-per-cpu=30G \
    --output="${PLOTS_DIR}/merge_all_compare_plots.out" \
    "$MERGE_SCRIPT" "$PLOTS_DIR" "$LIST_FILE" "$ARRAY_JOB_ID")

echo "Merge job submitted: ${MERGE_JOB_ID} (writes ${PLOTS_DIR}/all_datasets_compare_plots.pdf after array finishes)"
