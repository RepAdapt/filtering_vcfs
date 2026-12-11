#!/usr/bin/env bash
# =============================================================================
# initial_filtering.sh   (worker, called once per VCF by 01_initial_filtering.sh)
#
# First site-level filtering pass on a single VCF. Writes an indexed, bgzipped
# VCF that is the input to 02_initial_summary_statistics.sh and
# 03_filter_outlier_individuals.sh.
#
# Usage:
#   bash initial_filtering.sh <input.vcf.gz> <output.filtered.vcf.gz>
#
# Dependencies:
#   bcftools 1.16 (Apptainer image)
#
# Filters, in order:
#   1. Keep SNPs with QUAL >= 30
#   2. Set genotypes with GQ < 20 to missing (./.)
#   3. Recalculate INFO/AC, AN, AF from the masked genotypes
#   4. Remove sites with >= 50% missing genotypes (F_MISSING >= 0.5)
#
# INFO/DP and INFO/MQ are not recalculated (original caller values).
# =============================================================================

set -uo pipefail

VCF="$1"        # input VCF (.vcf.gz)
OUT_VCF="$2"    # output VCF (.vcf.gz); a .csi index is also written

# Change this path
BCFTOOLS="apptainer exec /home/justinb/repadapt_apptainer.dir/bcftools_1.16.sif bcftools"

# Threads for the output compression: SLURM allocation, or 4 when run by hand
THREADS="${SLURM_CPUS_PER_TASK:-4}"

BASENAME=$(basename "$VCF")
ID="${BASENAME:0:8}"

printf "Processing: %s ... " "$BASENAME"

ERRFILE=$(mktemp)

# =============================================================================
# Filter pipeline (stages piped as uncompressed BCF)
#   1) keep SNPs with QUAL >= 30
#   2) set genotypes with GQ < 20 to missing
#   3) recalculate AC/AN/AF
#   4) remove sites with >= 50% missing genotypes; write bgzipped VCF and index
# =============================================================================
if $BCFTOOLS view  -Ou -v snps -i 'QUAL>=30' "$VCF" 2>>"$ERRFILE" \
    | $BCFTOOLS +setGT     -Ou -- -t q -n . -i 'FMT/GQ<20'   2>>"$ERRFILE" \
    | $BCFTOOLS +fill-tags -Ou -- -t AC,AN,AF                2>>"$ERRFILE" \
    | $BCFTOOLS view  -Oz --threads "$THREADS" -e 'F_MISSING>=0.5' \
                      -o "$OUT_VCF"                          2>>"$ERRFILE" \
    && $BCFTOOLS index "$OUT_VCF"                            2>>"$ERRFILE"
then
    echo "OK"
    rm -f "$ERRFILE"
else
    echo "ERROR"
    cat "$ERRFILE"
    rm -f "$ERRFILE"
    exit 1
fi
