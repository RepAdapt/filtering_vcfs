#!/usr/bin/env bash
# =============================================================================
# second_site_filtering.sh   (worker, called once per VCF by 04_second_site_filtering.sh)
#
# Second site-level filtering pass on a single VCF from which outlier
# individuals were removed (03_filter_outlier_individuals.sh). Recalculates
# the INFO values that can be derived from the remaining samples and writes
# an indexed, bgzipped VCF.
#
# Usage:
#   bash second_site_filtering.sh <input.vcf.gz> <output.second_filtered.vcf.gz>
#
# Dependencies:
#   bcftools 1.16 (Apptainer image)
#
# -----------------------------------------------------------------------------
# A site is kept only if all of the following hold:
#   - SNP with QUAL >= 30
#   - < 50% missing genotypes after setting genotypes with GQ < 20 to missing
#   - Polymorphic among the called genotypes. After unused ALT alleles are
#     removed (view -a), a site is monomorphic if:
#       N_ALT == 0                       (REF only)
#       N_ALT == 1 && INFO/AC == INFO/AN (ALT only)
#
# The QUAL and GQ filters were already applied in step 01; they are repeated
# so the output meets every filter regardless of its input.
#
# -----------------------------------------------------------------------------
# Recalculated for the samples and genotypes in this file:
#   - ALT alleles not carried by any called genotype are removed (view -a),
#     together with their AD, PL and INFO/AC, AF values.
#   - INFO/AC, AN, AF from the masked genotypes. AC/AN are also filled before
#     view -a, so it uses current counts.
#   - INFO/DP rebuilt as the sum of FORMAT/DP across samples (including masked
#     genotypes). This is high-quality depth, not raw read depth, so it is
#     lower than the variant caller's value.
#
# Not recalculated (would require re-calling from BAMs): QUAL, INFO/MQ, MQ0F,
# DP4, FS, SGB, VDB, RPBZ, MQBZ, BQBZ, MQSBZ, NMBZ, SCBZ, IDV, IMF.
#
# Masked genotypes: GT is set to missing; FORMAT/GQ, DP, AD and PL are kept.
#
# Four ##filtering_note_* lines documenting the above are added to the
# output header.
# =============================================================================

set -uo pipefail

VCF="$1"        # input VCF (.vcf.gz), outlier individuals removed
OUT_VCF="$2"    # output VCF (.second_filtered.vcf.gz); a .csi index is also written

# Change this path
BCFTOOLS="apptainer exec /home/justinb/repadapt_apptainer.dir/bcftools_1.16.sif bcftools"

# Threads for the output compression: SLURM allocation, or 4 when run by hand
THREADS="${SLURM_CPUS_PER_TASK:-4}"

BASENAME=$(basename "$VCF")
ID="${BASENAME:0:8}"

printf "Processing: %s ... " "$BASENAME"

ERRFILE=$(mktemp)
HDRFILE=$(mktemp)
trap 'rm -f "$ERRFILE" "$HDRFILE"' EXIT

# Header lines added to the output VCF
cat > "$HDRFILE" <<'EOF'
##filtering_note_site_filters="Sites kept: SNPs with QUAL of at least 30, post-masking missingness below 50 percent, and polymorphic among the called genotypes in this file."
##filtering_note_genotypes="GT set to missing where FORMAT/GQ was below 20. FORMAT/GQ, DP, AD and PL are kept for these masked genotypes: they are the original per-sample measurements and show why each call was masked."
##filtering_note_recalculated="INFO/AC, AN, AF and DP recalculated for the samples and genotypes in this file. INFO/DP is the sum of FORMAT/DP (high-quality bases) across all samples, including masked genotypes; it is not raw read depth. ALT alleles not carried by any called genotype were removed together with their AD and PL values."
##filtering_note_not_recalculated="QUAL and INFO/MQ, MQ0F, DP4, FS, SGB, VDB, RPBZ, MQBZ, BQBZ, MQSBZ, NMBZ, SCBZ, IDV and IMF were computed by the variant caller over the original, larger sample set and cannot be recalculated from this VCF."
EOF

# =============================================================================
# Filter pipeline (stages piped as uncompressed BCF)
#   1) keep SNPs with QUAL >= 30
#   2) set genotypes with GQ < 20 to missing
#   3) recalculate AC/AN
#   4) remove ALT alleles not carried by any called genotype
#   5) remove INFO/DP (values and header line); add header notes
#   6) recalculate AC/AN/AF and rebuild INFO/DP = sum(FORMAT/DP)
#   7) remove sites with >= 50% missing genotypes and monomorphic sites;
#      write bgzipped VCF and index
# =============================================================================
if $BCFTOOLS view  -Ou -v snps -i 'QUAL>=30' "$VCF"                    2>>"$ERRFILE" \
    | $BCFTOOLS +setGT     -Ou -- -t q -n . -i 'FMT/GQ<20'              2>>"$ERRFILE" \
    | $BCFTOOLS +fill-tags -Ou -- -t AC,AN                              2>>"$ERRFILE" \
    | $BCFTOOLS view       -Ou -a                                       2>>"$ERRFILE" \
    | $BCFTOOLS annotate   -Ou -x INFO/DP -h "$HDRFILE"                 2>>"$ERRFILE" \
    | $BCFTOOLS +fill-tags -Ou -- -t 'AC,AN,AF,DP:1=int(sum(FORMAT/DP))' 2>>"$ERRFILE" \
    | $BCFTOOLS view  -Oz --threads "$THREADS" \
                      -e 'F_MISSING>=0.5 || N_ALT==0 || (N_ALT==1 && INFO/AC==INFO/AN)' \
                      -o "$OUT_VCF"                                     2>>"$ERRFILE" \
    && $BCFTOOLS index "$OUT_VCF"                                       2>>"$ERRFILE"
then
    echo "OK"
else
    echo "ERROR"
    cat "$ERRFILE"
    exit 1
fi
