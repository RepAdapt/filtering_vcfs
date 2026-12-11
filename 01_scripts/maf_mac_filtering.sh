#!/usr/bin/env bash
# =============================================================================
# maf_mac_filtering.sh   (worker, called once per VCF by 07_maf_mac_filtering.sh)
#
# Minor-allele filtering on a single VCF from 04_second_site_filtering.sh.
# Writes an indexed, bgzipped VCF.
#
# Usage:
#   bash maf_mac_filtering.sh <input.second_filtered.vcf.gz> <output.maf_mac_filtered.vcf.gz>
#
# Dependencies:
#   bcftools 1.16 (Apptainer image)
#
# -----------------------------------------------------------------------------
# A site is removed if any of the following holds:
#   - Multiallelic: the called genotypes carry 3 or more distinct alleles.
#     After unused ALT alleles are removed (view -a), this is:
#       N_ALT >= 3
#       N_ALT == 2 && INFO/AC[0] + INFO/AC[1] < AN   (both ALTs and REF carried)
#     Sites where no called genotype carries REF but exactly two ALTs are
#     carried (e.g. REF=A, ALT=C,G with GTs 1/1, 1/2, 2/2) are biallelic in
#     these samples and are kept. They remain listed with two ALT alleles and
#     the reference-genome base as REF.
#   - MAF <= 0.05 or MAC <= 5, using the bcftools MAF/MAC values computed from
#     the called genotypes (missing genotypes not counted). The minor allele
#     may be REF or ALT.
#   - N_ALT == 0 (REF only). Such sites have no MAF/MAC value; none are
#     expected after step 04, so this is a safeguard.
#
# -----------------------------------------------------------------------------
# Recalculated for the genotypes in this file (as in step 04):
#   - ALT alleles not carried by any called genotype are removed (view -a),
#     together with their AD, PL and INFO/AC, AF values.
#   - INFO/AC, AN, AF from the genotypes. AC/AN are also filled before
#     view -a, so the multiallelic test uses current counts.
#   - INFO/DP rebuilt as the sum of FORMAT/DP across samples.
# On outputs of step 04 these change no values (only whole sites are removed
# here); they keep the output consistent regardless of its input.
#
# Not changed: genotypes, FORMAT fields, QUAL and the variant caller's INFO
# fields (MQ, MQ0F, DP4, FS, SGB, VDB, RPBZ, MQBZ, BQBZ, MQSBZ, NMBZ, SCBZ,
# IDV, IMF).
#
# Two header lines (##filtering_note_biallelic, ##filtering_note_maf_mac) are
# added; the ##filtering_note_* lines from step 04 are kept.
# =============================================================================

set -uo pipefail

VCF="$1"        # input VCF (.second_filtered.vcf.gz)
OUT_VCF="$2"    # output VCF (.maf_mac_filtered.vcf.gz); a .csi index is also written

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
##filtering_note_biallelic="Sites removed where called genotypes carried three or more distinct alleles. Sites where the reference allele is absent from all called genotypes but exactly two ALT alleles are carried are kept: they are biallelic in these samples, REF is still the reference-genome base, and they are listed with two ALT alleles (INFO/AC and AF have two values; AD includes the REF depth)."
##filtering_note_maf_mac="Sites removed where the minor allele frequency was 0.05 or less, or the minor allele count was 5 or less, computed from the called genotypes in this file (missing genotypes not counted). The minor allele may be REF or ALT."
EOF

# =============================================================================
# Filter pipeline (stages piped as uncompressed BCF)
#   1) recalculate AC/AN
#   2) remove ALT alleles not carried by any called genotype
#   3) remove multiallelic sites (3+ distinct alleles carried)
#   4) remove INFO/DP (values and header line); add header notes
#   5) recalculate AC/AN/AF and rebuild INFO/DP = sum(FORMAT/DP)
#   6) remove REF-only sites and sites with MAF <= 0.05 or MAC <= 5;
#      write bgzipped VCF and index
# =============================================================================
if $BCFTOOLS +fill-tags  -Ou "$VCF" -- -t AC,AN                       2>>"$ERRFILE" \
    | $BCFTOOLS view       -Ou -a                                       2>>"$ERRFILE" \
    | $BCFTOOLS view       -Ou \
                           -e 'N_ALT>=3 || (N_ALT==2 && INFO/AC[0]+INFO/AC[1]<INFO/AN)' \
                                                                        2>>"$ERRFILE" \
    | $BCFTOOLS annotate   -Ou -x INFO/DP -h "$HDRFILE"                 2>>"$ERRFILE" \
    | $BCFTOOLS +fill-tags -Ou -- -t 'AC,AN,AF,DP:1=int(sum(FORMAT/DP))' 2>>"$ERRFILE" \
    | $BCFTOOLS view  -Oz --threads "$THREADS" \
                      -e 'N_ALT==0 || MAF<=0.05 || MAC<=5' \
                      -o "$OUT_VCF"                                     2>>"$ERRFILE" \
    && $BCFTOOLS index "$OUT_VCF"                                       2>>"$ERRFILE"
then
    echo "OK"
else
    echo "ERROR"
    cat "$ERRFILE"
    exit 1
fi
