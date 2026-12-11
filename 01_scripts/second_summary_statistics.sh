#!/usr/bin/env bash
# =============================================================================
# second_summary_statistics.sh   (worker, called once per VCF by
#                                 05_second_summary_statistics.sh)
#
# Computes summary statistics for a single VCF from 04_second_site_filtering.sh
# (<ID>.second_filtered.vcf.gz) and writes:
#   <output.tsv>            one dataset-level row (appended)
#   <output_samples.tsv>    one row per sample
#   <output_sites.tsv.gz>   one row per site (gzipped)
# Column definitions are given in README.md.
#
# Usage:
#   bash second_summary_statistics.sh <filtered.vcf.gz> <output.tsv> \
#        <output_samples.tsv> <output_sites.tsv.gz>
#
# Dependencies:
#   bcftools 1.16 (Apptainer image)
#
# No filtering is done here. The awk program is the same as in
# initial_summary_statistics.sh, so the statistics are comparable, with one
# exception: INFO/DP was rebuilt in step 04 as the sum of FORMAT/DP across
# samples, so mean_dp_site and mean_dp_site_per_sample are not comparable
# with the initial statistics (which use the variant caller's INFO/DP).
# =============================================================================

set -uo pipefail

VCF="$1"
OUT="$2"
OUT_SAMPLES="$3"
OUT_SITES="$4"

# Change this path
BCFTOOLS="apptainer exec /home/justinb/repadapt_apptainer.dir/bcftools_1.16.sif bcftools"

BASENAME=$(basename "$VCF")
ID="${BASENAME:0:8}"

printf "Processing: %s ... " "$BASENAME"

ERRFILE=$(mktemp)

# Get sample names before the main pipeline (from header)
SAMPLE_NAMES=$($BCFTOOLS query -l "$VCF" 2>"$ERRFILE" | tr '\n' '\t' | sed 's/\t$//')

if [[ -z "$SAMPLE_NAMES" ]]; then
    echo "ERROR: could not retrieve sample names"
    cat "$ERRFILE"
    rm -f "$ERRFILE"
    exit 1
fi

# =============================================================================
# SINGLE-PASS STATS
#   Stream the already-filtered VCF once: CHROM/POS + site fields + per-sample
#   GT/GQ/DP/AD to awk, which computes dataset-, sample-, and site-level stats
#   simultaneously and streams site rows straight into gzip.
# =============================================================================
if $BCFTOOLS query -f '%CHROM\t%POS\t%INFO/DP\t%INFO/AC\t%INFO/AN\t%INFO/MQ[\t%GT\t%GQ\t%DP\t%AD]\n' "$VCF" 2>>"$ERRFILE" \
    | awk -v sample_names_str="$SAMPLE_NAMES" \
          -v out_dataset="$OUT" \
          -v out_samples="$OUT_SAMPLES" \
          -v out_sites="$OUT_SITES" \
          -v id="$ID" '
    # =========================================================================
    # BEGIN: initialise all dataset-level counters + open the gzip pipe for
    # streaming site-level output
    # =========================================================================
    BEGIN {
        n_snps        = 0
        n_individuals = 0

        # Site-level missingness
        sum_site_miss = 0
        sitemiss00    = 0
        sitemiss01    = 0; sitemiss05 = 0
        sitemiss10    = 0; sitemiss20 = 0
        sitemiss30    = 0; sitemiss50 = 0

        # INFO/DP (rebuilt in step 04 as the sum of FORMAT/DP)
        sum_dp_site = 0; n_dp_site = 0; dp_missing = 0

        # FORMAT/DP depth thresholds (mean across all individuals with non-missing DP)
        dp1 = 0; dp2  = 0; dp3  = 0; dp4  = 0
        dp5 = 0; dp10 = 0; dp15 = 0

        # MAF (from recalculated AC/AN)
        maf01 = 0; maf02  = 0; maf03  = 0; maf04  = 0
        maf05 = 0; maf075 = 0; maf10  = 0

        # MAC
        mac1 = 0; mac2 = 0; mac3 = 0

        # MQ
        mq30 = 0; mq40 = 0; mq50 = 0; mq60 = 0

        # GQ (per-site mean across all individuals with non-missing GQ)
        sum_gq = 0; n_gq = 0
        gq10 = 0; gq20 = 0; gq30 = 0; gq40 = 0; gq50 = 0

        # Sample names
        n_samples_names = split(sample_names_str, sample_names, "\t")

        # Site-level output is streamed through gzip
        site_pipe = "gzip > \"" out_sites "\""
        print "CHROM\tPOS\tprop_het\tallelic_ratio\tMQ\tmissingness\tdepth" | site_pipe
    }

    # =========================================================================
    # Per-site processing
    # =========================================================================
    {
        chrom = $1
        pos   = $2
        dp    = $3
        ac    = $4
        an    = $5
        mq    = $6

        # Site-level fields: CHROM, POS, DP, AC, AN, MQ = 6 columns
        # Per-sample fields: GT, GQ, DP, AD = 4 columns each, starting at col 7
        n_samples     = (NF - 6) / 4
        n_individuals = n_samples

        # --- Singleton status: MAC and minor allele from AC/AN ---
        if (an != "." && an > 0 && ac != ".") {
            mac_site     = (ac <= (an - ac)) ? ac : (an - ac)
            is_singleton = (mac_site == 1) ? 1 : 0
            minor_allele = (ac <= (an - ac)) ? "1" : "0"
        } else {
            mac_site     = 0
            is_singleton = 0
            minor_allele = "."
        }

        # --- Per-sample loop: values are staged in temp arrays and ---
        # --- committed only if the site passes the guard below       ---
        n_missing    = 0
        site_n_het   = 0
        site_sum_gq  = 0; site_n_gq  = 0
        site_sum_fdp = 0; site_n_fdp = 0
        site_sum_abr = 0; site_n_abr = 0

        for (i = 7; i <= NF; i += 4) {
            g   = $i
            gq  = $(i + 1)
            fdp = $(i + 2)
            adf = $(i + 3)
            s   = (i - 7) / 4 + 1

            t_miss[s] = 0; t_het[s] = 0; t_sing[s] = 0
            t_has_gq[s] = 0; t_has_dp[s] = 0

            # --- Missingness ---
            if (g == "." || g == "./." || g == ".|.") {
                n_missing++
                t_miss[s] = 1
            } else {
                # Alleles are read from the 1st and 3rd GT characters.
                # Statistics assume biallelic sites: at sites with two ALT
                # alleles, AC-based values (MAF, MAC, singletons) and the
                # allelic ratio (REF vs first ALT) are approximate.
                a1 = substr(g, 1, 1)
                a2 = substr(g, 3, 1)

                # --- Heterozygosity ---
                if (a1 != a2) {
                    t_het[s] = 1
                    site_n_het++

                    # --- Allelic ratio: ref/(ref+alt) read depth, het genotypes only ---
                    if (adf != "." && adf != "") {
                        n_ad = split(adf, adarr, ",")
                        if (n_ad >= 2) {
                            ref_d = adarr[1] + 0
                            alt_d = adarr[2] + 0
                            if ((ref_d + alt_d) > 0) {
                                site_sum_abr += ref_d / (ref_d + alt_d)
                                site_n_abr++
                            }
                        }
                    }
                }

                # --- Singletons ---
                if (is_singleton && (a1 == minor_allele || a2 == minor_allele))
                    t_sing[s] = 1
            }

            # --- GQ: all individuals with non-missing FORMAT/GQ ---
            if (gq != "." && gq != "") {
                t_has_gq[s] = 1; t_gq_val[s] = gq
                site_sum_gq += gq
                site_n_gq++
            }

            # --- FORMAT/DP: all individuals with non-missing FORMAT/DP ---
            if (fdp != "." && fdp != "") {
                t_has_dp[s] = 1; t_dp_val[s] = fdp
                site_sum_fdp += fdp
                site_n_fdp++
            }
        }

        site_miss = (n_samples > 0) ? n_missing / n_samples : 0

        # Safety guard: sites >= 50% missing were already removed upstream.
        if (site_miss >= 0.5) next

        # --- Site kept: commit per-sample temp values into persistent arrays ---
        for (s = 1; s <= n_samples; s++) {
            if (t_miss[s])    sample_miss[s]++
            if (t_het[s])     sample_het[s]++
            if (t_sing[s])    sample_singletons[s]++
            if (t_has_gq[s]) { sample_gq_sum[s] += t_gq_val[s]; sample_gq_n[s]++ }
            if (t_has_dp[s]) { sample_dp_sum[s] += t_dp_val[s]; sample_dp_n[s]++ }
        }

        n_snps++
        sum_site_miss += site_miss

        if (site_miss == 0)    sitemiss00++
        if (site_miss <= 0.01) sitemiss01++
        if (site_miss <= 0.05) sitemiss05++
        if (site_miss <= 0.10) sitemiss10++
        if (site_miss <= 0.20) sitemiss20++
        if (site_miss <= 0.30) sitemiss30++
        if (site_miss <= 0.50) sitemiss50++

        # --- INFO/DP (sum of FORMAT/DP, rebuilt in step 04) ---
        if (dp != ".") {
            sum_dp_site += dp
            n_dp_site++
        } else {
            dp_missing++
        }

        # --- FORMAT/DP depth thresholds (site mean across non-missing individuals) ---
        if (site_n_fdp > 0) {
            site_mean_fdp = site_sum_fdp / site_n_fdp
            if (site_mean_fdp >= 1)  dp1++
            if (site_mean_fdp >= 2)  dp2++
            if (site_mean_fdp >= 3)  dp3++
            if (site_mean_fdp >= 4)  dp4++
            if (site_mean_fdp >= 5)  dp5++
            if (site_mean_fdp >= 10) dp10++
            if (site_mean_fdp >= 15) dp15++
        } else {
            site_mean_fdp = "NA"
        }

        # --- MAF and MAC (from recalculated AC/AN) ---
        if (an != "." && an > 0 && ac != ".") {
            af  = ac / an
            maf = (af <= 0.5) ? af : 1 - af
            mac = (ac <= (an - ac)) ? ac : (an - ac)

            if (maf >= 0.01)  maf01++
            if (maf >= 0.02)  maf02++
            if (maf >= 0.03)  maf03++
            if (maf >= 0.04)  maf04++
            if (maf >= 0.05)  maf05++
            if (maf >= 0.075) maf075++
            if (maf >= 0.10)  maf10++

            if (mac >= 1) mac1++
            if (mac >= 2) mac2++
            if (mac >= 3) mac3++
        }

        # --- MQ ---
        if (mq != ".") {
            if (mq >= 30) mq30++
            if (mq >= 40) mq40++
            if (mq >= 50) mq50++
            if (mq >= 60) mq60++
        }

        # --- GQ (site mean across all non-missing FORMAT/GQ individuals) ---
        if (site_n_gq > 0) {
            site_mean_gq = site_sum_gq / site_n_gq
            sum_gq += site_mean_gq
            n_gq++
            if (site_mean_gq > 10) gq10++
            if (site_mean_gq > 20) gq20++
            if (site_mean_gq > 30) gq30++
            if (site_mean_gq > 40) gq40++
            if (site_mean_gq > 50) gq50++
        }

        # =====================================================================
        # Stream this site row straight to the gzip pipe (site-level output)
        #   prop_het       = heterozygous / non-missing individuals at this site
        #   allelic_ratio  = mean ref/(ref+alt) read depth across het individuals
        #   depth          = mean FORMAT/DP across non-missing individuals
        # =====================================================================
        n_nonmissing = n_samples - n_missing
        prop_het_s   = (n_nonmissing > 0) ? site_n_het / n_nonmissing : "NA"
        abr_s        = (site_n_abr > 0)   ? site_sum_abr / site_n_abr : "NA"
        mq_s         = (mq != ".") ? mq : "NA"

        printf "%s\t%d\t%s\t%s\t%s\t%.6f\t%s\n",
            chrom, pos,
            (prop_het_s == "NA" ? "NA" : sprintf("%.6f", prop_het_s)),
            (abr_s == "NA" ? "NA" : sprintf("%.6f", abr_s)),
            mq_s,
            site_miss,
            (site_mean_fdp == "NA" ? "NA" : sprintf("%.2f", site_mean_fdp)) \
            | site_pipe
    }

    # =========================================================================
    # END: compute summaries, write dataset + sample output, close site pipe
    # =========================================================================
    END {
        close(site_pipe)

        # ---- Dataset-level derived stats ----
        mean_site_miss          = (n_snps > 0)                         ? sum_site_miss / n_snps                    : "NA"
        mean_dp_site            = (n_dp_site > 0)                      ? sum_dp_site / n_dp_site                   : "NA"
        mean_dp_site_per_sample = (n_dp_site > 0 && n_individuals > 0) ? sum_dp_site / n_dp_site / n_individuals   : "NA"
        mean_gq                 = (n_gq > 0)                           ? sum_gq / n_gq                             : "NA"

        # SD of per-sample missingness rates (population SD, centred on mean_site_miss)
        sum_sq_dev = 0
        for (s = 1; s <= n_individuals; s++) {
            miss_s = (s in sample_miss) ? sample_miss[s] / n_snps : 0
            sum_sq_dev += (miss_s - mean_site_miss) ^ 2
        }
        sd_site_miss = (n_individuals > 0) ? sqrt(sum_sq_dev / n_individuals) : "NA"

        # mean_dp_sample: mean of per-sample FORMAT/DP means
        sum_dp_sample = 0; n_dp_sample = 0
        for (s = 1; s <= n_individuals; s++) {
            if (s in sample_dp_n && sample_dp_n[s] > 0) {
                sum_dp_sample += sample_dp_sum[s] / sample_dp_n[s]
                n_dp_sample++
            }
        }
        mean_dp_sample = (n_dp_sample > 0) ? sum_dp_sample / n_dp_sample : "NA"

        # ---- Write dataset-level row ----
        printf "%s\t%d\t%d\t%.6f\t%.6f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%d\t%.2f\t%.2f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%d\t%d\t%d\t%d\t%d\n",
            id,
            n_snps, n_individuals,
            mean_site_miss, sd_site_miss,
            sitemiss00, sitemiss01, sitemiss05, sitemiss10, sitemiss20, sitemiss30, sitemiss50,
            mean_dp_site, dp_missing, mean_dp_site_per_sample, mean_dp_sample,
            dp1, dp2, dp3, dp4, dp5, dp10, dp15,
            maf01, maf02, maf03, maf04, maf05, maf075, maf10,
            mac1, mac2, mac3,
            mq30, mq40, mq50, mq60,
            mean_gq,
            gq10, gq20, gq30, gq40, gq50 \
            >> out_dataset

        # ---- Write sample-level rows ----
        total_missing = 0
        for (s = 1; s <= n_individuals; s++)
            total_missing += (s in sample_miss) ? sample_miss[s] : 0

        total_singletons = 0
        for (s = 1; s <= n_individuals; s++)
            total_singletons += (s in sample_singletons) ? sample_singletons[s] : 0

        print "sampleID\tn_snps_total\tn_snps\tn_missing\tmiss_rate\tprop_missing\tprop_het\tn_singletons\tprop_singletons\tmean_dp_sample\tmean_gq_sample" > out_samples

        for (s = 1; s <= n_individuals; s++) {
            n_miss = (s in sample_miss)        ? sample_miss[s]        : 0
            n_het  = (s in sample_het)          ? sample_het[s]         : 0
            n_sing = (s in sample_singletons)   ? sample_singletons[s]  : 0
            n_snps_s = n_snps - n_miss

            miss_rate    = (n_snps > 0)            ? n_miss / n_snps            : "NA"
            prop_missing = (total_missing > 0)     ? n_miss / total_missing     : "NA"
            prop_het     = (n_snps_s > 0)          ? n_het  / n_snps_s          : "NA"
            prop_sing    = (total_singletons > 0)  ? n_sing / total_singletons  : "NA"
            mean_dp_s    = (s in sample_dp_n && sample_dp_n[s] > 0) \
                           ? sample_dp_sum[s] / sample_dp_n[s] : "NA"
            mean_gq_s    = (s in sample_gq_n && sample_gq_n[s] > 0) \
                           ? sample_gq_sum[s] / sample_gq_n[s] : "NA"

            printf "%s\t%d\t%d\t%d\t%.6f\t%.6f\t%.6f\t%d\t%.6f\t%.2f\t%.2f\n",
                sample_names[s],
                n_snps, n_snps_s, n_miss,
                miss_rate, prop_missing, prop_het,
                n_sing, prop_sing,
                mean_dp_s, mean_gq_s \
                >> out_samples
        }
    }
'
then
    echo "OK"
else
    echo "ERROR"
    cat "$ERRFILE"
fi

rm -f "$ERRFILE"
