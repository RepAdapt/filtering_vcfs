#!/usr/bin/env Rscript
# =============================================================================
# filter_outlier_individuals.R
#
# Identifies outlier individuals in one dataset from its sample-level
# statistics (<ID>_samples.tsv from 02_initial_summary_statistics.sh) and
# writes their sampleIDs, one per line, to <remove_list_out>.
#
# Outlier rule:
#   For each metric (prop_missing and n_singletons), the values are sorted
#   and the cutoff is placed at the midpoint of the lowest gap between
#   consecutive values that is larger than mult_cut x MAD, provided that gap
#   lies in the top 10% of the distribution. Otherwise no cutoff is set for
#   that metric. An individual is removed if it is above either cutoff.
#
# Usage (called by 03_filter_outlier_individuals.sh):
#   Rscript filter_outlier_individuals.R <samples.tsv> <remove_list_out> <ID> [mult_cut]
#   mult_cut defaults to 5.
#
# Messages go to stderr. The only output on stdout is one tab-delimited line,
# saved as <ID>.sum by the submitter:
#   ID   n_individuals   n_removed   missing_cut   singleton_cut
# =============================================================================

args        <- commandArgs(trailingOnly = TRUE)
samples_tsv <- args[1]
out_list    <- args[2]
id          <- args[3]
mult_cut    <- if (length(args) >= 4) as.numeric(args[4]) else 5

NOCUT <- 1e20  # returned when no cutoff is set

# ----------------------------------------------------------------------------
# find_max_int: cutoff for one metric, or NOCUT if no qualifying gap exists.
# Missing values are ignored; returns NOCUT for fewer than 3 values or zero MAD.
# ----------------------------------------------------------------------------
find_max_int <- function(vec1, mult_cut) {
  v <- vec1[!is.na(vec1)]
  if (length(v) < 3) return(NOCUT)            # too few points for a gap
  vec2     <- sort(v)
  this_mad <- mad(vec2)                       # 1.4826 * median(|x - median|)
  if (this_mad == 0) return(NOCUT)            # no spread -> no gap
  diff1  <- diff(vec2)                        # gaps between ordered neighbours
  maxind <- which.max(diff1)                  # index of the largest gap
  thr    <- this_mad * mult_cut
  ind1   <- which(diff1 > thr)
  if (length(ind1) == 0) return(NOCUT)
  indcut <- min(ind1)                         # lowest gap above the threshold
  if (diff1[maxind] > thr && indcut > length(diff1) * 0.9) {
    vec2[indcut + 1] - (vec2[indcut + 1] - vec2[indcut]) / 2   # midpoint of gap
  } else {
    NOCUT
  }
}

fmt_cut <- function(x) if (x >= NOCUT) "none" else formatC(x, digits = 6, format = "g")

in1 <- tryCatch(
  read.delim(samples_tsv, header = TRUE, stringsAsFactors = FALSE),
  error = function(e) NULL
)

# Unreadable, empty or incomplete input: write an empty remove list and a summary line.
if (is.null(in1) || nrow(in1) == 0 || !all(c("sampleID","prop_missing","n_singletons") %in% names(in1)) ||
    all(is.na(in1$prop_missing))) {
  writeLines(character(0), out_list)
  message(sprintf("%s: degenerate/empty/unreadable -> removing 0 individuals", id))
  cat(sprintf("%s\t%s\t%d\t%s\t%s\n", id,
              if (is.null(in1)) "NA" else as.character(nrow(in1)), 0L, "none", "none"))
  quit(save = "no")
}

missing_cut   <- find_max_int(in1$prop_missing, mult_cut)
singleton_cut <- find_max_int(in1$n_singletons, mult_cut)

# ---- Flag outliers: above EITHER cutoff (default) ---------------------------
is_outlier <- (in1$n_singletons > singleton_cut) | (in1$prop_missing > missing_cut)

# Alternative: flag only individuals above BOTH cutoffs
# is_outlier <- (in1$n_singletons > singleton_cut) & (in1$prop_missing > missing_cut)

is_outlier[is.na(is_outlier)] <- FALSE

remove_ids <- in1$sampleID[is_outlier]
writeLines(remove_ids, out_list)

message(sprintf("%s: missing_cut=%s  singleton_cut=%s  ->  removing %d / %d individuals",
                id, fmt_cut(missing_cut), fmt_cut(singleton_cut),
                length(remove_ids), nrow(in1)))

# Summary line (stdout) -> <ID>.sum
cat(sprintf("%s\t%d\t%d\t%s\t%s\n", id, nrow(in1), length(remove_ids),
            fmt_cut(missing_cut), fmt_cut(singleton_cut)))
