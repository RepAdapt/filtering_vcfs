#!/usr/bin/env Rscript
# =============================================================================
# plot_compare_site_stats.R
#
# Before/after filtering QC plots of site-level statistics. Draws one page
# per dataset with 10 panels (2 rows x 5 columns): 5 plots of the "before"
# sites file on the top row and the same 5 plots of the "after" sites file
# on the bottom row.
#
#              col 1          col 2       col 3          col 4        col 5
#   Before   het vs AR       MQ          allelic ratio  missingness  depth
#   After    het vs AR       MQ          allelic ratio  missingness  depth
#
# Each before/after pair shares the same histogram breaks and x-axis range,
# and the two het-vs-allelic-ratio images share the same colour scale. Count
# axes are not shared, because filtering removes sites; the number of sites
# in each row is shown in the row label.
#
# Uses only base R (graphics, grDevices, stats, utils).
#
# Usage:
#   One dataset (called by each array task of 06_compare_plots.sh):
#     Rscript plot_compare_site_stats.R <before.tsv.gz> <after.tsv.gz> <output.pdf> <dataset_id>
#
#   All datasets in one PDF (can be run manually, e.g. if no PDF merge tool
#   is available):
#     Rscript plot_compare_site_stats.R --all <before_dir> <after_dir> <output.pdf>
#
# If an input file is missing or has no sites, the page is still drawn with
# a "(no file)" or "(0 SNPs)" placeholder in that row.
# =============================================================================

PANEL_TITLES <- c(
    "Prop. heterozygotes vs allelic ratio",
    "Mapping quality",
    "Allelic ratio",
    "Missingness",
    "Depth of coverage"
)

# -----------------------------------------------------------------------
# Read one sites file. CHROM and POS are not loaded: they are not plotted
# and use the most memory. Returns NULL if the file does not exist,
# otherwise a data frame (possibly with 0 rows).
# -----------------------------------------------------------------------
read_sites <- function(path) {
    if (is.na(path) || !nzchar(path) || !file.exists(path)) return(NULL)
    read.delim(
        gzfile(path),
        header     = TRUE,
        colClasses = c("NULL", "NULL", "numeric", "numeric", "numeric", "numeric", "numeric"),
        na.strings = "NA"
    )
}

n_rows <- function(d) if (is.null(d)) 0L else nrow(d)

fmt_int <- function(n) formatC(n, format = "d", big.mark = ",")

empty_reason <- function(d) if (is.null(d)) "(no file)" else "(0 SNPs)"

placeholder <- function(main, sub) {
    plot.new()
    box(col = "grey85")
    title(main = main)
    text(0.5, 0.5, sub, col = "grey40", cex = 1.2)
}

# Values of one column, finite only, or numeric(0) if the data are absent
col_vals <- function(d, col) {
    if (is.null(d) || nrow(d) == 0) return(numeric(0))
    x <- d[[col]]
    x[is.finite(x)]
}

# Breaks shared by both histograms of a pair: fixed range if given,
# otherwise the combined range of the before + after values.
shared_breaks <- function(xb, xa, fixed = NULL, n = 40) {
    if (!is.null(fixed)) return(seq(fixed[1], fixed[2], length.out = n + 1))
    r <- range(c(xb, xa))
    if (r[1] == r[2]) r <- r + c(-0.5, 0.5)   # all values identical
    seq(r[1], r[2], length.out = n + 1)
}

# -----------------------------------------------------------------------
# Draw one before/after pair of histograms (two panels, top then bottom)
# -----------------------------------------------------------------------
hist_pair <- function(db, da, col, xlab, main, fixed = NULL, vline = NULL) {
    xb <- col_vals(db, col)
    xa <- col_vals(da, col)
    if (length(xb) + length(xa) == 0) {
        placeholder(main, empty_reason(db))
        placeholder(main, empty_reason(da))
        return(invisible())
    }
    brks <- shared_breaks(xb, xa, fixed)

    for (side in list(list(x = xb, d = db, fill = "grey60"),
                      list(x = xa, d = da, fill = "steelblue"))) {
        if (length(side$x) > 0) {
            hist(side$x, breaks = brks, col = side$fill, border = "white",
                 xlim = range(brks), xlab = xlab, main = main)
            if (!is.null(vline)) abline(v = vline, lty = 2, col = "grey30")
        } else {
            placeholder(main, if (is.null(side$d) || nrow(side$d) == 0)
                                  empty_reason(side$d) else "(all values NA)")
        }
    }
}

# -----------------------------------------------------------------------
# Draw the before/after pair of het-vs-allelic-ratio density images as
# binned 2D count matrices. Both images use the same zlim, so a given
# colour means the same number of sites in both panels.
# -----------------------------------------------------------------------
density_matrix <- function(d, nbins, brks) {
    if (is.null(d) || nrow(d) == 0) return(NULL)
    ok <- is.finite(d$prop_het) & is.finite(d$allelic_ratio)
    if (sum(ok) < 2) return(NULL)
    xi <- cut(d$allelic_ratio[ok], breaks = brks, include.lowest = TRUE, labels = FALSE)
    yi <- cut(d$prop_het[ok],      breaks = brks, include.lowest = TRUE, labels = FALSE)
    m   <- matrix(0, nrow = nbins, ncol = nbins)
    tab <- table(factor(xi, levels = 1:nbins), factor(yi, levels = 1:nbins))
    m[,] <- tab
    m
}

density_pair <- function(db, da) {
    main  <- PANEL_TITLES[1]
    nbins <- 60
    brks  <- seq(0, 1, length.out = nbins + 1)
    mids  <- brks[-1] - diff(brks) / 2

    mb <- density_matrix(db, nbins, brks)
    ma <- density_matrix(da, nbins, brks)
    zmax <- max(c(1, mb, ma))
    pal  <- colorRampPalette(c("white", "steelblue", "darkblue"))(100)

    for (side in list(list(m = mb, d = db), list(m = ma, d = da))) {
        if (!is.null(side$m)) {
            # empty cells are drawn white (first palette colour)
            image(x = mids, y = mids, z = side$m, zlim = c(0, zmax), col = pal,
                  xlab = "Allelic ratio (ref / (ref+alt))",
                  ylab = "Proportion of heterozygotes", main = main)
            abline(v = 0.5, lty = 2, col = "grey40")
            box()
        } else {
            placeholder(main, if (is.null(side$d) || nrow(side$d) == 0)
                                  empty_reason(side$d) else "(no het sites with AD)")
        }
    }
}

# -----------------------------------------------------------------------
# One full page for one dataset
# -----------------------------------------------------------------------
draw_compare_page <- function(db, da, dataset_id) {
    nb <- n_rows(db)
    na <- n_rows(da)

    # mfcol fills column by column: panel 1 = before (top), panel 2 = after
    # (bottom) of the same plot type, then the next column, etc.
    par(mfcol = c(2, 5), mar = c(4, 4, 3, 1), oma = c(0, 3, 3, 0))

    density_pair(db, da)
    hist_pair(db, da, "MQ",            "Mapping quality (MQ)",   PANEL_TITLES[2])
    hist_pair(db, da, "allelic_ratio", "Allelic ratio",          PANEL_TITLES[3], fixed = c(0, 1))
    hist_pair(db, da, "missingness",   "Missingness",            PANEL_TITLES[4], fixed = c(0, 1), vline = 0.5)
    hist_pair(db, da, "depth",         "Mean depth (FORMAT/DP)", PANEL_TITLES[5])

    # Row labels (left outer margin)
    lab_n <- function(d) if (is.null(d)) "no file" else sprintf("n = %s SNPs", fmt_int(nrow(d)))
    mtext(sprintf("BEFORE filtering  (%s)", lab_n(db)),
          side = 2, outer = TRUE, at = 0.75, line = 1, font = 2, col = "grey30")
    mtext(sprintf("AFTER filtering  (%s)", lab_n(da)),
          side = 2, outer = TRUE, at = 0.25, line = 1, font = 2, col = "steelblue4")

    # Page title
    if (is.null(db) || is.null(da)) {
        summary_txt <- sprintf("%s -> %s",
                               if (is.null(db)) "no BEFORE file" else paste(fmt_int(nb), "SNPs"),
                               if (is.null(da)) "no AFTER file"  else paste(fmt_int(na), "SNPs"))
    } else {
        retained <- if (nb > 0) sprintf("  |  %.1f%% of SNPs retained", 100 * na / nb) else ""
        summary_txt <- sprintf("%s -> %s SNPs%s", fmt_int(nb), fmt_int(na), retained)
    }
    mtext(sprintf("%s  -  %s", dataset_id, summary_txt),
          outer = TRUE, line = 1, cex = 1.15, font = 2)
}

open_pdf <- function(path) pdf(path, width = 20, height = 8.5)

# =============================================================================
# Plotting
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)

if (length(args) >= 1 && args[1] == "--all") {
    # ---------------- All datasets into one PDF ----------------
    if (length(args) < 4) {
        stop("Usage: Rscript plot_compare_site_stats.R --all <before_dir> <after_dir> <output.pdf>")
    }
    before_dir <- args[2]; after_dir <- args[3]; out_pdf <- args[4]

    pat <- "^rawg[0-9]{4}.*_sites\\.tsv\\.gz$"
    fb  <- list.files(before_dir, pattern = pat, full.names = TRUE)
    fa  <- list.files(after_dir,  pattern = pat, full.names = TRUE)
    names(fb) <- substr(basename(fb), 1, 8)
    names(fa) <- substr(basename(fa), 1, 8)
    ids <- sort(union(names(fb), names(fa)))

    if (length(ids) == 0) stop("No rawgXXXX*_sites.tsv.gz files found in either directory")

    cat(sprintf("Combining %d datasets into %s\n", length(ids), out_pdf))
    open_pdf(out_pdf)
    for (i in seq_along(ids)) {
        id <- ids[i]
        cat(sprintf("  [%d/%d] %s\n", i, length(ids), id))
        db <- read_sites(fb[id])
        da <- read_sites(fa[id])
        draw_compare_page(db, da, id)
        rm(db, da); invisible(gc())
    }
    invisible(dev.off())
    cat("Done.\n")

} else {
    # ---------------- One dataset ----------------
    if (length(args) < 4) {
        stop("Usage: Rscript plot_compare_site_stats.R <before.tsv.gz> <after.tsv.gz> <output.pdf> <dataset_id>")
    }
    before_file <- args[1]; after_file <- args[2]; out_pdf <- args[3]; dataset_id <- args[4]

    db <- read_sites(before_file)
    da <- read_sites(after_file)
    if (is.null(db)) message(sprintf("%s: no BEFORE file at %s", dataset_id, before_file))
    if (is.null(da)) message(sprintf("%s: no AFTER file at %s",  dataset_id, after_file))

    open_pdf(out_pdf)
    draw_compare_page(db, da, dataset_id)
    invisible(dev.off())
    cat(sprintf("%s: %s -> %s, written to %s\n", dataset_id,
                if (is.null(db)) "no file" else paste(fmt_int(nrow(db)), "SNPs"),
                if (is.null(da)) "no file" else paste(fmt_int(nrow(da)), "SNPs"),
                out_pdf))
}
