#!/usr/bin/env Rscript
# Manhattan and Miami plots (topr) for the SL INT GWAS, R² >= 0.7: EUR, AFR, EUR/AFR Miami, and the
# EUR + AFR fixed-effects GWAMA meta-analysis. One label per genome-wide significant locus. Writes PNGs only.
#
# Run (cluster, via bsub): Rscript plot_topr_manhattan_sl_int.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(topr)
})

BASE <- "/project/verma_shared/projects/Liver_IDPs/analyses/hepatic_fat_gwas_oct2026"
RUN <- file.path(BASE, "SL_transformed")
FILES <- list(
  EUR  = file.path(RUN, "PMBB_EUR/Sumstats/PMBB_EUR.hepatic_fat.gwas.saige.r2_0.7.gz"),
  AFR  = file.path(RUN, "PMBB_AFR/Sumstats/PMBB_AFR.hepatic_fat.gwas.saige.r2_0.7.gz"),
  META = file.path(RUN, "Meta/PMBB_META_EUR_AFR_hepatic_fat_FE.out.gz")   # run_gwama_sl_int.sh, FE model
)
OUT_DIR <- file.path(BASE, "figures/topr")

P_KEEP <- 0.01      # only variants below this are read into memory / plotted
GWS <- 5e-8
REGION <- 2e6       # variants within 2 Mb of a locus lead share one label (chr19 signal spans ~19.2-19.7 Mb)
# Named leads (GRCh38): label the locus with gene + rsID when the locus contains this variant
KNOWN <- data.table(CHROM = c(19L, 22L), POS = c(19268740L, 43928847L),
                    rsid = c("rs58542926", "rs738409"), gene = c("TM6SF2", "PNPLA3"))


# ---------------------------------------------------------------- read
to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

read_saige <- function(f) {
  d <- fread(cmd = paste("zcat", shQuote(f)), select = c("chromosome", "base_pair_location", "p_value"))
  setnames(d, c("CHROM", "POS", "P"))
  d[, `:=`(CHROM = suppressWarnings(as.integer(sub("^chr", "", CHROM))), P = to_num(P))]
  d[!is.na(CHROM) & CHROM %in% 1:22 & is.finite(P) & P < P_KEEP]
}

read_gwama <- function(f) {
  # GWAMA has no chr/pos columns: parse them from rs_number (chrN_POS_REF_ALT)
  d <- fread(cmd = paste("zcat", shQuote(f)), select = c("rs_number", "p-value"))
  setnames(d, c("ID", "P"))
  d[, P := to_num(P)]
  d <- d[is.finite(P) & P < P_KEEP]
  parts <- tstrsplit(d$ID, "_", fixed = TRUE)
  d[, `:=`(CHROM = suppressWarnings(as.integer(sub("^chr", "", parts[[1]]))), POS = as.integer(parts[[2]]))]
  d[!is.na(CHROM) & CHROM %in% 1:22, .(CHROM, POS, P)]
}


# ---------------------------------------------------------------- one label per locus
nearest_gene <- function(chrom, pos) {
  g <- tryCatch(annotate_with_nearest_gene(data.frame(CHROM = chrom, POS = pos, P = 1e-10), build = 38)$Gene_Symbol[1],
                error = function(e) NA_character_)
  if (is.na(g) || g == "") paste0("chr", chrom, ":", pos) else g
}

add_locus_labels <- function(d, name) {
  # Gene_Symbol is what topr prints; every significant variant in a locus gets that locus's label,
  # so whichever variant topr picks as the top hit, the label is the same and appears once.
  d[, Gene_Symbol := ""]
  sig <- d[P < GWS][order(P)]
  cat(sprintf("\n%s: %s variants with P < %.0e\n", name, format(nrow(sig), big.mark = ","), GWS))
  while (nrow(sig) > 0) {
    lead <- sig[1]
    in_locus <- sig$CHROM == lead$CHROM & abs(sig$POS - lead$POS) <= REGION
    k <- KNOWN[CHROM == lead$CHROM & abs(POS - lead$POS) <= REGION]
    label <- if (nrow(k)) paste0(k$gene[1], " (", k$rsid[1], ")") else nearest_gene(lead$CHROM, lead$POS)
    d[CHROM == lead$CHROM & abs(POS - lead$POS) <= REGION & P < GWS, Gene_Symbol := label]
    cat(sprintf("  locus lead chr%d:%d  P = %.2e  -> label '%s'\n", lead$CHROM, lead$POS, lead$P, label))
    sig <- sig[!in_locus]
  }
  d
}


# ---------------------------------------------------------------- main
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
for (f in FILES) if (!file.exists(f)) stop("Missing input: ", f)
cat("Inputs:\n"); for (n in names(FILES)) cat(sprintf("  %-4s %s\n", n, FILES[[n]]))

eur  <- add_locus_labels(read_saige(FILES$EUR), "EUR")
afr  <- add_locus_labels(read_saige(FILES$AFR), "AFR")
meta <- add_locus_labels(read_gwama(FILES$META), "META (FE)")

# same y-axis for EUR, AFR and meta
ymax <- ceiling(max(-log10(c(min(eur$P), min(afr$P), min(meta$P))))) + 3
cat(sprintf("\nCommon y-axis max: %d\n", ymax))

save_png <- function(p, file, width = 14, height = 5) {
  ggsave(file.path(OUT_DIR, file), p, width = width, height = height, dpi = 300, bg = "white")
  cat("Saved:", file.path(OUT_DIR, file), "\n")
}

common <- list(annotate = GWS, annotate_with = "Gene_Symbol", build = 38, sign_thresh = GWS, region_size = REGION)

save_png(do.call(manhattan, c(list(eur, title = "EUR (N = 12,867)", ymax = ymax), common)),
         "SL_INT_EUR_manhattan.png")
save_png(do.call(manhattan, c(list(afr, title = "AFR (N = 4,540)", ymax = ymax), common)),
         "SL_INT_AFR_manhattan.png")
save_png(do.call(manhattan, c(list(meta, title = "EUR + AFR meta-analysis (N = 17,407)", ymax = ymax), common)),
         "SL_INT_META_EUR_AFR_FE_manhattan.png")
save_png(do.call(manhattan, c(list(list(eur, afr), ntop = 1,
                                   legend_labels = c("EUR (N = 12,867)", "AFR (N = 4,540)"),
                                   title = "Spleen - liver attenuation (INT): EUR (top) vs AFR (bottom)"), common)),
         "SL_INT_EUR_AFR_miami.png", height = 8)

cat("\nDone.\n")