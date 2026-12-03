#!/usr/bin/env Rscript
# Manhattan and Miami plots (topr) for the SL INT GWAS, R² >= 0.7: EUR, AFR, EUR/AFR Miami, and the
# EUR + AFR fixed-effects GWAMA meta-analysis. Peaks labelled with their FUMA lead SNP (GRCh38). Writes PNGs only.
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
REGION <- 2e6       # one label per ±2 Mb (chr19 signal spans ~19.2-19.7 Mb)
# Labels: FUMA lead SNPs per GWAS (leadSNPs.txt: EUR job 786554, AFR, META FE job 788361).
# Positions are GRCh38 (Ensembl), not FUMA's GRCh37.
FUMA_LEADS <- data.table(
  panel = c("EUR",      "EUR",        "AFR",      "META",     "META"),
  gene  = c("PNPLA3",   "TM6SF2",     "PNPLA3",   "PNPLA3",   "TM6SF2"),
  rsid  = c("rs738408", "rs58542926", "rs738409", "rs738409", "rs58542926"),
  CHROM = c(22L,        19L,          22L,        22L,        19L),
  POS   = c(43928850L,  19268740L,    43928847L,  43928847L,  19268740L),
  REF   = c("C",        "C",          "C",        "C",        "C"),
  ALT   = c("T",        "T",          "G",        "G",        "T"))
# FUMA leads inside a labelled locus: printed, not labelled
REPORT_ONLY <- data.table(panel = "META", gene = "ZNF101", rsid = "rs56408111",
                          CHROM = 19L, POS = 19682736L, REF = "T", ALT = "C")


# ---------------------------------------------------------------- read
to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

read_saige <- function(f) {
  d <- fread(cmd = paste("zcat", shQuote(f)),
             select = c("chromosome", "base_pair_location", "other_allele", "effect_allele", "p_value"))
  setnames(d, c("CHROM", "POS", "OA", "EA", "P"))
  d[, `:=`(CHROM = suppressWarnings(as.integer(sub("^chr", "", CHROM))), P = to_num(P))]
  d[!is.na(CHROM) & CHROM %in% 1:22 & is.finite(P) & P < P_KEEP]
}

read_gwama <- function(f) {
  # GWAMA has no chr/pos columns: parse them from rs_number (chrN_POS_REF_ALT)
  # GWAMA reference_allele = effect allele
  d <- fread(cmd = paste("zcat", shQuote(f)), select = c("rs_number", "reference_allele", "other_allele", "p-value"))
  setnames(d, c("ID", "EA", "OA", "P"))
  d[, P := to_num(P)]
  d <- d[is.finite(P) & P < P_KEEP]
  parts <- tstrsplit(d$ID, "_", fixed = TRUE)
  d[, `:=`(CHROM = suppressWarnings(as.integer(sub("^chr", "", parts[[1]]))), POS = as.integer(parts[[2]]))]
  d[!is.na(CHROM) & CHROM %in% 1:22, .(CHROM, POS, OA, EA, P)]
}


# ---------------------------------------------------------------- FUMA lead labels
find_variant <- function(d, name, L) {
  # Row of this variant (GRCh38 chr, pos, alleles in either order); stops unless exactly one match
  hit <- which(d$CHROM == L$CHROM & d$POS == L$POS &
               ((d$OA == L$REF & d$EA == L$ALT) | (d$OA == L$ALT & d$EA == L$REF)))
  if (length(hit) != 1) stop(sprintf("%s %s: found %d matching variants", name, L$rsid, length(hit)))
  hit
}

print_variant <- function(d, name, L, hit, what) {
  cat(sprintf("  %-4s %-10s chr%d:%d (GRCh38)  %s>%s (effect allele %s)  P = %.3e  %s\n",
              name, L$rsid, L$CHROM, L$POS, d$OA[hit], d$EA[hit], d$EA[hit], d$P[hit], what))
}

label_fuma_leads <- function(d, name) {
  # Label only the FUMA lead SNP of each peak. topr labels the lowest-P variant in each region,
  # so the lead must be that variant.
  cat(sprintf("\n%s labels:\n", name))
  d[, Gene_Symbol := ""]
  leads <- FUMA_LEADS[panel == name]
  for (i in seq_len(nrow(leads))) {
    L <- leads[i]
    hit <- find_variant(d, name, L)
    region_min <- d[CHROM == L$CHROM & abs(POS - L$POS) <= REGION, min(P)]
    if (d$P[hit] > region_min)
      stop(sprintf("%s %s: P %.3e is not the lowest in its region (%.3e); topr would label another variant",
                   name, L$rsid, d$P[hit], region_min))
    d[hit, Gene_Symbol := paste0(L$gene, " (", L$rsid, ")")]
    print_variant(d, name, L, hit, sprintf("-> '%s'", d$Gene_Symbol[hit]))
  }
  extra <- REPORT_ONLY[panel == name]
  for (i in seq_len(nrow(extra))) {
    L <- extra[i]
    print_variant(d, name, L, find_variant(d, name, L), sprintf("(%s; FUMA lead, not labelled)", L$gene))
  }
  # Warn about genome-wide significant peaks with no FUMA lead nearby (they would be unlabelled)
  sig <- d[P < GWS]
  far <- sig[!sapply(seq_len(nrow(sig)), function(j)
    any(leads$CHROM == sig$CHROM[j] & abs(leads$POS - sig$POS[j]) <= REGION))]
  if (nrow(far)) cat(sprintf("  WARNING: %d variants with P < %.0e are > 2 Mb from every lead (unlabelled), e.g. chr%d:%d\n",
                             nrow(far), GWS, far$CHROM[1], far$POS[1]))
  d
}


# ---------------------------------------------------------------- main
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
for (f in FILES) if (!file.exists(f)) stop("Missing input: ", f)
cat("Inputs:\n"); for (n in names(FILES)) cat(sprintf("  %-4s %s\n", n, FILES[[n]]))

eur  <- label_fuma_leads(read_saige(FILES$EUR), "EUR")
afr  <- label_fuma_leads(read_saige(FILES$AFR), "AFR")
meta <- label_fuma_leads(read_gwama(FILES$META), "META")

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