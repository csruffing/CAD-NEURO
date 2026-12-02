# Colocalization of two GWAS traits at shared loci (coloc.abf).
# For each locus: take a window around the lead SNP, keep SNPs present in both
# GWAS and in the LD reference panel, then ask whether the two traits share one
# causal variant (PP.H4) or have two different ones (PP.H3).
#
# Usage: edit the Settings block, then run  Rscript coloc_gwas_pair.R

library(data.table)
library(coloc)

# ---- Settings ----
window_kb      <- 500
min_snps_coloc <- 10
ref_panel_dir  <- "/path/to/1000G_EUR_Phase3_plink"  # one .bim file per chromosome
ref_prefix     <- "1000G.EUR.QC"

trait1 <- list(                                       # case-control trait
  name = "CAD", file = "data/CAD_grch37.tsv", type = "cc",
  N_cases = 122733, N_controls = 424528,
  cols = c(chr = "CHR", pos = "BP", snp = "SNP", beta = "BETA", se = "SE"))

trait2 <- list(                                       # quantitative trait
  name = "executive_function", file = "data/EXF_grch37.tsv", type = "quant",
  N = 427037,
  cols = c(chr = "CHR", pos = "BP", snp = "SNP", beta = "BETA", se = "SE"))

loci_file <- "data/CAD_EXF_conjfdr_loci.csv"          # needs columns chrnum, chrpos
out_file  <- "results/CAD_EXF_coloc.tsv"

# ---- Functions ----
read_gwas <- function(cfg) {
  dt <- fread(cfg$file, select = unname(cfg$cols))
  setnames(dt, unname(cfg$cols), names(cfg$cols))
  dt[, `:=`(chr = sub("^chr", "", as.character(chr)), pos = as.integer(pos))]
  dt <- dt[is.finite(beta) & is.finite(se) & se > 0]
  unique(dt, by = "snp")                              # coloc fails on duplicate IDs
}

panel_cache <- new.env()
get_panel <- function(chr) {                          # SNP IDs in the reference panel
  if (is.null(panel_cache[[chr]])) {
    bim <- file.path(ref_panel_dir, paste0(ref_prefix, ".", chr, ".bim"))
    if (!file.exists(bim)) stop("Missing reference panel file: ", bim)
    panel_cache[[chr]] <- fread(bim, header = FALSE, select = 2)[[1]]
  }
  panel_cache[[chr]]
}

make_dataset <- function(dt, cfg) {
  ds <- list(snp = dt$snp, beta = dt$beta, varbeta = dt$se^2, type = cfg$type)
  if (cfg$type == "cc") {
    ds$N <- cfg$N_cases + cfg$N_controls
    ds$s <- cfg$N_cases / ds$N
  } else {
    ds$N   <- cfg$N
    ds$sdY <- 1   # assumes a standardized trait; if not, supply MAF instead
  }
  ds
}

coloc_locus <- function(locus_chr, locus_pos, g1, g2) {
  lo <- locus_pos - window_kb * 1000
  hi <- locus_pos + window_kb * 1000
  w1 <- g1[chr == locus_chr & pos %between% c(lo, hi)]
  w2 <- g2[chr == locus_chr & pos %between% c(lo, hi)]

  shared <- Reduce(intersect, list(w1$snp, w2$snp, get_panel(locus_chr)))
  if (length(shared) < min_snps_coloc) return(NULL)
  w1 <- w1[match(shared, w1$snp)]
  w2 <- w2[match(shared, w2$snp)]

  res     <- coloc.abf(make_dataset(w1, trait1), make_dataset(w2, trait2))
  snp_res <- as.data.table(res$results)
  pp4_col <- grep("^SNP\\.PP\\.H4", names(snp_res), value = TRUE)[1]
  top     <- which.max(snp_res[[pp4_col]])

  data.table(
    locus         = paste0(locus_chr, "_", locus_pos),
    n_snps        = length(shared),
    PP.H3         = res$summary[["PP.H3.abf"]],
    PP.H4         = res$summary[["PP.H4.abf"]],
    top_snp       = snp_res$snp[top],
    top_snp_PP.H4 = snp_res[[pp4_col]][top])
}

# ---- Run ----
g1   <- read_gwas(trait1)
g2   <- read_gwas(trait2)
loci <- fread(loci_file)

results <- rbindlist(lapply(seq_len(nrow(loci)), function(i) {
  tryCatch(
    coloc_locus(as.character(loci$chrnum[i]), as.integer(loci$chrpos[i]), g1, g2),
    error = function(e) { message("Locus ", i, " failed: ", conditionMessage(e)); NULL })
}))

dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
fwrite(results, out_file, sep = "\t")

# Significant: shared variant more likely than distinct variants
fwrite(results[PP.H3 < 0.5 & PP.H4 > 0.5 & top_snp_PP.H4 > 0.1],
       sub("\\.tsv$", "_sig.tsv", out_file), sep = "\t")
# Strong: PP.H4 dominates and one SNP stands out
fwrite(results[PP.H4 > 0.7 & PP.H4 / (PP.H3 + PP.H4) > 0.8 & top_snp_PP.H4 > 0.2],
       sub("\\.tsv$", "_strong.tsv", out_file), sep = "\t")

message(nrow(results), " of ", nrow(loci), " loci tested")
