# SCAVENGE: which cell types carry a trait's genetic risk?
# Inputs: single-cell ATAC (chromatin accessibility) data as a SummarizedExperiment,
#         and fine-mapped variants as a BED file with PIP in column 5 (GRCh38).
# Steps:  1) score each cell for overlap with risk variants (gchromVAR z-score)
#         2) take the top-scoring cells as seeds
#         3) spread the signal over a cell-similarity graph (random walk) to get
#            each cell's TRS (trait relevance score)
#         4) test each cell type against degree-matched random seeds
#
# Usage: edit Settings, then  Rscript scavenge_celltype_enrichment.R

suppressPackageStartupMessages({
  library(SCAVENGE); library(chromVAR); library(gchromVAR)
  library(SummarizedExperiment); library(BSgenome.Hsapiens.UCSC.hg38)
  library(data.table)
})
set.seed(9527)

# ---- Settings ----
se_file          <- "data/SE_Adult.rds"
bed_file         <- "data/CAD_finemap_grch38.bed"
out_dir          <- "results/CAD_adult"
exclude_clusters <- c("OUT", "GLIALPROG")
min_counts_cell  <- 1000
min_counts_peak  <- 10
n_permu          <- 1000
gamma            <- 0.05   # random-walk restart probability
k                <- 30     # neighbors in the cell graph

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- QC ----
se <- readRDS(se_file)
se <- se[, colSums(assay(se, "counts")) > min_counts_cell]
se <- se[, !is.na(se$cell_cluster) & !se$cell_cluster %in% exclude_clusters]
se <- se[rowSums(assay(se, "counts")) >= min_counts_peak, ]
message("After QC: ", nrow(se), " peaks x ", ncol(se), " cells")

# ---- 1. Per-cell trait enrichment ----
se      <- addGCBias(se, genome = BSgenome.Hsapiens.UCSC.hg38)
weights <- importBedScore(rowRanges(se), bed_file, colidx = 5)
bg      <- getBackgroundPeaks(se, niterations = 50)
dev     <- computeWeightedDeviations(se, weights = weights, background_peaks = bg)

z <- as.numeric(assays(dev)[["z"]])
names(z) <- colnames(se)
z <- z[is.finite(z)]

# ---- 2. Seeds and scale factor ----
seeds <- names(z)[seedindex(z_score = z, percent_cut = 0.05)]
if (length(seeds) == 0) stop("No seed cells: no cells are enriched for this trait.")
scale_factor <- cal_scalefactor(z_score = z, percent_cut = 0.01)
if (!is.finite(scale_factor) || scale_factor == 0) stop("Invalid scale factor.")

# ---- 3. Cell graph and TRS ----
counts <- assay(se, "counts")[, names(z)]
lsi    <- do_lsi(tfidf(counts, mat_binary = TRUE, TF = TRUE, log_TF = TRUE), dims = 30)
knn    <- getmutualknn(lsimat = lsi, num_k = k)

propagate <- function(graph, seed_cells) {
  np <- randomWalk_sparse(intM = graph, queryCells = seed_cells, gamma = gamma)
  setNames(as.numeric(np), rownames(graph))
}

# Drop cells the signal cannot reach, then score everything on the same graph
reachable <- propagate(knn, seeds) > 0
knn   <- knn[reachable, reachable]
seeds <- intersect(seeds, rownames(knn))

trs_from_seeds <- function(seed_cells) {
  max_min_scale(capOutlierQuantile(propagate(knn, seed_cells), q_ceiling = 0.95)) * scale_factor
}
trs_obs <- trs_from_seeds(seeds)

# ---- 4. Degree-matched permutation test ----
# Random seeds must be as well connected as the real ones; otherwise
# well-connected cell types would look enriched by chance.
deg <- rowSums(knn > 0)
sample_matched_seeds <- function() {
  avail  <- !(names(deg) %in% seeds)
  picked <- integer(0)
  for (d in deg[seeds]) {
    cand <- which(avail & deg == d)
    if (!length(cand)) cand <- which(avail & abs(deg - d) <= 1)
    if (!length(cand)) cand <- which(avail)
    p <- cand[sample.int(length(cand), 1)]
    picked <- c(picked, p)
    avail[p] <- FALSE                      # sample without replacement
  }
  names(deg)[picked]
}

cell_type  <- setNames(se$cell_cluster, colnames(se))[rownames(knn)]
cell_types <- sort(unique(cell_type))
median_by_type <- function(trs) sapply(cell_types, function(ct) median(trs[cell_type == ct]))

obs  <- median_by_type(trs_obs)
null <- t(replicate(n_permu, median_by_type(trs_from_seeds(sample_matched_seeds()))))

n_geq <- colSums(sweep(null, 2, obs, ">="))
p     <- (n_geq + 1) / (n_permu + 1)        # Phipson & Smyth 2010

res <- data.table(cell_type = cell_types, median_TRS = obs, n_permu_geq = n_geq,
                  p_value = p, p_adj = p.adjust(p, method = "BH"))
setorder(res, p_adj)
fwrite(res, file.path(out_dir, "celltype_enrichment.tsv"), sep = "\t")

# ---- Per-cell output for plotting ----
cd <- as.data.frame(colData(se))[rownames(knn), ]
fwrite(data.table(cell = rownames(knn), cell_type = cell_type, x = cd$x, y = cd$y,
                  z = z[rownames(knn)], seed = rownames(knn) %in% seeds, TRS = trs_obs),
       file.path(out_dir, "cell_scores.tsv"), sep = "\t")

print(res)
