# BH (Benjamini-Hochberg) FDR correction on SMR results, then the HEIDI filter.
# Usage: Rscript bh_hits.R results.smr hits.smr
args <- commandArgs(trailingOnly = TRUE)
smr <- read.delim(args[1], check.names = FALSE)
smr$q_SMR <- p.adjust(smr$p_SMR, method = "BH")
hits <- subset(smr, q_SMR < 0.05 & p_HEIDI > 0.05)
write.table(hits, args[2], sep = "\t", quote = FALSE, row.names = FALSE)
