# Plot SCAVENGE results: TRS on the UMAP, and TRS by cell type.
# Usage: Rscript plot_scavenge.R results/CAD_adult

library(data.table); library(ggplot2)
args    <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else "results/CAD_adult"
cells   <- fread(file.path(out_dir, "cell_scores.tsv"))

colors <- c(ExNeu = "#0057e5", IN = "#41b6e6", AST = "#3ea908", OPC = "#f0cc2e",
            VASC = "#ec894d", MG = "#e50000", OL = "#e641b6")

p_umap <- ggplot(cells, aes(x, y, color = TRS)) +
  geom_point(size = 0.5, alpha = 0.6) +
  scale_color_viridis_c(limits = c(0, 7), oob = scales::squish) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_classic() + theme(legend.position = "none")
ggsave(file.path(out_dir, "umap_TRS.png"), p_umap, width = 3, height = 3, dpi = 600)

p_box <- ggplot(cells, aes(reorder(cell_type, -TRS, median), TRS, fill = cell_type)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, color = "gray30") +
  scale_fill_manual(values = colors, guide = "none") +
  coord_cartesian(ylim = c(0, 10)) +        # zooms in without dropping data
  labs(x = NULL, y = "TRS") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"))
ggsave(file.path(out_dir, "boxplot_TRS.png"), p_box, width = 4.8, height = 3, dpi = 600)
