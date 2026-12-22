library(tidyverse)
library(SeuratObject)
library(Matrix)
library(edgeR)
library(qs2)

# Input and output
input_file <- file.path(getwd(), "TNC.qs2")
output_dir <- file.path(getwd(), "output", "standard_pipeline", "pseudobulk_PCA")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Samples and groups
sample_ids <- c("Ctrl1", "Ctrl2", "Ctrl3", "KO1", "KO2", "KO3")
sample_group <- factor(rep(c("Ctrl", "KO"), each = 3), levels = c("Ctrl", "KO"))
group_colors <- c(Ctrl = "#0000FF", KO = "#FF0000")

# Extract RNA counts
TNC <- qs_read(input_file, nthreads = 2L)
metadata <- TNC[[]]
rna <- TNC[["RNA"]]
counts_layers <- Layers(rna, search = "^counts($|\\.)")
if (length(counts_layers) > 1L) {
  rna <- JoinLayers(rna, layers = "counts", new = "counts")
  counts_layers <- "counts"
}
counts <- LayerData(rna, layer = counts_layers)
rm(TNC, rna)
invisible(gc())

# Aggregate counts by sample
sample <- metadata[colnames(counts), "orig.ident", drop = TRUE]
stopifnot(!anyNA(sample), setequal(sample, sample_ids))
sample_index <- match(sample, sample_ids)
sample_membership <- sparseMatrix(
  i = seq_len(ncol(counts)),
  j = sample_index,
  x = 1,
  dims = c(ncol(counts), length(sample_ids)),
  dimnames = list(colnames(counts), sample_ids)
)
pseudobulk <- as.matrix(counts %*% sample_membership)

# Filter genes and normalize counts
dge <- DGEList(counts = pseudobulk, group = sample_group)
keep <- filterByExpr(dge)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")
log_cpm <- cpm(dge, log = TRUE, prior.count = 2)

# PCA
pca <- prcomp(t(log_cpm), center = TRUE, scale. = FALSE)
variance_pct <- 100 * pca$sdev^2 / sum(pca$sdev^2)
scores <- tibble(
  sample = sample_ids,
  group = sample_group,
  cells = tabulate(sample_index, nbins = length(sample_ids)),
  raw_umi = unname(colSums(pseudobulk)),
  tmm_factor = dge$samples$norm.factors
) %>%
  bind_cols(as_tibble(pca$x))
variance <- tibble(PC = colnames(pca$x), variance_pct = variance_pct)

# PCA plot
pca_axes <- ggplot(scores, aes(PC1, PC2, colour = group)) +
  scale_colour_manual(values = group_colors, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  scale_x_continuous(expand = expansion(mult = 0.13)) +
  scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(
    x = sprintf("PC1 (%.1f%%)", variance_pct[1]),
    y = sprintf("PC2 (%.1f%%)", variance_pct[2])
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    legend.justification = "left",
    aspect.ratio = 1,
    plot.margin = margin(7, 12, 7, 7)
  )
pca_plot <- pca_axes + geom_point(size = 1.6)

ggsave(
  filename = file.path(output_dir, "overall_pseudobulk_PCA.pdf"),
  plot = pca_plot,
  width = 4.2,
  height = 3.6,
  device = grDevices::cairo_pdf
)
ggsave(
  filename = file.path(output_dir, "overall_pseudobulk_PCA.png"),
  plot = pca_plot,
  width = 4.2,
  height = 3.6,
  dpi = 300,
  bg = "white"
)

# Save PCA results
write_csv(scores, file.path(output_dir, "sample_scores.csv"))
write_csv(variance, file.path(output_dir, "explained_variance.csv"))

analysis_info <- c(
  paste("Cells aggregated:", sum(scores$cells)),
  paste("Input genes:", nrow(pseudobulk)),
  paste("Genes retained by edgeR filterByExpr:", sum(keep)),
  "Aggregation: sum RNA counts across cells within orig.ident.",
  "Transformation: TMM-normalized log2 CPM, prior count 2.",
  "PCA: centered across samples for each gene, with no unit-variance scaling.",
  "",
  capture.output(sessionInfo())
)
write_lines(analysis_info, file.path(output_dir, "analysis_info.txt"))

# PCA plot with group ellipses
angle <- seq(0, 2 * pi, length.out = 181)
unit_circle <- cbind(cos(angle), sin(angle))
ellipse_data <- scores %>%
  group_by(group) %>%
  group_modify(~ {
    xy <- as.matrix(select(.x, PC1, PC2))
    center <- colMeans(xy)
    covariance <- cov(xy)
    radius <- 1.15 * sqrt(max(mahalanobis(xy, center, covariance)))
    centered_boundary <- radius * unit_circle %*% chol(covariance)
    outward_normal <- centered_boundary %*% solve(covariance)
    outward_normal <- outward_normal / sqrt(rowSums(outward_normal^2))
    boundary <- sweep(centered_boundary + 4 * outward_normal, 2, center, "+")
    tibble(PC1 = boundary[, 1], PC2 = boundary[, 2])
  }) %>%
  ungroup()

pca_ellipse_plot <- pca_axes +
  geom_polygon(
    data = ellipse_data,
    aes(PC1, PC2, group = group, colour = group, fill = group),
    inherit.aes = FALSE,
    alpha = 0.08,
    linewidth = 0,
    show.legend = FALSE
  ) +
  geom_path(data = ellipse_data, aes(group = group), linewidth = 0.45, show.legend = FALSE) +
  scale_fill_manual(values = group_colors) +
  geom_point(size = 1.6)

ggsave(
  filename = file.path(output_dir, "pseudobulk_PCA_group_ellipses.pdf"),
  plot = pca_ellipse_plot,
  width = 4.2,
  height = 3.6,
  device = grDevices::cairo_pdf
)
ggsave(
  filename = file.path(output_dir, "pseudobulk_PCA_group_ellipses.png"),
  plot = pca_ellipse_plot,
  width = 4.2,
  height = 3.6,
  dpi = 300,
  bg = "white"
)
