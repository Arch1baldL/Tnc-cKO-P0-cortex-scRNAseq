library(ggplot2)
library(patchwork)
library(qs2)
library(Seurat)

input_file <- file.path(getwd(), "TNC.qs2")
output_dir <- file.path(getwd(), "output", "standard_pipeline")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

figure_width_cm <- 17.6
figure_height_cm <- figure_width_cm * 17 / 27
font_size_pt <- 8

sample_levels <- c("Ctrl1", "Ctrl2", "Ctrl3", "KO1", "KO2", "KO3")
sample_labels <- c(
  Ctrl1 = "Ctrl-1",
  Ctrl2 = "Ctrl-2",
  Ctrl3 = "Ctrl-3",
  KO1 = "KO-1",
  KO2 = "KO-2",
  KO3 = "KO-3"
)
sample_colors <- c(
  Ctrl1 = "#fee090",
  Ctrl2 = "#fc8d59",
  Ctrl3 = "#d73027",
  KO1 = "#3f51b5",
  KO2 = "#5c6bc0",
  KO3 = "#7986cb"
)
TNC <- qs_read(input_file)
TNC[["percent.ribo"]] <- PercentageFeatureSet(
  TNC,
  pattern = "^Rp[sl]"
)
metadata <- TNC[[]]

metadata$sample <- factor(as.character(metadata$orig.ident), levels = sample_levels)

violin_theme <- theme_classic(base_size = font_size_pt) +
  theme(
    plot.title = element_text(face = "bold", size = font_size_pt, hjust = 0.5),
    axis.title = element_text(size = font_size_pt),
    axis.text.x = element_text(
      size = font_size_pt,
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    axis.text.y = element_text(size = font_size_pt),
    axis.line = element_line(linewidth = 0.6),
    legend.position = "none"
  )

make_violin_panel <- function(metric, panel_title, y_labels = waiver()) {
  plot_data <- data.frame(sample = metadata$sample, value = metadata[[metric]])

  p <- ggplot(plot_data, aes(x = sample, y = value, fill = sample)) +
    geom_violin(
      trim = FALSE,
      scale = "width",
      color = "black",
      linewidth = 0.2
    ) +
    geom_boxplot(
      width = 0.12,
      outlier.shape = NA,
      fill = "white",
      color = "black",
      linewidth = 0.2
    ) +
    scale_x_discrete(labels = sample_labels, drop = FALSE) +
    scale_fill_manual(values = sample_colors, drop = FALSE) +
    scale_y_continuous(labels = y_labels, expand = expansion(mult = c(0.02, 0.08))) +
    labs(title = panel_title, x = "Sample", y = panel_title) +
    violin_theme

  p
}

p_nfeature <- make_violin_panel("nFeature_RNA", "Detected Genes", scales::label_comma())
p_ncount <- make_violin_panel("nCount_RNA", "Total RNA Counts", scales::label_comma())
p_mt <- make_violin_panel("percent.mt", "Mitochondrial Percentage")
p_ribo <- make_violin_panel("percent.ribo", "Ribosomal Percentage")

pie_data <- data.frame(
  sample = factor(sample_levels, levels = sample_levels),
  count = as.integer(table(metadata$sample)[sample_levels])
)
pie_data$label <- paste0(
  unname(sample_labels[as.character(pie_data$sample)]),
  "\n",
  format(pie_data$count, big.mark = ",", trim = TRUE)
)
pie_data$label_y <- cumsum(pie_data$count) - pie_data$count / 2
pie_data$label_color <- c(
  Ctrl1 = "black",
  Ctrl2 = "black",
  Ctrl3 = "white",
  KO1 = "white",
  KO2 = "white",
  KO3 = "black"
)[as.character(pie_data$sample)]

p_pie <- ggplot(pie_data, aes(x = "", y = count, fill = sample)) +
  geom_col(width = 1, color = "white", linewidth = 0.3) +
  geom_text(
    aes(y = label_y, label = label, color = label_color),
    size = font_size_pt / ggplot2::.pt,
    fontface = "bold",
    show.legend = FALSE
  ) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = sample_colors, drop = FALSE) +
  scale_color_identity() +
  labs(
    title = "Cells per Sample",
    caption = paste0("n=", format(sum(pie_data$count), big.mark = ",", trim = TRUE))
  ) +
  theme_void(base_size = font_size_pt) +
  theme(
    plot.title = element_text(face = "bold", size = font_size_pt, hjust = 0.5),
    plot.caption = element_text(hjust = 0, size = font_size_pt)
  )

p_relationship <- ggplot(metadata, aes(x = nCount_RNA, y = nFeature_RNA)) +
  stat_density_2d(
    color = "#2166ac",
    bins = 12,
    linewidth = 0.35,
    show.legend = FALSE
  ) +
  scale_x_log10() +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(title = "RNA Counts vs. Detected Genes", x = "RNA counts (log10 scale)", y = "Detected genes") +
  theme_classic(base_size = font_size_pt) +
  theme(
    plot.title = element_text(face = "bold", size = font_size_pt, hjust = 0.5),
    axis.text = element_text(size = font_size_pt),
    axis.line = element_line(linewidth = 0.6)
  )

qc_six_panel <- wrap_plots(
  p_pie,
  p_nfeature,
  p_ncount,
  p_relationship,
  p_mt,
  p_ribo,
  ncol = 3
)

pdf_file <- file.path(output_dir, "TNC_QC_six_panels_axis_labels.pdf")
png_file <- file.path(output_dir, "TNC_QC_six_panels_axis_labels.png")

ggsave(
  filename = pdf_file,
  plot = qc_six_panel,
  width = figure_width_cm,
  height = figure_height_cm,
  units = "cm",
  device = cairo_pdf
)

ggsave(
  filename = png_file,
  plot = qc_six_panel,
  width = figure_width_cm,
  height = figure_height_cm,
  units = "cm",
  dpi = 600
)
