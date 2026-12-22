library(tidyverse)
library(SeuratObject)
library(qs2)

# Input and output
input_file <- file.path(getwd(), "TNC.qs2")
output_dir <- file.path(getwd(), "output", "standard_pipeline", "tnc_violin")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Sample groups and colors
sample_ids <- c("Ctrl1", "Ctrl2", "Ctrl3", "KO1", "KO2", "KO3")
sample_groups <- setNames(rep(c("Ctrl", "KO"), each = 3), sample_ids)
group_colors <- c(Ctrl = "#0000FF", KO = "#FF0000")

# Extract normalized Tnc expression
TNC <- qs_read(input_file, nthreads = 2L)
rna <- TNC[["RNA"]]
metadata <- TNC[[]]
stopifnot(identical(Layers(rna, search = "^data($|\\.)"), "data"))
tnc_expression <- LayerData(rna, layer = "data", features = "Tnc")
sample <- metadata[colnames(tnc_expression), "orig.ident", drop = TRUE]
stopifnot(!anyNA(sample), setequal(sample, sample_ids))

cells <- tibble(
  sample = factor(sample, levels = sample_ids),
  group = factor(sample_groups[as.character(sample)], levels = c("Ctrl", "KO")),
  expression = as.numeric(tnc_expression)
)
rm(TNC, rna, metadata, tnc_expression)
invisible(gc())

# Tnc violin plot
# A common smoothing bandwidth makes the two distribution shapes comparable.
bandwidth <- stats::bw.nrd0(cells$expression)
p <- ggplot(cells, aes(group, expression, fill = group, colour = group)) +
  geom_violin(
    bw = bandwidth,
    scale = "width",
    trim = TRUE,
    width = 0.75,
    alpha = 0.35,
    linewidth = 0.45
  ) +
  ggrastr::rasterise(
    geom_point(
      position = position_jitter(width = 0.16, height = 0, seed = 2701),
      colour = "#252525", size = 0.20, alpha = 0.14, stroke = 0
    ),
    dpi = 600, dev = "ragg"
  ) +
  scale_colour_manual(values = group_colors, guide = "none") +
  scale_fill_manual(values = group_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  labs(x = NULL, y = "Log-normalized expression", title = expression(italic(Tnc))) +
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(
    plot.title = element_text(size = 7, hjust = 0.5),
    plot.title.position = "plot",
    axis.title = element_text(size = 7),
    axis.text = element_text(size = 7, colour = "black")
  )

ggsave(
  filename = file.path(output_dir, "tnc_violin.pdf"),
  plot = p,
  width = 2.55,
  height = 2.6,
  device = grDevices::cairo_pdf
)
ggsave(
  filename = file.path(output_dir, "tnc_violin.png"),
  plot = p,
  width = 2.55,
  height = 2.6,
  dpi = 600,
  bg = "white"
)

# Summarize expression by sample
sample_summary <- cells %>%
  group_by(sample, group) %>%
  summarise(
    cells = n(),
    detected_cells = sum(expression > 0),
    mean_log_normalized_expression = mean(expression),
    .groups = "drop"
  ) %>%
  mutate(detected_pct = 100 * detected_cells / cells)

write_csv(
  sample_summary,
  file.path(output_dir, "tnc_by_sample.csv")
)

# Summarize detection by group
group_summary <- sample_summary %>%
  group_by(group) %>%
  summarise(
    cells = sum(cells),
    detected_cells = sum(detected_cells),
    .groups = "drop"
  ) %>%
  mutate(detected_pct = 100 * detected_cells / cells)

print(group_summary)
