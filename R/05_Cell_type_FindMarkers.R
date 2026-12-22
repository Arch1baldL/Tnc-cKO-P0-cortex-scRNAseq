library(tidyverse)
library(Seurat)
library(qs2)

# Input and output
input_file <- file.path(getwd(), "TNC.qs2")
# GTF: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M33/gencode.vM33.primary_assembly.annotation.gtf.gz
annotation_file <- file.path(getwd(), "data", "gencode.vM33.primary_assembly.annotation.gtf.gz")
output_dir <- file.path(getwd(), "output", "standard_pipeline", "cell_type_markers")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Samples and cell types
sample_ids <- c("Ctrl1", "Ctrl2", "Ctrl3", "KO1", "KO2", "KO3")
sample_groups <- setNames(rep(c("Ctrl", "KO"), each = 3), sample_ids)
cell_types <- c(
  "RG", "NIPC", "GIPC", "OPC", "ASC", "EN", "IN", "CR",
  "MG", "Endo", "Fibro", "Epend", "RBC"
)
padj_cutoff <- 0.05

# Load data
TNC <- qs_read(input_file, nthreads = 2L)
rna <- TNC[["RNA"]]
metadata <- TNC[[]] %>%
  rownames_to_column("cell") %>%
  transmute(
    cell,
    sample = as.character(orig.ident),
    group = unname(sample_groups[sample]),
    cell_type
  )

stopifnot(
  identical(Layers(rna, search = "^data($|\\.)"), "data"),
  setequal(colnames(rna), metadata$cell),
  !anyNA(metadata$sample),
  setequal(metadata$sample, sample_ids),
  all(metadata$cell_type %in% c(cell_types, "lowQC", "Low-quality"))
)
rm(TNC)
invisible(gc())

# Count cells by sample and cell type
metadata <- metadata %>%
  filter(cell_type %in% cell_types)

by_sample <- table(
  factor(metadata$sample, levels = sample_ids),
  factor(metadata$cell_type, levels = cell_types)
)
sample_counts <- tibble(sample = sample_ids, group = unname(sample_groups)) %>%
  bind_cols(as_tibble(unclass(by_sample)))
write_csv(sample_counts, file.path(output_dir, "cell_counts.csv"))

# Find markers by cell type
marker_summary <- tibble(
  cell_type = cell_types,
  ctrl_cells = colSums(by_sample[sample_groups == "Ctrl", , drop = FALSE]),
  ko_cells = colSums(by_sample[sample_groups == "KO", , drop = FALSE])
)
results_by_type <- list()
tested_types <- marker_summary %>%
  filter(ctrl_cells >= 3L, ko_cells >= 3L) %>%
  pull(cell_type)

for (type in tested_types) {
  type_cells <- metadata %>%
    filter(cell_type == type)
  ctrl_cells <- type_cells$cell[type_cells$group == "Ctrl"]
  ko_cells <- type_cells$cell[type_cells$group == "KO"]

  # Subset the assay to the cells in this comparison to limit memory use.
  assay_subset <- subset(rna, cells = c(ko_cells, ctrl_cells))
  markers <- FindMarkers(
    object = assay_subset,
    cells.1 = ko_cells,
    cells.2 = ctrl_cells,
    slot = "data",
    test.use = "wilcox",
    min.pct = 0.01,
    logfc.threshold = 0,
    min.cells.group = 3,
    only.pos = FALSE,
    densify = FALSE,
    verbose = FALSE
  )
  rm(assay_subset)
  invisible(gc())

  results_by_type[[type]] <- markers %>%
    rownames_to_column("gene") %>%
    as_tibble()
}

# Save marker results
stopifnot(length(tested_types) > 0L)
results <- bind_rows(results_by_type, .id = "cell_type") %>%
  arrange(match(cell_type, cell_types), p_val_adj, p_val)

marker_counts <- results %>%
  group_by(cell_type) %>%
  summarise(
    tested_genes = n(),
    higher_in_ctrl = sum(p_val_adj < padj_cutoff & avg_log2FC < 0),
    higher_in_ko = sum(p_val_adj < padj_cutoff & avg_log2FC > 0),
    .groups = "drop"
  )
marker_summary <- marker_summary %>%
  left_join(marker_counts, by = "cell_type") %>%
  mutate(
    tested_genes = replace_na(tested_genes, 0L),
    status = case_when(
      !cell_type %in% tested_types ~ "Insufficient cells",
      tested_genes == 0L ~ "No genes tested",
      TRUE ~ "Tested"
    )
  )

write_csv(results, file.path(output_dir, "cell_type_markers.csv"))
write_csv(marker_summary, file.path(output_dir, "marker_summary.csv"))

analysis_info <- c(
  "RNA/data, Seurat FindMarkers Wilcoxon rank-sum test within each cell type.",
  "KO is ident.1 (pct.1); Ctrl is ident.2 (pct.2). Low-quality cells are excluded.",
  "min.pct = 0.01; logfc.threshold = 0; no cell subsampling.",
  "Significance: Bonferroni-adjusted P < 0.05. The test uses cells as observations.",
  "The test does not model within-sample dependence. Exploratory use only.",
  "",
  capture.output(sessionInfo())
)
write_lines(analysis_info, file.path(output_dir, "analysis_info.txt"))

# Prepare plot data
rm(rna, metadata, results_by_type)
invisible(gc())

type_colors <- c(
  RG = "#6A51A3", NIPC = "#315BA8", GIPC = "#D7301F", OPC = "#F5B70A",
  ASC = "#FCAE6B", EN = "#7FB3D5", IN = "#00B8A9", CR = "#C44E52",
  MG = "#009E73", Endo = "#7F9A3A", Fibro = "#8E6C8A", Epend = "#B5B35C"
)
plot_types <- marker_summary %>%
  filter(status == "Tested", cell_type != "RBC") %>%
  pull(cell_type)
plot_data <- results %>%
  filter(cell_type %in% plot_types)

# Filter genes for plotting
gene_names <- sort(unique(plot_data$gene))
annotation_source <- "GENCODE vM33 primary assembly (GRCm39)"
gtf <- read_tsv(
  annotation_file,
  col_names = c(
    "chromosome", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"
  ),
  col_types = cols_only(
    chromosome = col_character(),
    feature = col_character(),
    attributes = col_character()
  ),
  comment = "#",
  quote = ""
)
annotation <- gtf %>%
  filter(feature == "gene") %>%
  transmute(
    gene = str_match(attributes, 'gene_name "([^"]+)"')[, 2],
    gene_id = str_match(attributes, 'gene_id "([^".]+)([.][^"]*)?"')[, 2],
    biotype = str_match(attributes, 'gene_type "([^"]+)"')[, 2],
    chromosome = str_remove(chromosome, "^chr")
  )
stopifnot(
  nrow(annotation) > 0L,
  !anyNA(annotation)
)
rm(gtf)

# Cell Ranger uses Ensembl IDs for some features without a gene symbol.
annotation <- annotation %>%
  bind_rows(mutate(annotation, gene = gene_id))
sex_genes <- annotation %>%
  filter(chromosome %in% c("X", "Y")) %>%
  pull(gene)
pseudogenes <- annotation %>%
  filter(str_detect(biotype, fixed("pseudogene"))) %>%
  pull(gene)

excluded <- tibble(gene = gene_names) %>%
  mutate(
    annotation_reason = str_c(
      if_else(gene %in% sex_genes, "X/Y chromosome; ", ""),
      if_else(str_detect(gene, "^Hb[abdegmqz]([-0-9]|$)"), "Hemoglobin; ", ""),
      if_else(gene %in% pseudogenes, "Pseudogene; ", "")
    ),
    pattern_reason = case_when(
      str_detect(gene, "^ENSMUSG[0-9]+([.][0-9]+)?$") ~ "Ensembl ID only",
      str_detect(gene, "Rik$") ~ "Rik suffix",
      str_detect(gene, "^Gm") ~ "Gm prefix"
    ),
    reason = coalesce(na_if(str_remove(annotation_reason, "; $"), ""), pattern_reason),
    annotation = if_else(annotation_reason != "", annotation_source, "Gene-name display filter")
  ) %>%
  filter(!is.na(reason)) %>%
  select(gene, reason, annotation)
write_csv(
  excluded,
  file.path(output_dir, "excluded_genes.csv")
)

plot_data <- plot_data %>%
  anti_join(excluded, by = "gene")
stopifnot(nrow(plot_data) > 0L)
plot_types <- intersect(plot_types, plot_data$cell_type)
plot_bottom <- floor(min(0, plot_data$avg_log2FC))
plot_top <- ceiling(max(0, plot_data$avg_log2FC))
lower_label_band <- 3.65
upper_label_band <- 3.35

set.seed(2701)
plot_data <- plot_data %>%
  mutate(
    cell_type = factor(cell_type, levels = plot_types),
    type_x = as.integer(cell_type),
    x = type_x + runif(n(), -0.30, 0.30),
    significance = case_when(
      p_val_adj < padj_cutoff & avg_log2FC > 0 ~ "Higher in KO",
      p_val_adj < padj_cutoff & avg_log2FC < 0 ~ "Higher in Ctrl",
      TRUE ~ "Other tested genes"
    )
  )

# Select genes to label
# Break exact ties in log2FC by adjusted P and gene name.
labels <- plot_data %>%
  filter(avg_log2FC != 0) %>%
  mutate(side = if_else(avg_log2FC > 0, "Highest log2FC", "Lowest log2FC")) %>%
  group_by(cell_type, side) %>%
  arrange(desc(abs(avg_log2FC)), p_val_adj, match(gene, gene_names), .by_group = TRUE) %>%
  slice_head(n = 5L) %>%
  mutate(rank = row_number()) %>%
  ungroup() %>%
  mutate(
    label_y = if_else(
      side == "Highest log2FC",
      plot_top + 0.48 + (5 - rank) * 0.63,
      plot_bottom - 0.48 - (5 - rank) * 0.63
    )
  )

label_table <- labels %>%
  select(cell_type, side, rank, gene, avg_log2FC, p_val_adj, pct.1, pct.2, significance)
write_csv(
  label_table,
  file.path(output_dir, "top_bottom_5.csv")
)

# Log2 fold change plot
background <- filter(plot_data, significance == "Other tested genes")
significant <- filter(plot_data, significance != "Other tested genes")
panels <- tibble(x = seq_along(plot_types), cell_type = plot_types)
dot_plot <- ggplot() +
  annotate("rect",
    xmin = 0.27, xmax = length(plot_types) + 0.73,
    ymin = c(plot_top, plot_bottom - lower_label_band),
    ymax = c(plot_top + upper_label_band, plot_bottom), fill = "grey97"
  ) +
  geom_tile(
    data = panels, aes(x, y = 0, fill = cell_type), width = 0.83, height = 0.19,
    alpha = 0.52, show.legend = FALSE
  ) +
  scale_fill_manual(values = type_colors) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.27) +
  ggrastr::rasterise(
    geom_point(
      data = background,
      aes(x, avg_log2FC, colour = significance),
      size = 0.43,
      alpha = 0.15,
      stroke = 0
    ),
    dpi = 500,
    dev = "ragg"
  ) +
  ggrastr::rasterise(
    geom_point(
      data = significant,
      aes(x, avg_log2FC, colour = significance),
      size = 0.53,
      alpha = 0.47,
      stroke = 0
    ),
    dpi = 500,
    dev = "ragg"
  ) +
  geom_point(
    data = labels, aes(x, avg_log2FC, colour = significance),
    size = 1.25, alpha = 0.95, show.legend = FALSE
  ) +
  geom_text(
    data = labels, aes(type_x, label_y, label = gene),
    colour = "black", family = "Arial", size = 7 / ggplot2::.pt, lineheight = 0.85
  ) +
  scale_colour_manual(
    values = c("Higher in Ctrl" = "#0000FF", "Other tested genes" = "#888888", "Higher in KO" = "#FF0000"),
    limits = c("Higher in Ctrl", "Other tested genes", "Higher in KO"),
    labels = c(
      "Higher in Ctrl" = "Higher in Ctrl", "Other tested genes" = "NS",
      "Higher in KO" = "Higher in KO"
    ),
    name = NULL
  ) +
  guides(colour = guide_legend(override.aes = list(size = 2.6, alpha = 1, shape = 16))) +
  scale_x_continuous(
    breaks = panels$x, labels = panels$cell_type,
    limits = c(0.27, length(plot_types) + 0.73), expand = expansion(mult = 0)
  ) +
  scale_y_continuous(breaks = seq(2 * ceiling(plot_bottom / 2), plot_top, by = 2)) +
  coord_cartesian(ylim = c(plot_bottom - lower_label_band, plot_top + upper_label_band), expand = FALSE) +
  labs(
    x = "Cell type", y = expression(log[2] * " fold change (KO / Ctrl)"),
    title = "Cell-level Wilcoxon test"
  ) +
  theme_classic(base_size = 7, base_family = "Arial") +
  theme(
    plot.title = element_text(size = 7, hjust = 0.5, face = "plain"),
    plot.title.position = "plot",
    axis.title = element_text(size = 7),
    axis.text = element_text(size = 7, colour = "black"),
    legend.text = element_text(size = 7),
    legend.position = "top",
    legend.justification = "left"
  )

ggsave(
  filename = file.path(output_dir, "cell_type_log2fc.png"),
  plot = dot_plot,
  width = 600 / 72,
  height = 384 / 72,
  dpi = 300,
  bg = "white"
)
ggsave(
  filename = file.path(output_dir, "cell_type_log2fc.pdf"),
  plot = dot_plot,
  width = 600 / 72,
  height = 384 / 72,
  device = grDevices::cairo_pdf
)
