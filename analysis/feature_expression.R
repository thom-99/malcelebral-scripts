# Selected-gene expression across cores and cell types.
# Functions only: source this file, then plot your chosen Seurat subset.
# Size = mean transcript count or metadata score; colour = mean distinct genes per cell.

library(dplyr)
library(ggplot2)

#-----------------------------------------------------------------------------------
# 1. Summarise original counts for a gene vector and display a core × cell-type dotplot.
# Zero-expression cells contribute to both means. Missing cell-type/core groups
# have no dot; groups below min_cells are omitted. No normalisation is applied.
# max_cutoff: percentile (integer 1–100) of plotted group means used as the
# maximum dot-size value. E.g. 99 caps sizes at the 99th percentile; higher
# values share the largest dot. Means and colours stay unchanged. NULL = no cap.
# palette: colour gradient, default "turbo"; use "viridis" for the previous palette.
# condition_column: optional metadata column for adjacent panels with shared scales.
#-----------------------------------------------------------------------------------
# plot_feature_expression
# Purpose: Summarize selected genes across cores and cell types using original counts.
# Returns: A ggplot dot plot sized by mean count or score and colored by mean distinct genes detected.
plot_feature_expression <- function(seurat, genes, cell_types = NULL,
                                    core_column = "TMA_core",
                                    cell_type_column = "cell_type", assay = "Xenium",
                                    min_cells = 1, max_dot_size = 7, size_column = NULL,
                                    max_cutoff = NULL, palette = "turbo",
                                    condition_column = NULL) {
  # 1. Check the requested genes and metadata, then select cells to summarise.
  if (!is.null(max_cutoff) && (!is.numeric(max_cutoff) || length(max_cutoff) != 1 ||
      !is.finite(max_cutoff) || max_cutoff < 1 || max_cutoff > 100 ||
      max_cutoff != floor(max_cutoff)))
    stop("max_cutoff must be NULL or an integer percentile from 1 to 100 (e.g. 99).")
  if (!is.character(genes) || !length(genes) || anyNA(genes) || any(!nzchar(genes)))
    stop("genes must be a nonempty character vector of gene names.")
  genes <- unique(genes)
  if (!assay %in% SeuratObject::Assays(seurat)) stop("Assay not found: ", assay)
  missing_genes <- setdiff(genes, rownames(seurat[[assay]]))
  if (length(missing_genes)) stop("Genes not found: ", paste(missing_genes, collapse = ", "))
  if (length(min_cells) != 1 || !is.numeric(min_cells) || !is.finite(min_cells) ||
      min_cells < 1 || min_cells != floor(min_cells)) stop("min_cells must be a positive integer.")
  metadata <- seurat[[]]
  required <- c(core_column, cell_type_column, size_column, condition_column)
  if (!all(required %in% names(metadata)))
    stop("Missing metadata columns: ", paste(setdiff(required, names(metadata)), collapse = ", "))
  if (!is.null(size_column) && !is.numeric(metadata[[size_column]]))
    stop("size_column must name a numeric metadata column.")
  metadata <- metadata |>
    transmute(cell = rownames(metadata), core = as.character(.data[[core_column]]),
              cell_type = as.character(.data[[cell_type_column]]),
              condition = if (is.null(condition_column)) "All" else .data[[condition_column]],
              size_value = if (is.null(size_column)) NA_real_ else .data[[size_column]]) |>
    filter(!is.na(core), nzchar(trimws(core)), !is.na(cell_type), nzchar(trimws(cell_type)),
           !is.na(condition), nzchar(trimws(as.character(condition))))
  if (!is.null(cell_types)) metadata <- filter(metadata, cell_type %in% cell_types)
  if (!is.null(size_column)) {
    missing_score <- !is.finite(metadata$size_value)
    if (any(missing_score)) warning(sum(missing_score), " cells omitted: missing/nonfinite ", size_column, ".")
    metadata <- metadata[!missing_score, , drop = FALSE]
  }
  if (!nrow(metadata)) stop("No cells match the requested core/cell-type metadata.")

  # 2. Count transcripts and distinct detected genes within EACH cell.
  # Read only selected genes; process split core layers without modifying the object.
  layers <- SeuratObject::Layers(seurat[[assay]], search = "^counts($|\\.)")
  if (!length(layers)) stop("No raw count layers found in assay ", assay, ".")
  per_cell <- bind_rows(lapply(layers, function(layer) {
    counts <- SeuratObject::LayerData(seurat, assay = assay, layer = layer, features = genes)
    if (!all(genes %in% rownames(counts)))
      stop("Some requested genes are missing from count layer ", layer, ".")
    data.frame(cell = colnames(counts),
               transcripts = as.numeric(Matrix::colSums(counts)),
               detected_genes = as.numeric(Matrix::colSums(counts > 0)))
  }))
  if (anyDuplicated(per_cell$cell))
    stop("Some cells occur in multiple count layers; use nonoverlapping raw count layers.")
  if (any(!metadata$cell %in% per_cell$cell)) stop("Raw counts are missing for some selected cells.")

  # 3. Average within condition/core/cell type, including zero-expression cells.
  summary <- inner_join(metadata, per_cell, by = "cell") |>
    mutate(size_value = if (is.null(size_column)) transcripts else size_value) |>
    group_by(condition, core, cell_type) |>
    summarise(cell_count = n(), mean_transcripts = mean(transcripts),
              mean_detected_genes = mean(detected_genes), mean_size = mean(size_value), .groups = "drop") |>
    filter(cell_count >= min_cells)
  if (!nrow(summary)) stop("No core/cell-type groups meet min_cells.")
  if (!is.factor(summary$condition))
    summary$condition <- factor(summary$condition, levels = unique(metadata$condition))
  summary$core <- factor(summary$core, levels = unique(metadata$core))
  type_order <- if (is.null(cell_types)) sort(unique(metadata$cell_type)) else unique(cell_types)
  summary$cell_type <- factor(summary$cell_type, levels = rev(type_order))

  # 4. Optionally cap the SIZE scale, leaving all group means unchanged.
  # Quantiles use all plotted group means, including zero and negative scores.
  size_limits <- NULL
  if (!is.null(max_cutoff)) {
    cutoff <- as.numeric(quantile(summary$mean_size, max_cutoff / 100))
    lower <- if (is.null(size_column)) 0 else min(summary$mean_size)
    size_limits <- c(lower, cutoff)
  }

  # 5. Return a ggplot; its data contain the uncapped means and cell counts.
  # Metadata scores can be negative: use an ordered size range with signed labels.
  size_scale <- if (is.null(size_column))
    scale_size_area(max_size = max_dot_size, name = "Mean transcripts\nper cell",
                    limits = size_limits) else
    scale_size_continuous(range = c(1, max_dot_size), name = paste("Mean", size_column),
                          limits = size_limits)
  size_scale$oob <- scales::squish
  plot <- ggplot(summary, aes(core, cell_type)) +
    geom_point(aes(size = mean_size, colour = mean_detected_genes)) +
    size_scale +
    scale_colour_viridis_c(option = palette, limits = c(0, length(genes)), name = "Mean distinct genes\ndetected per cell") +
    labs(x = "Core", y = NULL, title = "Selected-gene expression",
         subtitle = paste(length(genes), "genes in the selected set"),
         caption = paste0("Both averages include cells with no expression of the selected genes.",
                          if (!is.null(size_column)) "\nSmaller to larger dots indicate lower to higher mean scores, including negative values." else "",
                          if (!is.null(max_cutoff)) paste0("\nDot sizes are capped at ", signif(cutoff, 3),
                            "; higher values share the largest dot size.") else "")) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  if (!is.null(condition_column))
    plot <- plot + facet_grid(cols = vars(condition), scales = "free_x", space = "free_x") +
      theme(panel.spacing.x = grid::unit(0.4, "lines"),
            panel.border = element_rect(colour = "grey75", fill = NA, linewidth = 0.3),
            strip.background = element_rect(fill = "grey97", colour = "grey75", linewidth = 0.3))
  plot
}

# genes <- c("GENE1", "GENE2", "GENE3")
# p <- plot_feature_expression(seurat_filtered, genes = genes,
#                              core_column = "TMA_core",
#                              cell_types = c("Microglia", "Astrocytes"), min_cells = 10)
# Use the existing Pfal module score for size; colour still uses the genes vector:
# p <- plot_feature_expression(seurat_filtered, genes = genes, size_column = "Pfal_score1")
# Add condition_column = "endotype" for adjacent panels with shared size/colour scales.
# Add max_cutoff = 99 to reveal lower-score differences by capping the size scale.
# p
# ggsave("feature_expression.pdf", p, width = 10, height = 6)
