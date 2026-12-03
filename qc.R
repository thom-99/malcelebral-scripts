library(dplyr)
library(ggplot2)

# Spatial QC ------------------------------------------------------------------

# plot_spatial_qc
# Purpose: Map cell centroids across Xenium images and optionally label cores.
# Returns: A ggplot colored by a numeric QC metric or drawn in gray.
plot_spatial_qc <- function(seurat, colour_column = "nFeature_Xenium",
                            core_column = "TMA_core", label_cores = TRUE,
                            point_size = 0.2, label_size = 2,
                            facet_images = TRUE, reverse_y = TRUE) {
  # 1. Collect coordinates and align metadata by cell name.
  images <- Seurat::Images(seurat)
  if (!length(images)) stop("The object has no spatial images with cell coordinates.")
  coordinates <- bind_rows(lapply(images, function(image) {
    xy <- Seurat::GetTissueCoordinates(seurat[[image]], which = "centroids")
    xy$image <- image
    xy
  }))
  metadata <- seurat[[]]
  required <- c(colour_column, if (label_cores) core_column)
  if (!all(required %in% names(metadata)))
    stop("Missing metadata columns: ", paste(setdiff(required, names(metadata)), collapse = ", "))
  if (!is.null(colour_column) && !is.numeric(metadata[[colour_column]]))
    stop("colour_column must name a numeric metadata column, or be NULL.")
  metadata$cell <- rownames(metadata)
  cells <- inner_join(coordinates, metadata, by = "cell") |>
    filter(is.finite(x), is.finite(y))
  if (!nrow(cells)) stop("No cell coordinates could be matched to the metadata.")

  # 2. Plot every cell, optionally coloured by a numeric QC measurement.
  plot <- ggplot(cells, aes(x, y))
  if (is.null(colour_column)) {
    plot <- plot + geom_point(size = point_size, colour = "grey60")
  } else {
    plot <- plot + geom_point(aes(colour = .data[[colour_column]]), size = point_size) +
      scale_colour_viridis_c(name = colour_column, na.value = "grey80")
  }

  # 3. Label each core at its median cell coordinates within each image.
  if (label_cores) {
    centres <- cells |>
      filter(!is.na(.data[[core_column]])) |>
      group_by(image, core = .data[[core_column]]) |>
      summarise(x = median(x), y = median(y), .groups = "drop")
    plot <- plot + geom_label(data = centres, aes(label = core),
                             size = label_size, colour = "black", fill = "white")
  }
  if (facet_images && length(unique(cells$image)) > 1)
    plot <- plot + facet_wrap(vars(image))
  if (reverse_y) plot <- plot + scale_y_reverse()
  plot + coord_fixed() + theme_void() +
    theme(plot.background = element_rect(fill = "white", colour = NA))
}

# source("scripts/qc.R")
# plot_spatial_qc(seurat, colour_column = "nFeature_Xenium")
# plot_spatial_qc(seurat, colour_column = "nCount_Xenium")
# plot_spatial_qc(seurat, colour_column = "log10GenesperUMI")
# plot_spatial_qc(seurat, colour_column = NULL, label_cores = FALSE)
# Set facet_images = FALSE only when images share one global coordinate system.

# Other QC --------------------------------------------------------------------

# plot_cores_by_donor
# Purpose: Show which cores belong to each donor and color them by brain area or endotype.
# Returns: A ggplot tile chart with one tile per donor-core pair.
plot_cores_by_donor <- function(seurat, core_column = "plate_core_id",
                                donor_column = "donor_id", area_column = "brain_area",
                                color_by = c("brain_area", "endotype"),
                                endotype_column = "endotype") {
  color_by <- match.arg(color_by)
  fill_column <- if (color_by == "brain_area") area_column else endotype_column
  metadata <- seurat[[]]
  required <- c(core_column, donor_column, fill_column)
  if (!all(required %in% names(metadata))) {
    stop("Missing metadata columns: ", paste(setdiff(required, names(metadata)), collapse = ", "))
  }

  core_data <- metadata |>
    transmute(core = as.character(.data[[core_column]]),
              donor = as.character(.data[[donor_column]]),
              fill_value = as.character(.data[[fill_column]])) |>
    distinct() |>
    arrange(donor, core)
  if (anyDuplicated(core_data[c("donor", "core")])) {
    stop("Each donor-core pair must have a single ", fill_column, " value.")
  }
  core_data$core <- factor(core_data$core, levels = rev(unique(core_data$core)))

  fill_label <- if (color_by == "brain_area") "Brain area" else "Endotype"
  plot <- ggplot(core_data, aes(x = donor, y = core, fill = fill_value)) +
    geom_tile(width = 0.9, height = 0.9) +
    labs(title = paste("Cores by donor and", tolower(fill_label)),
         x = "Donor", y = "TMA core", fill = fill_label) +
    theme_minimal(base_size = 13) +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1))

  if (color_by == "brain_area") {
    plot <- plot + scale_fill_manual(values = c(
      "medulla" = "#F8766D",
      "occipital cortex" = "#00BA38",
      "temporal cortex" = "#619CFF"
    ))
  }
  plot
}

# plot_core_qc_distributions
# Purpose: Inspect per-core QC metrics with histograms ordered by core median.
# Returns: A ggplot for one metric or a patchwork for multiple metrics.
plot_core_qc_distributions <- function(seurat,
                                       features = c("nFeature_Xenium", "nCount_Xenium"),
                                       core_column = "TMA_core", bins = 30,
                                       ncol = 4, decreasing = FALSE) {
  metadata <- if (is.data.frame(seurat)) seurat else seurat[[]]
  required <- c(core_column, features)
  if (!all(required %in% names(metadata)))
    stop("Missing metadata columns: ", paste(setdiff(required, names(metadata)), collapse = ", "))
  if (length(bins) != 1 || !is.numeric(bins) || !is.finite(bins) || bins < 1 || bins != floor(bins))
    stop("bins must be a positive integer.")

  plots <- lapply(features, function(feature) {
    if (!is.numeric(metadata[[feature]])) stop(feature, " must be numeric.")
    cells <- metadata |>
      transmute(core = as.character(.data[[core_column]]), value = .data[[feature]]) |>
      filter(!is.na(core), nzchar(trimws(core)), is.finite(value))
    if (!nrow(cells)) stop("No valid cells for ", feature, ".")
    core_order <- cells |>
      group_by(core) |>
      summarise(median = median(value), .groups = "drop") |>
      arrange(median, core) |>
      pull(core)
    if (decreasing) core_order <- rev(core_order)
    cells$core <- factor(cells$core, levels = core_order)

    ggplot(cells, aes(value)) +
      geom_histogram(bins = bins, fill = "#347A9D", colour = "white", linewidth = 0.15) +
      facet_wrap(vars(core), ncol = ncol) +
      labs(title = feature, x = "Value per cell", y = "Number of cells",
           caption = paste("Cores ordered by median:", if (decreasing) "high to low." else "low to high.")) +
      theme_classic()
  })
  if (length(plots) == 1) plots[[1]] else patchwork::wrap_plots(plots, ncol = 1)
}

# p <- plot_core_qc_distributions(seurat, bins = 40)
# plot_core_qc_distributions(seurat, features = "nCount_Xenium", bins = 50,
#                            decreasing = TRUE)
# ggsave("data/results/core_qc_distributions.pdf", p, width = 12, height = 10)

