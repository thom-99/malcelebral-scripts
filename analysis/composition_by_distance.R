# Cell-type composition as a function of distance to infection.
# Functions only: source this file, then call the functions on your chosen subset.
# Usage and interpretation: docs/composition_by_distance.md

library(dplyr)
library(tidyr)
library(ggplot2)

#-----------------------------------------------------------------------------------
# 1. Calculate paired distance-bin versus outside-reference percentages.
# Cores are pooled within donor_column; each eligible donor contributes equally.
#-----------------------------------------------------------------------------------
# calculate_distance_composition
# Purpose: Compare cell-type percentages in each distance bin and the outside region within donors.
# Returns: A list of donor proportions, paired percentage-point differences, and donor-averaged summaries.
calculate_distance_composition <- function(seurat, ranges = c(10, 30, 100, 150),
                                           min_cells = 30, donor_column = "donor_id",
                                           cell_type_column = "cell_type",
                                           distance_column = "distance_to_infection_um") {
  bin_labels <- paste0("(", c(0, head(ranges, -1)), ", ", ranges, "]")
  outside_label <- paste0(">", max(ranges))
  region_labels <- c(bin_labels, outside_label)

  # Right-closed bins exclude zero; missing distances/types/donors are omitted.
  cell_metadata <- seurat[[]] |>
    transmute(donor_id = .data[[donor_column]],
              cell_type = as.character(.data[[cell_type_column]]),
              distance_um = .data[[distance_column]]) |>
    filter(is.finite(distance_um), distance_um > 0) |>
    drop_na() |>
    mutate(region = cut(distance_um, breaks = c(0, ranges, Inf),
                        labels = region_labels, right = TRUE))

  # Complete only observed donor-region pairs, retaining absent types as zero.
  donor_proportions <- cell_metadata |>
    count(donor_id, region, cell_type, name = "cell_count") |>
    complete(nesting(donor_id, region), cell_type, fill = list(cell_count = 0)) |>
    group_by(donor_id, region) |>
    mutate(region_cell_count = sum(cell_count),
           percentage = 100 * cell_count / region_cell_count) |>
    ungroup()

  eligible_proportions <- filter(donor_proportions, region_cell_count >= min_cells)
  outside_proportions <- eligible_proportions |>
    filter(region == outside_label) |>
    select(donor_id, cell_type, outside_percentage = percentage)
  paired_differences <- eligible_proportions |>
    filter(region != outside_label) |>
    rename(bin = region, bin_percentage = percentage) |>
    inner_join(outside_proportions, by = c("donor_id", "cell_type")) |>
    mutate(difference_pp = bin_percentage - outside_percentage)

  summary <- paired_differences |>
    group_by(bin, cell_type) |>
    summarise(bin_percentage = mean(bin_percentage),
              outside_percentage = mean(outside_percentage),
              difference_pp = mean(difference_pp), donor_count = n(), .groups = "drop")
  list(donor_proportions = donor_proportions,
       paired_differences = paired_differences, summary = summary)
}

#-----------------------------------------------------------------------------------
# 2. Display paired bin-versus-outside percentages.
# min_pct is a percentage-point effect threshold, not a significance threshold.
#-----------------------------------------------------------------------------------
# plot_distance_composition
# Purpose: Display paired donor means for each distance bin and its outside reference.
# Returns: A faceted ggplot with linked points for bin and outside percentages.
plot_distance_composition <- function(distance_composition, min_pct = 3,
                                      cell_types = NULL, title = NULL) {
  summary <- distance_composition$summary
  retained_types <- summary |>
    filter(abs(difference_pp) > min_pct) |>
    distinct(cell_type) |>
    pull(cell_type)
  if (!is.null(cell_types)) retained_types <- intersect(retained_types, cell_types)
  summary <- filter(summary, cell_type %in% retained_types)
  plot_values <- pivot_longer(summary, c(bin_percentage, outside_percentage),
                              names_to = "location", values_to = "percentage")

  ggplot(summary, aes(x = cell_type)) +
    geom_segment(aes(xend = cell_type, y = outside_percentage, yend = bin_percentage),
                 colour = "grey60") +
    geom_point(data = plot_values, aes(y = percentage, colour = location), size = 2.5) +
    scale_colour_manual(values = c(bin_percentage = "#C65A32", outside_percentage = "#347A9D"),
                        breaks = c("bin_percentage", "outside_percentage"),
                        labels = c("Bin", "Outside")) +
    facet_wrap(vars(bin)) + coord_flip() +
    labs(x = NULL, y = "Cell-type proportion (%)", colour = NULL, title = title,
         caption = "Paired donor means; outside > largest range; donors may differ between bins.") +
    theme_bw()
}

#---------------------------------------------------------------------------------
# 3. Display smooth composition curves, as raw percentages or centred changes.
# Inspired by prop_by_dist() in FrHi94/STPbml, scripts/R/FUNCTIONS.R:
# https://github.com/FrHi94/STPbml/blob/main/scripts/R/FUNCTIONS.R
# Fit one LOESS curve per replicate; average equally with pointwise 95% t intervals.
# delta = TRUE centres each replicate at a shared reference before summarising.
#-----------------------------------------------------------------------------------
# plot_distance_curves
# Purpose: Fit replicate-level composition curves over distance and average them by group.
# Returns: A faceted ggplot of smoothed percentages or changes from a reference distance.
plot_distance_curves <- function(seurat, cell_types = NULL,
                                 replicate_column = "sample_id", group_column = NULL,
                                 cell_type_column = "cell_type",
                                 distance_column = "distance_to_infection_um",
                                 bin_width = 20, max_distance = 300, min_cells = 30,
                                 span = 2, show_replicates = TRUE,
                                 include_zero = FALSE, delta = FALSE,
                                 reference_distance = NULL) {
  # 1. Extract metadata and keep cells within the requested distance range.
  metadata <- if (is.data.frame(seurat)) seurat else seurat[[]]
  cells <- metadata |>
    transmute(replicate_id = as.character(.data[[replicate_column]]),
              group = if (is.null(group_column)) "All" else as.character(.data[[group_column]]),
              cell_type = as.character(.data[[cell_type_column]]),
              distance_um = .data[[distance_column]]) |>
    drop_na() |>
    filter(nzchar(trimws(replicate_id)), nzchar(trimws(group)), nzchar(trimws(cell_type)),
           is.finite(distance_um), distance_um <= max_distance,
           if (include_zero) distance_um >= 0 else distance_um > 0)
  if (any((cells |> distinct(replicate_id, group) |> count(replicate_id))$n > 1))
    stop("Each replicate ID must belong to one metadata group.")

  # 2. Calculate percentages using ALL cell types before selecting panels.
  breaks <- unique(c(seq(0, max_distance, by = bin_width), max_distance))
  centres <- (head(breaks, -1) + tail(breaks, -1)) / 2
  if (delta) {
    if (is.null(reference_distance)) reference_distance <- min(centres)
    if (!is.numeric(reference_distance) || length(reference_distance) != 1 ||
        !is.finite(reference_distance) || reference_distance < min(centres) ||
        reference_distance > max(centres))
      stop("reference_distance must be between the first and last distance-bin centres.")
  }
  cells$bin <- as.integer(cut(cells$distance_um, breaks, include.lowest = TRUE))
  proportions <- cells |>
    count(group, replicate_id, bin, cell_type, name = "cell_count") |>
    complete(nesting(group, replicate_id, bin), cell_type, fill = list(cell_count = 0)) |>
    group_by(group, replicate_id, bin) |>
    mutate(total_cells = sum(cell_count), percentage = 100 * cell_count / total_cells) |>
    ungroup() |>
    mutate(distance_um = centres[bin]) |>
    filter(total_cells >= min_cells)
  if (!is.null(cell_types)) proportions <- filter(proportions, cell_type %in% cell_types)

  # 3. Fit one LOESS curve per replicate on a shared distance grid.
  grid <- seq(min(centres), max(centres), length.out = 100)
  if (delta) grid <- sort(unique(c(grid, reference_distance)))
  curves <- proportions |>
    group_by(group, replicate_id, cell_type) |>
    filter(n() >= 4) |>
    group_modify(function(data, keys) {
      fit <- loess(percentage ~ distance_um, data = data, span = span)
      percentage <- as.numeric(predict(fit, newdata = data.frame(distance_um = grid)))
      # No extrapolation or lines across bins excluded for low cell counts.
      supported <- as.integer(cut(grid, breaks, include.lowest = TRUE)) %in% data$bin
      percentage[!supported] <- NA_real_
      percentage <- pmin(100, pmax(0, percentage))
      if (delta) {
        baseline <- percentage[match(reference_distance, grid)]
        if (!is.finite(baseline))
          warning("Delta curve omitted for ", keys$replicate_id, " / ", keys$cell_type,
                  ": insufficient coverage at the reference distance (", reference_distance, " µm).")
        percentage <- percentage - baseline
      }
      tibble::tibble(distance_um = grid, percentage = percentage)
    }) |>
    ungroup()
  if (!nrow(curves)) stop("No curves: select available cell types and at least four bins per replicate meeting min_cells.")
  if (delta && !any(is.finite(curves$percentage)))
    stop("No curves have coverage at the reference distance; choose another reference_distance or reduce min_cells.")

  # 4. Average replicates equally; one replicate has no confidence band.
  summary <- curves |>
    group_by(group, cell_type, distance_um) |>
    summarise(replicate_count = sum(is.finite(percentage)),
              se = sd(percentage, na.rm = TRUE) / sqrt(replicate_count),
              percentage = if (replicate_count > 0) mean(percentage, na.rm = TRUE) else NA_real_,
              .groups = "drop") |>
    mutate(margin = qt(0.975, df = pmax(replicate_count - 1, 1)) * se,
           lower = pmax(if (delta) -100 else 0, percentage - margin),
           upper = pmin(100, percentage + margin))

  plot <- ggplot(summary, aes(distance_um, percentage, colour = group, fill = group))
  if (delta) plot <- plot + geom_hline(yintercept = 0, colour = "grey60", linetype = "dashed")
  plot <- plot +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA, na.rm = TRUE)
  if (show_replicates)
    plot <- plot + geom_line(data = curves, aes(group = interaction(group, replicate_id)),
                            alpha = 0.25, linewidth = 0.35, na.rm = TRUE)
  unit <- switch(replicate_column, sample_id = "sample", core_id = "core",
                 donor_id = "donor", "replicate")
  plot <- plot + geom_line(linewidth = 1, na.rm = TRUE) +
    facet_wrap(vars(cell_type), scales = "free_y") +
    labs(x = "Distance to nearest infection site (µm)",
         y = if (delta) "Δ cell-type composition (percentage points)" else "Cell-type percentage (%)",
         colour = group_column, fill = group_column,
         caption = paste0("Thick lines: average across ", unit, "s; each ", unit, " contributes equally.\n",
                          "Shaded bands: 95% confidence intervals for the average at each distance.",
                          if (delta) paste0("\nChanges are relative to each ", unit,
                                            "'s fitted percentage at ", reference_distance, " µm.") else "",
                          if (show_replicates) paste0("\nThin lines: individual ", unit, " curves.") else "")) +
    theme_classic()
  if (is.null(group_column)) plot <- plot + theme(legend.position = "none")
  plot
}
