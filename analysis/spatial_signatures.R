# Spatial transcript signature plots
#
# Plot the positions of individual Xenium transcripts for marker sets you choose.
# Each core can have its own zoomed panel, labeled with its ID and endotype.
# See at the bottom for example usage.
#
# What you need:
# - A Seurat object with Xenium images, cell centroids, and metadata identifying
#   the plate and core of each cell. The default names are plate and plate_core_id.
#   Set plate_column and core_column to use different names. Endotype labels are
#   optional and use endotype_column (default: endotype).
# - Each plate's Xenium output folder with transcripts.parquet. The file needs
#   x_location, y_location, feature_name, and qv columns. Skip the import when
#   the object already contains the transcript coordinates you want to plot.
# - A named list of marker genes. Each list name becomes a plot label.
# - R packages from the project Pixi environment, including Arrow for import.
#
# Cell centroids and transcripts must use the same plate coordinates in microns.
# In an interactive R session, source this file and follow Example usage below.

library(Seurat)
library(qs2)
library(ggplot2)

# plot_spatial_signatures
# Purpose: Plot individual transcripts for the marker sets you select.
# Inputs: A Seurat object with molecule coordinates, a named list of markers
#         (signatures), and the list names to plot (cell_types). Core panels also
#         use core_column and show labels from endotype_column when available.
#         Set endotype_column = NULL to show only the core ID.
# Returns: A ggplot with a shared legend and panels by image or core.
plot_spatial_signatures <- function(seurat, signatures = spatial_signatures,
                                    cell_types = names(signatures),
                                    images = SeuratObject::Images(seurat),
                                    point_size = 0.25, alpha = 0.65, reverse_y = TRUE,
                                    color_table = spatial_signature_colors,
                                    by_core = FALSE, core_columns = 3,
                                    core_column = "plate_core_id",
                                    endotype_column = "endotype") {
  available_images <- SeuratObject::Images(seurat)
  if (!length(images) || !all(images %in% available_images)) {
    stop("Select at least one spatial image present in the Seurat object.")
  }

  signature_names <- names(signatures)
  if (!is.list(signatures) || !length(signatures) || is.null(signature_names) ||
      anyNA(signature_names) || any(!nzchar(signature_names)) ||
      anyDuplicated(signature_names) || "Shared" %in% signature_names) {
    stop("signatures must be a named list with unique cell-type labels. Shared is reserved for overlapping genes.")
  }
  if (!is.character(cell_types) || !length(cell_types) || anyNA(cell_types)) {
    stop("cell_types must be a nonempty character vector of signature labels.")
  }
  unknown <- setdiff(cell_types, signature_names)
  if (length(unknown)) stop("Unknown signature labels: ", paste(unknown, collapse = ", "))

  cell_types <- unique(cell_types)
  selected <- signatures[cell_types]
  valid_genes <- vapply(selected, function(genes) {
    is.character(genes) && !anyNA(genes) && all(nzchar(genes))
  }, logical(1))
  if (!all(valid_genes)) {
    stop("These signatures must contain character vectors of gene names: ",
         paste(cell_types[!valid_genes], collapse = ", "))
  }

  # Accept a named color vector or a data frame with type and color columns.
  if (is.data.frame(color_table) && all(c("type", "color") %in% names(color_table))) {
    color_table <- setNames(as.character(color_table$color), as.character(color_table$type))
  }
  if (!is.character(color_table) || is.null(names(color_table)) ||
      anyNA(names(color_table)) || any(!nzchar(names(color_table))) ||
      anyDuplicated(names(color_table)) || anyNA(color_table) || any(!nzchar(color_table))) {
    stop("color_table must be a named color vector or a data frame with type and color columns.")
  }
  missing_colors <- setdiff(cell_types, names(color_table))
  if (length(missing_colors)) {
    fallback <- grDevices::hcl.colors(length(missing_colors), palette = "Dynamic")
    color_table[missing_colors] <- fallback
  }
  if (!"Shared" %in% names(color_table)) color_table["Shared"] <- "#767676"

  genes_by_type <- lapply(selected, unique)
  genes <- unlist(genes_by_type, use.names = FALSE)
  types <- rep(cell_types, lengths(genes_by_type))
  # A transcript from a gene shared by selected signatures is drawn once.
  types[genes %in% genes[duplicated(genes)]] <- "Shared"
  type_by_gene <- setNames(types[!duplicated(genes)], unique(genes))

  coordinates <- lapply(unique(images), function(image) {
    fov <- seurat[[image]]
    molecule_sets <- lapply(names(fov), function(name) fov[[name]])
    molecule_sets <- Filter(function(layer) inherits(layer, "Molecules"), molecule_sets)
    dplyr::bind_rows(lapply(molecule_sets, function(layer) {
      genes <- intersect(names(type_by_gene), SeuratObject::Features(layer))
      if (!length(genes)) return(NULL)

      points <- SeuratObject::GetTissueCoordinates(layer, features = genes)
      points$image <- image
      points$assigned_type <- unname(type_by_gene[points$molecule])
      points
    }))
  })
  transcripts <- dplyr::bind_rows(coordinates)
  if (!nrow(transcripts)) {
    stop("No matching signature transcripts were found. Check that the selected images contain Xenium molecule coordinates.")
  }
  transcripts$image <- factor(transcripts$image, levels = unique(images))
  missing_images <- setdiff(images, as.character(transcripts$image))
  if (length(missing_images)) {
    warning("No matching signature transcripts in: ", paste(missing_images, collapse = ", "),
            call. = FALSE)
  }

  if (by_core) {
    transcripts <- zoom_signature_cores(transcripts, seurat, unique(images), core_column)
  }
  legend_types <- intersect(c(cell_types, "Shared"), transcripts$assigned_type)
  colors <- color_table[legend_types]
  position <- if (by_core) ggplot2::aes(panel_x, panel_y) else ggplot2::aes(x, y)
  plot <- ggplot2::ggplot(transcripts, position) +
    ggplot2::geom_point(ggplot2::aes(colour = assigned_type),
                        size = point_size, alpha = alpha, show.legend = TRUE) +
    ggplot2::scale_colour_manual(values = colors, limits = names(colors), name = "Cell type") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1))) +
    ggplot2::theme_void()
  if (by_core) {
    core_ids <- levels(transcripts$plate_core_id)
    core_labels <- setNames(core_ids, core_ids)
    metadata <- seurat[[]]
    if (!is.null(endotype_column) && endotype_column %in% names(metadata)) {
      endotypes <- split(as.character(metadata[[endotype_column]]), metadata[[core_column]])
      core_labels[] <- vapply(core_ids, function(core) {
        values <- trimws(endotypes[[core]])
        values <- sort(unique(values[!is.na(values) & nzchar(values)]))
        if (!length(values)) return(core)
        paste(core, paste(values, collapse = " / "), sep = " · ")
      }, character(1))
    }

    plot <- plot +
      ggplot2::facet_wrap(~plate_core_id, ncol = core_columns, drop = FALSE,
                          labeller = ggplot2::labeller(plate_core_id = core_labels)) +
      ggplot2::coord_fixed(xlim = c(-0.54, 0.54), ylim = c(-0.54, 0.54), expand = FALSE) +
      ggplot2::theme(strip.text = ggplot2::element_text(size = 13, face = "bold",
                                                       margin = ggplot2::margin(4, 0, 4, 0)))
  } else {
    plot <- plot + ggplot2::coord_fixed()
    if (length(unique(images)) > 1L) plot <- plot + ggplot2::facet_wrap(~image)
  }
  if (reverse_y) plot <- plot + ggplot2::scale_y_reverse()
  plot
}

# signature_core_bounds
# Purpose: Find the rectangle that encloses the cell centroids of each core.
# Inputs: A centroid table with cell, x, and y columns, and cell metadata with
#         cell IDs as row names, plus the name of the core column.
# Returns: A list of x and y ranges named by core ID.
signature_core_bounds <- function(centroids, metadata, core_column = "plate_core_id") {
  core_ids <- metadata[centroids$cell, core_column]
  valid <- is.finite(centroids$x) & is.finite(centroids$y) & !is.na(core_ids)
  cores <- split(centroids[valid, , drop = FALSE], core_ids[valid], drop = TRUE)
  lapply(cores, function(core) list(x = range(core$x), y = range(core$y)))
}

# zoom_signature_cores
# Purpose: Put transcripts into core panels and zoom each core without stretching it.
# Inputs: A transcript table with x, y, and image columns, the Seurat object
#         with its centroids and core metadata, the image names, and core_column.
# Returns: The cropped transcripts with core IDs and both original and panel coordinates.
zoom_signature_cores <- function(transcripts, seurat, images, core_column = "plate_core_id") {
  metadata <- seurat[[]]
  if (!core_column %in% names(metadata)) {
    stop("Missing core metadata column: ", core_column)
  }

  bounds_by_image <- setNames(lapply(images, function(image) {
    centroids <- SeuratObject::GetTissueCoordinates(seurat[[image]], which = "centroids")
    signature_core_bounds(centroids, metadata, core_column)
  }), images)
  core_ids <- unique(unlist(lapply(bounds_by_image, names), use.names = FALSE))

  cropped <- lapply(images, function(image) {
    points <- transcripts[which(transcripts$image == image), , drop = FALSE]
    points$plate_core_id <- rep(NA_character_, nrow(points))
    points$panel_x <- points$panel_y <- rep(NA_real_, nrow(points))
    nearest <- rep(Inf, nrow(points))
    bounds <- bounds_by_image[[image]]
    for (core in names(bounds)) {
      box <- bounds[[core]]
      inside <- which(points$x >= box$x[1] & points$x <= box$x[2] &
                      points$y >= box$y[1] & points$y <= box$y[2])
      dx <- points$x[inside] - mean(box$x)
      dy <- points$y[inside] - mean(box$y)
      distance <- dx^2 + dy^2
      # In an overlap, assign the transcript to the nearer box center.
      take <- distance < nearest[inside]
      rows <- inside[take]
      span <- max(diff(box$x), diff(box$y), 1)
      nearest[rows] <- distance[take]
      points$plate_core_id[rows] <- core
      points$panel_x[rows] <- dx[take] / span
      points$panel_y[rows] <- dy[take] / span
    }
    points[!is.na(points$plate_core_id), , drop = FALSE]
  })
  points <- dplyr::bind_rows(cropped)
  if (!nrow(points)) stop("No matching transcripts inside the selected core bounds.")
  points$plate_core_id <- factor(points$plate_core_id, levels = core_ids)
  points
}

# attach_signature_transcripts
# Purpose: Read Xenium transcript positions and attach them to a Seurat subset.
# Inputs: A Seurat object with centroids and metadata for plate_column and
#         core_column, a vector of Xenium folders named by the plate values
#         (plate_dirs), a named marker list (signatures), and labels (cell_types).
# Returns: A Seurat object with a molecule layer cropped to the selected cores.
attach_signature_transcripts <- function(seurat, plate_dirs, signatures = spatial_signatures,
                                         cell_types = names(signatures), min_qv = 20,
                                         plate_column = "plate", core_column = "plate_core_id") {
  unknown <- setdiff(cell_types, names(signatures))
  if (length(unknown)) stop("Unknown signature labels: ", paste(unknown, collapse = ", "))
  genes <- unique(unlist(signatures[cell_types], use.names = FALSE))
  if (!length(genes)) stop("Select at least one signature containing genes.")

  metadata <- seurat[[]]
  images <- SeuratObject::Images(seurat)
  if (!length(images)) stop("The Seurat subset needs spatial images.")
  missing_columns <- setdiff(c(plate_column, core_column), names(metadata))
  if (length(missing_columns)) {
    stop("Missing metadata columns: ", paste(missing_columns, collapse = ", "))
  }

  for (image in images) {
    fov <- seurat[[image]]
    centroids <- SeuratObject::GetTissueCoordinates(fov, which = "centroids")
    centroids <- centroids[centroids$cell %in% rownames(metadata), , drop = FALSE]
    if (!nrow(centroids)) next

    plate <- unique(as.character(metadata[centroids$cell, plate_column]))
    if (length(plate) != 1L || is.na(plate)) {
      stop("Could not identify one plate for image ", image, ".")
    }
    directory <- unname(plate_dirs[plate])
    if (length(directory) != 1L || is.na(directory) || !nzchar(directory)) {
      stop("Set the Xenium output directory for ", plate, ".")
    }
    path <- file.path(directory, "transcripts.parquet")
    if (!file.exists(path)) stop("Xenium transcript file unavailable: ", path)

    bounds <- signature_core_bounds(centroids, metadata, core_column)
    if (!length(bounds)) stop("No finite core centroid coordinates for image ", image, ".")

    # Query the union of per-core boxes so intervening tissue is left out.
    boxes <- lapply(bounds, function(box) {
      rlang::expr(x_location >= !!box$x[1] & x_location <= !!box$x[2] &
                  y_location >= !!box$y[1] & y_location <= !!box$y[2])
    })
    inside <- Reduce(function(left, right) rlang::expr((!!left) | (!!right)), boxes)
    points <- arrow::open_dataset(path, format = "parquet") |>
      dplyr::filter(qv >= min_qv, feature_name %in% genes, !!inside) |>
      dplyr::select(x = x_location, y = y_location, gene = feature_name) |>
      dplyr::collect() |>
      as.data.frame()

    if (!nrow(points)) {
      warning("No matching transcripts inside selected core bounds for ", image,
              ". Check that the Seurat centroids use Xenium plate coordinates in microns.",
              call. = FALSE)
      next
    }
    fov[["transcripts"]] <- SeuratObject::CreateMolecules(points)
    seurat[[image]] <- fov
  }
  seurat
}

# Xenium gene signatures copied from signatures.R for spatial plotting.
spatial_signatures <- list(
  Macrophage_senescent = c(
    "PLIN2", "CD44", "VCAN", "ANXA1", "CCL3", "FOSB", "CD52", "CCL4", "CXCL8", "PLAUR",
    "CXCL2", "TNFAIP3", "IL1B", "UPP1", "CXCL3", "EREG", "MARCO", "DUSP2", "PHLDA1", "KLF4",
    "CCL20", "CITED2", "ATP2B1-AS1", "CCL4L2", "AC015912.3", "TNFAIP6", "TREM1", "CCL3L1",
    "CXCL5", "DEFB1", "AGRP", "NFKBIA", "PID1", "CD83", "KYNU", "NFKBIZ", "CD36", "LYZ",
    "KLF6", "C15orf48", "IFI30", "AQP9", "S100A10", "SOD2", "BTG1", "IER2", "BCL2A1", "CTSL",
    "IER3", "ATF3", "CDKN1A", "IL1RN"
  ),
  REVs = c(
    "CLDN5", "ITM2A", "IFI27", "VWF", "TNFRSF6B", "RAMP3", "ABCB1", "CD59", "CRIP2", "ENG",
    "CLEC3B", "IGFBP3", "PTGDS", "SLC2A1", "RAMP2", "DUSP23", "MRTFB", "PRSS23", "NPDC1",
    "ELOVL7", "TSHZ2", "SLC16A1", "PLA1A", "IL1R1", "ACKR1", "ADAMTS6", "AFF3", "TPD52L1",
    "SLCO2A1", "SERPINA3", "CT45A1", "SELE", "CXCL11", "JAM2", "VWA1", "TCN2", "CALCRL",
    "LINC02147", "OSMR", "DEGS2", "ID1", "EDN1", "TGM2", "SOX7", "MAOA", "MFSD2A", "TM4SF1",
    "NOSTRIN", "PECAM1", "PON2"
  ),
  Microglia_LipoDAM_1 = c(
    "C1QC", "C1QB", "APOC1", "APOC2", "FCER1G", "C1QA", "TYROBP", "CTSB", "CD14", "APOE",
    "ALOX5AP", "TREM2", "FTL", "TMSB4X", "CD68", "IFI30", "CAPG", "LAPTM5", "CTSD", "CTSL",
    "TMIGD3", "S100A11", "FTH1", "NPC2", "CD74", "VSIG4", "CTSZ", "FABP5", "CYBA", "HLA-DRA",
    "AIF1", "CD63", "PLIN2", "UCP2", "HMOX1", "HAMP", "GAPDH", "FCGR1A", "TYMP", "PSAP",
    "ATP6V1F", "FPR1", "HLA-DRB1", "SH3BGRL3", "HLA-DPA1", "PFN1", "CD81", "ATP6V0C", "MSR1"
  ),
  Microglia_LipoDAM_2 = c(
    "AC131944.1", "C1QC", "APOC1", "CD14", "C1QB", "APOE", "APOC2", "CTSB", "C1QA", "CD74",
    "FCGR1A", "ALOX5AP", "TREM2", "SLC1A3", "LAPTM5", "FPR1", "RNASET2", "SLC11A1", "VSIG4",
    "HLA-DRA", "PSAP", "HTRA1", "IL1B", "CTSL", "HLA-DRB1", "RGS16", "C3", "SCIN", "SLC16A3",
    "TYMP", "OLR1", "SAMSN1", "SLC2A5", "BHLHE41", "FCGBP", "AL034397.3", "HAMP", "HSP90B1",
    "FCGR3A", "FMNL2", "CALR", "TMIGD3", "CD68", "LPAR6", "RGS1", "MSR1", "CTSC", "GRB2",
    "ALOX5"
  ),
  cBEC_1 = c(
    "CLDN5", "IFI27", "ITM2A", "SLC2A1", "RGCC", "TSC22D1", "VWF", "EPAS1", "CRIP2", "GNG11",
    "IGFBP7", "SPARC", "ID1", "ENG", "CD59", "HLA-E", "SPARCL1", "MT2A", "MYL12B", "ITGA6",
    "CD320", "EDN1", "RNASE1", "FLT1", "LY6E", "IFITM1", "BSG", "TNFRSF6B", "CLEC3B", "ABCB1",
    "RAMP2", "PODXL", "ESAM", "ID3", "ABCG2", "PECAM1", "HLA-A", "LGALS3", "S100A10", "PON2",
    "EGFL7", "VAMP5", "TMEM123", "ICAM2", "HLA-B", "ADGRF5", "SPTBN1", "CD34", "TAGLN2",
    "ABLIM1"
  ),
  Neutrophiles = c(
    "S100A8", "S100A9", "IFITM2", "NAMPT", "S100A12", "S100A6", "SOD2", "STXBP2", "NEAT1",
    "H3F3A", "LITAF", "RIPOR2", "S100A4", "SLC25A37", "BCL2A1", "CSF3R", "IL1R2", "G0S2",
    "FOLR3", "BCL6", "MXD1", "FCGR3B", "LCP1", "NCF1", "BASP1", "IGF2R", "S100A11", "CD55",
    "LIMK2", "PLAUR"
  ),
  NK = c(
    "GNLY", "NKG7", "GZMB", "CCL5", "CST7", "PRF1", "GZMA", "IL32", "GZMH", "CD7", "CTSW",
    "S100A4", "HCST", "KLRD1", "CD247", "RAC2", "CCL4", "CD52", "PTPRCAP", "CRIP1", "IL2RG",
    "ARL4C", "FGFBP2", "SPON2", "PLAAT4", "TRBC1", "CD48", "CD3E", "TRBC2", "KLRK1", "SKAP1",
    "CD3D", "CLIC3", "PLAC8", "GZMM", "LINC00861", "CCL4L2", "SAMD3", "PYHIN1", "KLRC2",
    "KLRB1", "CD3G", "LCK", "ZAP70", "LINC00299", "TBX21", "S1PR5", "LINC01871", "DENND2D",
    "HOPX"
  ),
  gdT = c(
    "CCL5", "NKG7", "IL32", "GZMA", "CST7", "KLRD1", "GZMB", "CD247", "RAC2", "CD7", "FYN",
    "PRF1", "CCL4", "GNLY", "IL2RG", "CTSW", "ETS1", "CD3D", "PTPRCAP", "CMC1", "GZMH",
    "SKAP1", "TRBC1", "TRBC2", "CD2", "CD3G", "CD3E", "ITGA4", "KLRK1", "TOX", "FGFBP2",
    "PYHIN1", "RUNX3", "TRG-AS1", "LINC00861", "LCK", "CD96", "THEMIS", "IKZF3", "SPON2",
    "SAMD3", "BCL11B", "LAG3", "ZAP70", "LINC02446", "GRAP2", "ARL4C", "SLC38A1", "ITK", "CD48"
  ),
  TEX = c(
    "FYN", "PRKCH", "CD247", "SKAP1", "TOX", "CBLB", "ETS1", "PARP8", "IQGAP2", "ARAP2",
    "IKZF3", "SLFN12L", "SLC38A1", "THEMIS", "ITGA4", "STAT4", "BCL11B", "RUNX3", "CARD11",
    "SAMD3", "CAMK4", "PRKCQ", "PTPN22", "ITK", "CD96", "PYHIN1", "GRAP2", "DTHD1", "ZNF831",
    "LINC01934", "CNOT6L", "MCTP2", "ARHGEF3", "TC2N", "PPP2R2B", "NCALD", "TRG-AS1",
    "PITPNC1", "PPP1R16B", "AOAH", "CLEC2D", "STK39", "KLF12", "ATP8A1", "PIP4K2A", "VAV3",
    "LRBA", "STIM1", "MLLT3", "CCDC88C"
  ),
  Endothelial_Cells = c(
    "CLDN5", "VWF", "TMSB10", "CLEC3B", "SLC2A1", "ID1", "PECAM1", "EPAS1", "CD59"
  )
)

# Bright warm hues for vascular markers and bright cool hues for immune markers.
spatial_signature_colors <- c(
  REVs = "#E83B57",
  cBEC_1 = "#F17819",
  Endothelial_Cells = "#E032A7",
  Macrophage_senescent = "#0866EF",
  Microglia_LipoDAM_1 = "#00A7DD",
  Microglia_LipoDAM_2 = "#00ACA4",
  Neutrophiles = "#00A36B",
  NK = "#7655F0",
  gdT = "#A337DE",
  TEX = "#227FA7",
  Shared = "#767676"
)

# Example usage
# Run these lines from the project root in an interactive R session.
# source("scripts/analysis/spatial_signatures.R")
# seurat <- qs2::qs_read("data/xenium_processed.qs2")
# plate_dirs <- c(Plate1 = "/path/to/Plate1", Plate2 = "/path/to/Plate2")
# keep <- c("Plate1_31", "Plate2_31")
# Change these strings to the equivalent column names in your object.
# plate_column <- "plate"
# core_column <- "plate_core_id"
# endotype_column <- "endotype"
# metadata <- seurat[[]]
# cells <- rownames(metadata)[metadata[[core_column]] %in% keep]
# seurat_filtered <- subset(seurat, cells = cells)
#
# Supply your own markers here, or use signatures <- spatial_signatures.
# signatures <- list(Vascular = c("CLDN5", "VWF"), Macrophage = c("ANXA1", "PLIN2"))
# cell_types <- c("Vascular", "Macrophage")
# seurat_filtered <- attach_signature_transcripts(
#   seurat_filtered, plate_dirs, signatures, cell_types,
#   plate_column = plate_column, core_column = core_column
# )
# p <- plot_spatial_signatures(
#   seurat_filtered, signatures, cell_types, by_core = TRUE,
#   core_column = core_column, endotype_column = endotype_column,
#   color_table = c(Vascular = "#E83B57", Macrophage = "#0866EF")
# )
# print(p)
# ggplot2::ggsave("spatial_signatures.png", p, width = 10, height = 6, dpi = 300)


seurat <- qs_read("data/xenium_processed.qs2")
keep <- c("Plate2_31","Plate2_21","Plate2_39","Plate1_31","Plate1_34") #all CM2
seurat_filtered <- subset(seurat, subset = plate_core_id %in% keep)

plate_dirs <- c(
  Plate1 = Sys.getenv("XENIUM_PLATE1_DIR","/mnt/storage-data0/federico.tenedini/data/spatial/xenium_Pl1/Plate1"),
  Plate2 = Sys.getenv("XENIUM_PLATE2_DIR","/mnt/storage-data0/federico.tenedini/data/spatial/xenium_Pl2/Plate2")
)
cell_types <- names(spatial_signatures)
seurat_filtered <- attach_signature_transcripts(seurat_filtered, plate_dirs,spatial_signatures, cell_types)
p <- plot_spatial_signatures(seurat_filtered, spatial_signatures, cell_types = c("Macrophage_senescent","REVs"),
 by_core = TRUE, point_size = 0.05)

on_top <- "Macrophage_senescent"
p$data <- p$data[order(p$data$assigned_type == on_top), , drop = FALSE]

p
