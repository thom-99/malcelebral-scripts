library(Seurat)
library(qs2)

# plot_spatial_signatures
# Purpose: Map individual Xenium transcripts for the selected cell-type signatures.
# Returns: A ggplot with transcript coordinates and a cell-type legend, faceted by image when needed.
plot_spatial_signatures <- function(seurat, signatures = spatial_signatures,
                                    cell_types = names(signatures),
                                    images = SeuratObject::Images(seurat),
                                    point_size = 0.25, alpha = 0.65, reverse_y = TRUE,
                                    color_table = spatial_signature_colors) {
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

  legend_types <- intersect(c(cell_types, "Shared"), transcripts$assigned_type)
  colors <- color_table[legend_types]
  plot <- ggplot2::ggplot(transcripts, ggplot2::aes(x, y, colour = assigned_type)) +
    ggplot2::geom_point(size = point_size, alpha = alpha, show.legend = TRUE) +
    ggplot2::scale_colour_manual(values = colors, limits = names(colors), name = "Cell type") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1))) +
    ggplot2::coord_fixed() +
    ggplot2::theme_void()
  if (length(unique(images)) > 1L) plot <- plot + ggplot2::facet_wrap(~image)
  if (reverse_y) plot <- plot + ggplot2::scale_y_reverse()
  plot
}

# attach_signature_transcripts
# Purpose: Import Xenium molecules inside the selected cores' centroid bounding boxes.
# Returns: The Seurat object with a signature transcript layer on each selected image.
attach_signature_transcripts <- function(seurat, plate_dirs, signatures = spatial_signatures,
                                         cell_types = names(signatures), min_qv = 20) {
  unknown <- setdiff(cell_types, names(signatures))
  if (length(unknown)) stop("Unknown signature labels: ", paste(unknown, collapse = ", "))
  genes <- unique(unlist(signatures[cell_types], use.names = FALSE))
  if (!length(genes)) stop("Select at least one signature containing genes.")

  metadata <- seurat[[]]
  images <- SeuratObject::Images(seurat)
  if (!length(images) || !all(c("plate", "plate_core_id") %in% names(metadata))) {
    stop("The Seurat subset needs spatial images and plate and plate_core_id metadata.")
  }

  for (image in images) {
    fov <- seurat[[image]]
    centroids <- SeuratObject::GetTissueCoordinates(fov, which = "centroids")
    centroids <- centroids[centroids$cell %in% rownames(metadata), , drop = FALSE]
    if (!nrow(centroids)) next

    plate <- unique(as.character(metadata[centroids$cell, "plate"]))
    if (length(plate) != 1L || is.na(plate)) {
      stop("Could not identify one plate for image ", image, ".")
    }
    directory <- unname(plate_dirs[plate])
    if (length(directory) != 1L || is.na(directory) || !nzchar(directory)) {
      stop("Set the Xenium output directory for ", plate, ".")
    }
    path <- file.path(directory, "transcripts.parquet")
    if (!file.exists(path)) stop("Xenium transcript file unavailable: ", path)

    core_ids <- metadata[centroids$cell, "plate_core_id"]
    valid <- is.finite(centroids$x) & is.finite(centroids$y) & !is.na(core_ids)
    if (!any(valid)) stop("No finite core centroid coordinates for image ", image, ".")

    # Query the union of per-core boxes so intervening tissue is left out.
    cores <- split(centroids[valid, , drop = FALSE], core_ids[valid], drop = TRUE)
    boxes <- lapply(cores, function(core) {
      rlang::expr(x_location >= !!min(core$x) & x_location <= !!max(core$x) &
                  y_location >= !!min(core$y) & y_location <= !!max(core$y))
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

# Warm vascular hues and cool immune hues, with a distinct color per signature.
spatial_signature_colors <- c(
  REVs = "#8F2344",
  cBEC_1 = "#D65A22",
  Endothelial_Cells = "#D64A8C",
  Macrophage_senescent = "#173B75",
  Microglia_LipoDAM_1 = "#2866BC",
  Microglia_LipoDAM_2 = "#1A92B4",
  Neutrophiles = "#007D79",
  NK = "#544AA0",
  gdT = "#7653B5",
  TEX = "#5E83A5",
  Shared = "#767676"
)

# Run the selected-core plot when this file is executed with Rscript.
if (sys.nframe() == 0L) {
  seurat <- qs_read("data/xenium_processed.qs2")
  keep <- c("Plate2_31", "Plate2_21", "Plate2_39", "Plate1_31", "Plate1_34")
  missing_cores <- setdiff(keep, seurat$plate_core_id)
  if (length(missing_cores)) {
    stop("Selected cores were not found: ", paste(missing_cores, collapse = ", "))
  }
  seurat_filtered <- subset(seurat, subset = plate_core_id %in% keep)

  # Set XENIUM_PLATE1_DIR to the Plate 1 output folder before running.
  plate_dirs <- c(
    Plate1 = Sys.getenv("XENIUM_PLATE1_DIR","/mnt/storage-data0/federico.tenedini/data/spatial/xenium_Pl1/Plate1"),
    Plate2 = Sys.getenv("XENIUM_PLATE2_DIR","/mnt/storage-data0/federico.tenedini/data/spatial/xenium_Pl2/Plate2"))
  cell_types <- names(spatial_signatures)
  seurat_filtered <- attach_signature_transcripts(seurat_filtered, plate_dirs,
                                                  spatial_signatures, cell_types)
  plot <- plot_spatial_signatures(seurat_filtered, spatial_signatures, cell_types)

  dir.create("img/descriptive", recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave("img/descriptive/spatial_signatures.png", plot,
                  width = 12, height = 7, dpi = 300)
}
