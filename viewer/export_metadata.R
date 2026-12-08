export_viewer_metadata <- function(seurat, output, verified_mask_column = NULL) {
  if (is.character(seurat)) seurat <- qs2::qs_read(seurat)
  metadata <- seurat[[]]
  required <- c("plate", "plate_core_id", "endotype")
  missing <- setdiff(required, names(metadata))
  if (length(missing)) stop("Missing metadata columns: ", paste(missing, collapse = ", "))
  endotypes <- split(as.character(metadata$endotype), metadata$plate_core_id)
  conflicting <- names(Filter(function(x) length(unique(x[!is.na(x) & nzchar(x)])) > 1L,
                              endotypes))
  if (length(conflicting)) stop("Conflicting endotypes: ", paste(conflicting, collapse = ", "))
  optional <- c("donor_id", "brain_area", "cell_type", "Pfal_score1", "percent.mt")
  optional <- union(optional, grep("^(nCount_|nFeature_)", names(metadata), value = TRUE))
  cells <- data.frame(seurat_id = rownames(metadata),
                      metadata[c(required, intersect(optional, names(metadata)))],
                      row.names = NULL)
  if (!is.null(verified_mask_column)) {
    if (!verified_mask_column %in% names(metadata)) stop("Verified mask column is missing")
    labels <- as.character(metadata[[verified_mask_column]])
    if (any(!is.na(labels) & !grepl("^[1-9][0-9]*$", labels))) {
      stop("Verified mask labels must be positive integers or NA")
    }
    cells$mask_label <- labels
  }
  write.csv(cells, output, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% 2:3) {
    stop("Usage: Rscript export_metadata.R object.qs2 metadata.csv [verified_mask_column]")
  }
  export_viewer_metadata(args[[1]], args[[2]], if (length(args) == 3L) args[[3]])
}
