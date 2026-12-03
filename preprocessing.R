#'
#' Project: malcelebral : spatial analysis of celebral malaria samples
#' Script purpose: preprocessing ; filtering / finding-infection sites / distance to infection
#' --------------------------

library(Seurat)
library(qs2)
library(ggplot2)


#----------------------------
### 2. LOAD AND FILTER AND MERGE PLATES
#----------------------------

xenium_unfiltered2 <- qs_read("/mnt/storage-cold-data0/federico.tenedini/projects/CM_BRAIN/v1/0_data/Xenium_Plate2_cellpose.qs2", nthreads = 4)
xenium_unfiltered1 <- qs_read("/mnt/storage-cold-data0/federico.tenedini/projects/CM_BRAIN/v1/0_data/Xenium_Plate1_cellpose.qs2", nthreads = 4)

seurat <- merge(
  x = xenium_unfiltered1,
  y = xenium_unfiltered2,
  add.cell.ids = c("Plate1", "Plate2"),
  project = "Xenium_Merged"
)
seurat <- JoinLayers(seurat, assay = "Xenium")

### create a unique plate + core column (e.g., "Plate1_CoreA")
seurat$plate <- sub("_.*", "", colnames(seurat))
seurat$plate_core_id <- paste(seurat$plate, seurat$core_id, sep = "_")

### remove controls and unassigned, recompute counts
real.genes <- grep("^(Unassigned|NegControl|Codeword|Deprecated)", rownames(seurat[["Xenium"]]), value = TRUE, invert = TRUE)
seurat <- subset(seurat, features = real.genes)

counts.mat <- GetAssayData(seurat, assay = "Xenium", layer = "counts")
seurat$nCount_Xenium <- Matrix::colSums(counts.mat)
seurat$nFeature_Xenium <- Matrix::colSums(counts.mat > 0)


seurat <- subset(seurat, subset = nCount_Xenium >= 10 & nFeature_Xenium >= 5)

keep_cores <- names(which(table(seurat$plate_core_id) >= 500))
seurat <- subset(seurat, subset = plate_core_id %in% keep_cores)

### important !!!
### split by the unique plate_core_id (for SCTransform)
seurat[["Xenium"]] <- split(seurat[["Xenium"]], f = seurat$plate_core_id)

#----------------------------
### 3. SCT NORMALIZATION
#----------------------------

# Existing counts.x layers already represent cores; SCT fits each layer separately.

# NORMALIZATION VIA SCT
seurat <- seurat |>
  SCTransform(assay = "Xenium",
              variable.features.n = 3000,
              vst.flavor = "v2",
              min_cells = 3,
              conserve.memory = TRUE,
              seed.use = 42)

# Put corrected counts from the separate SCT models onto a common depth scale.
seurat <- PrepSCTFindMarkers(seurat, assay = "SCT", verbose = FALSE)


#----------------------------
### 4. PFAL SCORE, INFECTION AND DISTANCES
#----------------------------

# MODULE SCORE ON SCT DATA

pfal_genes <- grep("^PF3D7", rownames(seurat[["SCT"]]), value = TRUE) # find parasite probes

seurat <- AddModuleScore(seurat,
                         assay = "SCT",
                         slot = "data",
                         features = list(pfal_genes),
                         ctrl = 100,
                         name = "Pfal_score",
                         seed = 42)

# INSPECT SCORES, THEN SET infection_threshold 
png("img/descriptive/Pfal_modulescore_by_cores.png", width = 1500, height = 1200, res = 150)
boxplot(Pfal_score1 ~ factor(plate_core_id), data = seurat[[]], xlab = "", ylab = "Pfal module score", las = 2)
dev.off()

seurat$infected <- seurat$Pfal_score1 > 0.05


# STRICTER HOST FILTER — KEEP INFECTED CELLS AS DISTANCE REFERENCES
seurat <- subset(seurat, subset = infected | (nCount_Xenium >= 100 &  nFeature_Xenium >= 50))

# DISTANCE TO THE NEAREST INFECTED CELL, WITHIN EACH CORE
centroids <- lapply(Images(seurat), function(fov) {
  GetTissueCoordinates(seurat[[fov]], which = "centroids")
})
coordinates <- do.call(rbind, centroids)

# Align coordinates once; all subsequent indices refer to Seurat cell order.
cell_order <- match(colnames(seurat), coordinates$cell)
xy <- as.matrix(coordinates[cell_order, c("x", "y")])
seurat$distance_to_infection_um <- NA_real_

for (core in unique(seurat$core_id)) {
  core_cells <- which(seurat$core_id == core)
  infected_cells <- core_cells[seurat$infected[core_cells]]
  if (!length(infected_cells)) next         # No infected cells: retain NA distances.

  nearest <- RANN::nn2(
    data = xy[infected_cells, , drop = FALSE],
    query = xy[core_cells, , drop = FALSE],
    k = 1
  )

  # Infected cells match themselves and receive distance zero.
  seurat$distance_to_infection_um[core_cells] <- nearest$nn.dists[, 1]
}

#----------------------------
### 5. SAVE OBJECTS
#----------------------------

qs_save(seurat, "data/xenium_processed.qs2")
