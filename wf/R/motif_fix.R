# Regenerate only the motif deviation objects of a finished project.
#
# Rebuilds the per-run motif Seurat objects and their h5ad conversions from a
# saved ArchRProject, using the fixed
# getDeviation_ArchR (chromVAR z-scores, no log2(x + 1), NA kept as NaN).
# Motifs, cells, metadata, images, and impute weights are taken from the
# previous outputs so old and new objects differ only in the motif values.
#
# Usage:
#   Rscript motif_fix.R <archrproject_dir> <old_seurat_dir>

library("ArchR")
library("Matrix")
library("Seurat")
library("stringr")

source("/root/wf/R/seurat.R")
source("/root/wf/R/getDeviation_ArchR.R")

set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
archrproj_path <- args[1]
old_seurat_dir <- args[2]

addArchRThreads(threads = 8)

proj <- loadArchRProject(archrproj_path, showLogo = FALSE)

# Previous motif Seurat objects ------------------------------------------------
old_paths <- sort(list.files(
  old_seurat_dir, pattern = "_SeuratObjMotif\\.rds$", full.names = TRUE
))
if (length(old_paths) == 0) {
  stop("No *_SeuratObjMotif.rds files found in ", old_seurat_dir)
}
old_objs <- lapply(old_paths, readRDS)
old_features <- rownames(old_objs[[1]])
for (obj in old_objs) {
  if (!identical(rownames(obj), old_features)) {
    stop("Previous motif Seurat objects do not share the same motifs.")
  }
}
if (any(grepl("^no-motif-deviation-features", old_features))) {
  stop("Previous run produced no motif deviation features; nothing to fix.")
}
message("Previous objects: ", length(old_objs), " runs, ",
        length(old_features), " motifs.")

# Map Seurat feature names (underscores replaced by dashes) back to ArchR
# MotifMatrix feature names.
feature_df <- .getFeatureDF(head(getArrowFiles(proj), 2), "MotifMatrix")
z_names <- as.character(feature_df$name[as.character(feature_df$seqnames) == "z"])
seurat_style <- gsub("_", "-", z_names)
archr_names <- vapply(old_features, function(f) {
  hit <- z_names[seurat_style == f]
  if (length(hit) != 1) {
    stop("Cannot map motif '", f, "' to a unique MotifMatrix feature (",
         length(hit), " matches).")
  }
  hit
}, character(1))

# Reuse saved weights, repairing paths after the project has been downloaded.
impute_weights <- getImputeWeights(proj)
missing_weights <- character()
if (!is.null(impute_weights)) {
  project_files <- list.files(archrproj_path, recursive = TRUE, full.names = TRUE)
  for (i in seq_along(impute_weights$Weights)) {
    weight <- impute_weights$Weights[[i]]
    # In-memory weight matrices do not need path repair.
    if (!is.character(weight)) next
    if (length(weight) != 1L || is.na(weight)) {
      stop("Invalid saved imputation weight path at index ", i)
    }
    if (file.exists(weight)) next
    candidates <- project_files[basename(project_files) == basename(weight)]
    if (length(candidates) > 1L) {
      stop("Ambiguous relocated imputation weight file: ", weight)
    }
    if (length(candidates) == 1L) {
      impute_weights$Weights[[i]] <- normalizePath(candidates)
      message("Relocated imputation weights: ", candidates)
    } else {
      missing_weights <- c(missing_weights, weight)
    }
  }
}
if (is.null(impute_weights) || length(impute_weights$Weights) == 0L ||
    length(missing_weights) > 0L) {
  warning("Saved imputation weight files unavailable; recomputing with Spectral dims. ",
          "Results may differ from those using the original weights. Missing paths: ",
          paste(missing_weights, collapse = ", "))
  proj <- addImputeWeights(proj, reducedDims = "Spectral")
  impute_weights <- getImputeWeights(proj)
}

# Fixed deviation matrix (same steps as the fixed archr_motifs.R) --------------
dev_score <- getDeviation_ArchR(
  ArchRProj = proj,
  name = paste0("z:", unname(archr_names)),
  imputeWeights = impute_weights
)
motif_cell_names <- rownames(getCellColData(proj))

dev_score2 <- dev_score[
  !is.infinite(rowSums(dev_score, na.rm = TRUE)), , drop = FALSE
]
colnames(dev_score2) <- motif_cell_names
all_zero <- names(which(rowSums(dev_score2 != 0, na.rm = TRUE) == 0))
dev_score2 <- dev_score2[
  which(!rownames(dev_score2) %in% c(all_zero)), , drop = FALSE
]
message("Motifs kept after filtering: ", nrow(dev_score2), " of ",
        length(archr_names))
message("NA/NaN deviations: ", sum(is.na(as.matrix(dev_score2))))

dev_score3 <- Matrix(as.matrix(dev_score2), sparse = TRUE)

# Rebuild per-run motif Seurat objects ---------------------------------------
rebuild_motif_object <- function(old, matrix) {
  run_id <- unique(old$Sample)
  if (length(run_id) != 1) stop("Expected one Sample per motif object.")

  cols <- which(sub("#.*$", "", colnames(matrix)) == run_id)
  mat <- matrix[, cols, drop = FALSE]
  colnames(mat) <- sub("-.*$", "", sub("^[^#]*#", "", colnames(mat)))
  if (anyDuplicated(colnames(mat)) || !setequal(colnames(mat), colnames(old))) {
    stop("Cells in the ArchRProject do not match the previous motif object ",
         "for run ", run_id)
  }
  mat <- mat[, colnames(old), drop = FALSE]

  meta <- old@meta.data
  drop_cols <- grepl("^(nCount|nFeature)_", colnames(meta)) |
    colnames(meta) == "orig.ident"
  meta <- meta[, !drop_cols, drop = FALSE]

  object <- Seurat::CreateSeuratObject(
    counts = Seurat::CreateAssayObject(counts = mat),
    assay = "Spatial",
    meta.data = meta
  )
  if (length(old@images) > 0) {
    image <- old@images[[1]][Seurat::Cells(object)]
    Seurat::DefaultAssay(object = image) <- "Spatial"
    object[[names(old@images)[1]]] <- image
  }
  object
}

seurat_objs <- list()
for (i in seq_along(old_objs)) {
  obj <- rebuild_motif_object(old_objs[[i]], dev_score3)
  run_id <- unique(obj$Sample)
  saveRDS(obj, file = paste0(run_id, "_SeuratObjMotif.rds"))
  seurat_objs[[i]] <- obj
}
rm(old_objs)
gc()

all_m <- list()
for (i in seq_along(seurat_objs)) {
  all_m[[i]] <- Seurat::RenameCells(
    seurat_objs[[i]],
    new.names = paste0(
      unique(seurat_objs[[i]]@meta.data$Sample),
      "#",
      colnames(seurat_objs[[i]]),
      "-1"
    )
  )
}

# Convert Seurat to h5ad -------------------------------------------------------
for (obj in all_m) {
  seurat_to_h5ad(obj, FALSE, paste0(unique(obj$Sample), "_m"))
}

message("Motif objects regenerated.")
