library("ArchR")
source("/root/wf/R/load_genomes.R")
library("chromVARmotifs")
library("circlize")
library("ComplexHeatmap")
library("data.table")
library("dplyr")
library("GenomicRanges")
library("gridExtra")
library("harmony")
library("plyr")
library("qdap")
library("readr")
library("Seurat")
library("seqLogo")
library("ShinyCell")
library("tidyverse")
library("TxDb.Mmusculus.UCSC.mm39.knownGene")
library("org.Mm.eg.db")

source("/root/wf/R/archr.R")
source("/root/wf/R/seurat.R")
source("/root/wf/R/utils.R")
source("/root/wf/R/getDeviation_ArchR.R")

# Globals ---------------------------------------------------------------------
set.seed(42)  # Set seed for reproducibility

args <- commandArgs(trailingOnly = TRUE)
print(args)

project_name <- args[1]
genome <- args[2]
metadata_path <- args[3]
archrproj_path <- args[4]
is_bool_arg <- function(value) {
  if (length(value) == 0 || is.na(value)) {
    return(FALSE)
  }
  tolower(trimws(as.character(value))) %in%
    c("true", "t", "1", "yes", "y", "false", "f", "0", "no", "n")
}

run_args_idx <- 5
include_y_chromosome <- FALSE
if (length(args) >= run_args_idx && is_bool_arg(args[run_args_idx])) {
  include_y_chromosome <- parse_bool_arg(args[run_args_idx])
  run_args_idx <- run_args_idx + 1
}
# ArchR parallelizes coverage generation across groups. Large projects can
# exhaust memory when every available CPU launches a coverage worker at once.
num_threads <- 8

if (length(args) < run_args_idx) {
  stop("No runs were supplied to archr_motifs.R.")
}

runs <- strsplit(args[run_args_idx:length(args)], ",")
runs

inputs <- c()  # Inputs for ArrowFiles (run_id : fragment_file path)
for (run in runs) {
  inputs[run[1]] <- run[2]
}
inputs

# Set genome size for peak calling ----
genome_sizes <- list(
  "hg38" = 3.3e+09,
  "mm10" = 3.0e+09,
  "mm39" = 2.7e+09,
  "rnor6" = 2.9e+09,
  "rn8" = 2.8e+09
)
genome_size <- genome_sizes[[genome]]
if (is.null(genome_size)) {
  stop("No genome size configured for genome: ", genome)
}

output_root <- file.path("/root", project_name)

# Create ArchRProject ---------------------------------------------------------
addArchRThreads(threads = num_threads)

proj <- loadArchRProject(archrproj_path)
proj <- rebase_group_coverage_paths(proj, archrproj_path)

# Ensure cluster labels are character (e.g., keep "-1" as label, not index)
if (!is.character(proj$Clusters)) {
  proj <- ArchR::addCellColData(
    ArchRProj = proj,
    data = as.character(proj$Clusters),
    cells = proj$cellNames,
    name = "Clusters",
    force = TRUE
  )
}

rd_names <- names(proj@reducedDims@listData)
if (length(rd_names) == 0) {
  warning("No reduced dims found for ArchRProjects; adding LSI.")
  proj <- add_lsi(proj, 2, 0.7, 25000)
}
if ("Spectral" %in% names(proj@reducedDims@listData)) {
  rd_name <- "Spectral"
} else {
  rd_name <- "IterativeLSI"
}

# Add Conditions to CellColData ----
for (run in runs) {
  proj$Condition[proj$Sample == run[1]] <- run[3]
  proj$sample_name[proj$Sample == run[1]] <- run[6]  
}

# Parse conditions into 'treatments', add as columns to CellColData ----
conds <- strsplit(proj$Condition, split = "\\s|-")
treatment <- names(ArchR::getCellColData(proj))[
  grep("condition_", names(ArchR::getCellColData(proj)))
]

print(paste("Treatments:", treatment))

# Set global values for project data ----
n_samples <- length(unique(proj$Sample))
n_cond <- length(unique(proj$Condition))
n_cells <- length(proj$cellNames)

# Extract metadata for Seurat object --
metadata <- getCellColData(ArchRProj = proj)

# Set metadata rownames to barcodes
rownames(metadata) <- str_split_fixed(
  str_split_fixed(
    row.names(metadata),
    "#",
    2
  )[, 2],
  "-",
  2
)[, 1]

# Create col for natural log (ln) of fragment counts
metadata["ln_nFrags"] <- log(metadata$nFrags)

write_empty_motif_outputs <- function(runs, metadata, output_root) {
  empty_df <- data.frame()

  write.csv(empty_df, "marker_peaks_per_cluster.csv", row.names = FALSE)
  write.csv(empty_df, "complete_peak_list_cluster.csv", row.names = FALSE)
  write.csv(empty_df, "marker_peaks_per_sample.csv", row.names = FALSE)
  write.csv(empty_df, "complete_peak_list_sample.csv", row.names = FALSE)
  write.csv(empty_df, "enrichedMotifs_cluster.csv", row.names = FALSE)
  write.csv(empty_df, "motif_per_cluster_hm.csv", row.names = FALSE)

  if (n_samples > 1) {
    write.csv(empty_df, "enrichedMotifs_sample.csv", row.names = FALSE)
    write.csv(empty_df, "motif_per_sample_hm.csv", row.names = FALSE)
  }

  if (n_cond > 1) {
    for (i in seq_along(treatment)) {
      write.csv(
        empty_df,
        file = paste0("marker_peaks_per_condition-", i, ".csv"),
        row.names = FALSE
      )
      write.csv(
        empty_df,
        file = paste0("complete_peak_list_condition-", i, ".csv"),
        row.names = FALSE
      )
      write.csv(
        empty_df,
        file = paste0("enrichedMotifs_condition_", i, ".csv"),
        row.names = FALSE
      )
      write.csv(
        empty_df,
        file = paste0("motif_per_condition_", i, "_hm.csv"),
        row.names = FALSE
      )
    }
  }

  pdf("heatmaps_peaks-motifs.pdf")
  plot.new()
  text(0.5, 0.5, "No peak or motif heatmaps available")
  dev.off()

  dummy_matrix <- Matrix::Matrix(
    0,
    nrow = 1,
    ncol = length(rownames(metadata)),
    sparse = TRUE
  )
  rownames(dummy_matrix) <- "no_motifs_available"
  colnames(dummy_matrix) <- paste0(metadata$Sample, "#", rownames(metadata))

  seurat_objs_m <- c()
  for (run in runs) {
    obj <- build_atlas_seurat_object(
      run_id = run[1],
      matrix = dummy_matrix,
      metadata = metadata,
      spatial_path = run[5]
    )
    saveRDS(obj, file = paste0(run[1], "_SeuratObjMotif.rds"))
    seurat_objs_m <- c(seurat_objs_m, obj)
  }

  all_m <- rename_cells(seurat_objs_m)
  for (obj in all_m) {
    seurat_to_h5ad(obj, FALSE, paste0(unique(obj$Sample), "_m"))
  }
}

# Peak and motif analysis -----------------------------------------------------

# Cluster coverages, reproducible peaks, the PeakMatrix, and motif annotations
# are built in separate checkpoint tasks before this script is launched.
if (length(proj@peakSet) == 0) {
  stop("The motif peak checkpoint does not contain an ArchR peak set.")
}
if (!"PeakMatrix" %in% ArchR::getAvailableMatrices(proj)) {
  stop("The motif peak checkpoint does not contain a PeakMatrix.")
}

export_peak_beds_by_group(proj, "cluster", output_root)

# Save run metrics in medians.csv ----
medians <- get_proj_medians(proj)
write.csv(medians, file = "medians.csv", row.names = FALSE)

# Get marker peaks for clusters, samples, treatments; save as csv ----

# Initialize base data frame, set significance cutoff --
peak_data <- data.frame(proj@peakSet@ranges, proj@peakSet@elementMetadata)
cut_off <- "Pval <= 0.05 & Log2FC >= 0.1"

# Marker peaks per clusters --
marker_peaks_c <- get_marker_peaks(proj, "Clusters", peak_data, cut_off)

write.csv(
  marker_peaks_c$marker_peak_list,
  "marker_peaks_per_cluster.csv",
  row.names = FALSE
)

write.csv(
  marker_peaks_c$total_peaks,
  "complete_peak_list_cluster.csv",
  row.names = FALSE
)

# Marker peaks per sample --
marker_peaks_s <- get_marker_peaks(proj, "Sample", peak_data, cut_off)

write.csv(
  marker_peaks_s$marker_peak_list,
  "marker_peaks_per_sample.csv",
  row.names = FALSE
)

write.csv(
  marker_peaks_s$total_peaks,
  "complete_peak_list_sample.csv",
  row.names = FALSE
)

# Marker peaks per treatment --
if (n_cond > 1) {

  for (i in seq_along(treatment)) {

    marker_peaks_t <- get_marker_peaks(proj, treatment[i], peak_data, cut_off)

    write.csv(
      marker_peaks_t$marker_peak_list,
      file = paste0("marker_peaks_per_condition-", i, ".csv"),
      row.names = FALSE
    )

    write.csv(
      marker_peaks_t$total_peaks,
      file = paste0("complete_peak_list_condition-", i, ".csv"),
      row.names = FALSE

    )
  }
}

# Get enriched motif data for clusters, write to disk ----
enriched_motifs_c <- get_enriched_motifs(
  proj, marker_peaks_c$marker_peaks, cut_off
)

write.csv(enriched_motifs_c$enrich_df, "enrichedMotifs_cluster.csv")
write.csv(enriched_motifs_c$heatmap_em, "motif_per_cluster_hm.csv")
if (!isTRUE(enriched_motifs_c$has_enrichment)) {
  message("No enrichments found; wrote empty motif_per_cluster_hm.csv.")
}

# Save motif probability matrices for sequence-logo plotting. This uses the
# genome-specific motif annotation already attached to the ArchR project (for
# mm39, the Mus musculus CIS-BP motif collection).
if (!requireNamespace("TFBSTools", quietly = TRUE)) {
  stop("TFBSTools is required to create seqlogo.rds.")
}

motif_pwms <- ArchR::getPeakAnnotation(proj, "Motif")$motifs
if (is.null(motif_pwms) || length(motif_pwms) == 0) {
  stop("The ArchR Motif annotation does not contain any position weight matrices.")
}

pw_matrix_to_probability <- function(pwm) {
  if (!methods::is(pwm, "PWMatrix")) {
    stop("Expected a TFBSTools::PWMatrix while creating seqlogo.rds.")
  }

  background <- TFBSTools::bg(pwm)
  probability <- exp(methods::as(pwm, "matrix")) *
    background / sum(background)
  column_totals <- colSums(probability)
  if (any(!is.finite(column_totals)) || any(column_totals <= 0)) {
    stop("Encountered an invalid motif probability column in seqlogo.rds.")
  }

  sweep(probability, 2, column_totals, "/")
}

motif_probability_matrices <- lapply(
  motif_pwms,
  pw_matrix_to_probability
)
saveRDS(motif_probability_matrices, "seqlogo.rds")
message(
  "Saved ",
  length(motif_probability_matrices),
  " motif probability matrices to seqlogo.rds."
)

# Create motif SeuratObjects ----
# Create motif count matrix --
proj <- addBgdPeaks(proj, force = TRUE)

proj <- addDeviationsMatrix(
  ArchRProj = proj,
  peakAnnotation = "Motif",
  force = TRUE
)

markers_motifs <- getMarkerFeatures(
  ArchRProj = proj,
  useMatrix = "MotifMatrix",
  groupBy = "Clusters",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon",
  useSeqnames = "z"
)

# Get deviation matrix for significant motifs --
marker_motifs_list <- getMarkers(
  markers_motifs, cutOff = "FDR < 0.9 & MeanDiff >= 0"
)

motifs <- list()
for (i in seq_len(length(marker_motifs_list))) {
  if (length(marker_motifs_list[[i]]$name) > 1) {
    motifs <- c(motifs, marker_motifs_list[[i]]$name)
  }
}

if (length(motifs) > 1) {
  motifs <- unlist(motifs)
  motifs <- paste0("z:", motifs)
  motifs <- unique(motifs)

  proj <- addImputeWeights(proj, reducedDims = "Spectral")

  dev_score <- getDeviation_ArchR(
    ArchRProj = proj,
    name = motifs,
    imputeWeights = getImputeWeights(proj)
  )

  # Keep undefined deviations as NA (written as NaN); never coerce them to
  # 0, which the sparse conversion below would drop as structural zeros.
}

dev_score2 <- dev_score[!is.infinite(rowSums(dev_score, na.rm = TRUE)), ]
colnames(dev_score2) <- rownames(getCellColData(proj))

# Remove motifs with no non-zero deviation in any cell --
all_zero <- names(which(rowSums(dev_score2 != 0, na.rm = TRUE) == 0))
dev_score2 <- dev_score2[which(!rownames(dev_score2) %in% c(all_zero)), ]

# Convert to dgCmatrix; NA/NaN entries are stored explicitly, not dropped --
dev_score3 <- Matrix(as.matrix(dev_score2), sparse = TRUE)

empty_feat_idx_m <- which(rowSums(dev_score3 != 0, na.rm = TRUE) == 0)
empty_feat_m <- rownames(dev_score3)[empty_feat_idx_m]

# Create motif seurat objects --
seurat_objs_m <- c()
for (run in runs) {

  obj <- build_atlas_seurat_object(
    run_id = run[1],
    matrix = dev_score3,
    metadata = metadata,
    spatial_path = run[5]
  )

  saveRDS(obj, file = paste0(run[1], "_SeuratObjMotif.rds"))
  seurat_objs_m <- c(seurat_objs_m, obj)
}

print("Available seurat_objMotifs:")
seurat_objs_m

# Plot peak, motif heatmaps by cluster, generate heatmaps PDF ----
# Initiate heatmaps list --
heatmaps <- list()
cut_off <- "Pval <= 0.05 & Log2FC >= 0.1"

# Create peak heatmap by cluster --
if (
  is.null(marker_peaks_c$marker_peaks) ||
    !isTRUE(marker_peaks_c$has_markers)
) {
  message(
    "Skipping peak heatmap plot because no cluster marker peaks passed ",
    cut_off,
    "."
  )
} else {
  heatmap_peaks <- plotMarkerHeatmap(
    seMarker = marker_peaks_c$marker_peaks,
    cutOff = cut_off,
    transpose = TRUE
  )

  peak_hm <- ComplexHeatmap::draw(
    heatmap_peaks,
    heatmap_legend_side = "bot",
    annotation_legend_side = "bot",
    column_title = paste0("Marker peaks (", cut_off, ")"),
    column_title_gp = gpar(fontsize = 12)
  )

  heatmaps[[length(heatmaps) + 1]] <- peak_hm
}

# Create motif heatmap by cluster --
if (isTRUE(enriched_motifs_c$has_enrichment)) {
  heatmap_plot <- plotEnrichHeatmap(
    enriched_motifs_c$enrich_motifs,
    transpose = TRUE,
    n = 50,
    cutOff = 2
  )

  heatmap_motifs <- ComplexHeatmap::draw(
    heatmap_plot,
    heatmap_legend_side = "bot",
    column_title = paste0("Marker motifs (", cut_off, ")"),
    column_title_gp = gpar(fontsize = 12)
  )

  heatmaps[[length(heatmaps) + 1]] <- heatmap_motifs
} else {
  message("Skipping motif heatmap plot: no enrichments found.")
}

# Save heatmaps to disk as pdf (per cluster: peaks, motifs) --
print("Saving peak, motif heatmaps...")

pdf("heatmaps_peaks-motifs.pdf")
if (length(heatmaps) == 0) {
  plot.new()
  text(0.5, 0.5, "No peak or motif heatmaps available")
} else {
  for (i in seq_along(heatmaps)) {
    print(heatmaps[[i]])
  }
}
dev.off()

# Peak calling and motifs for Sample ----
if (n_samples > 1) {

  proj_sample <- tryCatch(
    get_annotated_peaks(
      proj,
      "Sample",
      genome_size,
      genome,
      include_y_chromosome = include_y_chromosome
    ),
    error = function(e) {
      message("Sample-level peak calling failed: ", e$message)
      NULL
    }
  )

  if (is.null(proj_sample)) {
    sample_marker_peaks <- NULL
    enriched_motifs_s <- get_enriched_motifs(proj, sample_marker_peaks, cut_off)
  } else {
    proj <- proj_sample
    export_peak_beds_by_group(proj, "sample", output_root)

    # Repeat getMarkerPeaks for new peak-set, enriched motifs per sample --
    sample_marker_peaks <- safe_get_marker_features(
      ArchRProj = proj,
      useMatrix = "PeakMatrix",
      groupBy = "Sample",
      bias = c("TSSEnrichment", "log10(nFrags)"),
      k = 100,
      testMethod = "wilcoxon",
      context = "sample-level motif enrichment peaks"
    )

    enriched_motifs_s <- get_enriched_motifs(
      proj, sample_marker_peaks, cut_off
    )
  }

  write.csv(enriched_motifs_s$enrich_df, "enrichedMotifs_sample.csv")
  write.csv(enriched_motifs_s$heatmap_em, "motif_per_sample_hm.csv")
  if (!isTRUE(enriched_motifs_s$has_enrichment)) {
    message("No enrichments found; wrote empty motif_per_sample_hm.csv.")
  }
}

# Peak calling and motif enrichment per treatment ----
if (n_cond > 1) {

  for (i in seq_along(treatment)) {

    proj_treatment <- tryCatch(
      get_annotated_peaks(
        proj,
        treatment[i],
        genome_size,
        genome,
        include_y_chromosome = include_y_chromosome
      ),
      error = function(e) {
        message(
          "Condition-level peak calling failed for ",
          treatment[i],
          ": ",
          e$message
        )
        NULL
      }
    )

    if (is.null(proj_treatment)) {
      treatment_marker_peaks <- NULL
      enriched_motifs_t <- get_enriched_motifs(
        proj, treatment_marker_peaks, cut_off
      )
    } else {
      proj <- proj_treatment
      condition_group_label <- if (length(treatment) == 1) {
        "condition"
      } else {
        paste0("condition_", i)
      }
      export_peak_beds_by_group(proj, condition_group_label, output_root)

      # Get marker peaks and Enriched motifs per treatment --
      treatment_marker_peaks <- safe_get_marker_features(
        ArchRProj = proj,
        useMatrix = "PeakMatrix",
        groupBy = treatment[i],
        bias = c("TSSEnrichment", "log10(nFrags)"),
        k = 100,
        testMethod = "wilcoxon",
        context = paste0("condition-level motif enrichment peaks for ", treatment[i])
      )
      enriched_motifs_t <- get_enriched_motifs(
        proj, treatment_marker_peaks, cut_off
      )
    }

    write.csv(
      enriched_motifs_t$enrich_df,
      paste0("enrichedMotifs_condition_", i, ".csv")
    )
    write.csv(
      enriched_motifs_t$heatmap_em,
      paste0("motif_per_condition_", i, "_hm.csv")
    )
    if (!isTRUE(enriched_motifs_t$has_enrichment)) {
      message(
        "No enrichments found; wrote empty ",
        paste0("motif_per_condition_", i, "_hm.csv"),
        "."
      )
    }
  }
}

# Volcano plots for motifs ----
if (n_cond > 1) {
  for (j in seq_along(treatment)) {

    # Get motif markers for all clusters together --
    marker_motifs_df <- get_marker_df( # from archr.R
      proj = proj,
      group_by = treatment[j],
      matrix = "MotifMatrix",
      seq_names = "z",
      max_cells = 5000,
      test_method = "wilcoxon",
      diff_metric = "MeanDiff"
    )

    # Create a data from of marker genes for clusters for which no condition is
    # >90% of all cells --
    req_clusters <- get_required_clusters(proj, treatment[j]) # from archr.R
    marker_motifs_by_cluster_df <- get_marker_df_clusters(
      proj = proj,
      clusters = req_clusters,
      group_by =  treatment[j],
      seq_names = "z",
      matrix = "MotifMatrix",
      max_cells = 5000,
      test_method = "wilcoxon",
      diff_metric = "MeanDiff"
    )

    # Merge and cleanup data --
    conditions <- sort(unique(proj@cellColData[treatment[j]][, 1]))
    for (cond in conditions) {

      volcano_table <- get_volcano_table( # from archr.R
        marker_motifs_df,
        marker_motifs_by_cluster_df,
        cond,
        "motif",
        empty_feat_m,
        fc_col = "MeanDiff"
      )
      write.table(
        volcano_table,
        paste0("volcanoMarkers_motifs_", j, "_", cond, ".csv"),
        sep = ",",
        quote = FALSE,
        row.names = FALSE
      )
      print(
        paste0("writing volcanoMarkers_motifs_", j, "_", cond, ".csv is done!")
      )

      features_m <- unique(volcano_table$cluster)
      others <- paste(conditions[conditions != cond], collapse = "|")
      volcano_plots_m <- list()
      for (i in seq_along(features_m)) {
        volcano_plots_m[[i]] <- scvolcano(
          volcano_table,  cond, others, features_m[[i]], fc_col = "MeanDiff"
        )
      }

      pdf(paste0("volcano_plots_motifs_", j, "_", cond, ".pdf"))
      for (plot in volcano_plots_m) {
        print(plot)
      }
      dev.off()
    }
  }
} else {
  print("There are not enough conditions to be compared with!")
}

all_m <- rename_cells(seurat_objs_m)

# Convert Seurat to h5ad and save ----
for (obj in all_m) {
  seurat_to_h5ad(obj, FALSE, paste0(unique(obj$Sample), "_m"))  # from utils.R
}

# Publish the completed project, including its Arrow matrices and peak files.
# The input project lives under checkpoints/, which is deleted after success;
# without this save the final results retain only the gene-stage project.
final_project_dir <- file.path(output_root, paste0(project_name, "_ArchRProject"))
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
ArchR::saveArchRProject(
  ArchRProj = proj,
  outputDirectory = final_project_dir,
  load = FALSE
)
rebase_saved_archr_project(final_project_dir)

# Check the saved artifact, not just the in-memory object, before allowing
# downstream checkpoint cleanup.
saved_proj <- ArchR::loadArchRProject(
  final_project_dir, force = TRUE, showLogo = FALSE
)
if (length(saved_proj@peakSet) == 0) {
  stop("The final ArchRProject does not contain a peak set.")
}
if (!"PeakMatrix" %in% ArchR::getAvailableMatrices(saved_proj)) {
  stop("The final ArchRProject does not contain a PeakMatrix.")
}
