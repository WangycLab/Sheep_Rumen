set -euo pipefail

echo "[INFO] Host: $(hostname)"
echo "[INFO] CPUs: ${SLURM_CPUS_PER_TASK}"

############################################################
# 0. Environment configuration
############################################################

# Optional: required for htslib-linked R packages
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH}:/path/to/htslib"

# Rscript executable
RSCRIPT="/path/to/Rscript"

############################################################
# 1. Run R pipeline
############################################################

"$RSCRIPT" - << 'EOF'
##############################################################################
## Sheep rumen microbial single-cell RNA-seq
## Kraken-based annotation + Seurat integration pipeline
##############################################################################

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(Seurat)
  library(tidyverse)
})

############################################################
## 2. Global paths and parameters
############################################################

# Base directory containing one folder per sample (10X format)
BASE_DIR <- "/path/to/Matrix5000"
setwd(BASE_DIR)

# Seurat filtering parameters
min_cells     <- 3
min_features  <- 3

# Kraken-based filtering thresholds
filter_frac_G <- 0    # fraction_total_reads_G threshold
sp_rate_thres <- 0    # minimum species abundance fraction

############################################################
## 3. Detect samples automatically
############################################################

sample_ids <- list.dirs(BASE_DIR, full.names = FALSE, recursive = FALSE)
sample_ids <- sample_ids[sample_ids != ""]

message("[INFO] Detected samples:")
print(sample_ids)

############################################################
## 4. HS / HR group assignment
############################################################

get_group <- function(sample_id) {
  if (grepl("HS", sample_id)) return("HeatSensitive")
  if (grepl("HR", sample_id)) return("HeatResistance")
  return("Unknown")
}

############################################################
## 5. Per-sample Seurat construction
############################################################

seurat_pipeline <- function(sample_id) {

  message(">>> Processing sample: ", sample_id)

  # --------------------------------------------------------
  # Load Kraken taxonomy reports
  # --------------------------------------------------------
  read_rep <- function(f) {
    df <- read.table(f, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
    df <- df[, 1:8]
    colnames(df) <- c(
      "BC", "taxonomy_id", "index", "taxonomy_lvl",
      "kraken_assigned_reads", "added_reads",
      "new_est_reads", "fraction_total_reads"
    )
    df
  }

  sp_rep <- read_rep(file.path(sample_id, paste0(sample_id, "_sc_taxonomy.report")))
  ge_rep <- read_rep(file.path(sample_id, paste0(sample_id, "_sc_taxonomy_G.report")))

  # --------------------------------------------------------
  # Load 10X count matrix
  # --------------------------------------------------------
  mat <- Read10X(file.path(BASE_DIR, sample_id), gene.column = 1)

  seu <- CreateSeuratObject(
    counts       = mat,
    project      = sample_id,
    min.cells    = min_cells,
    min.features = min_features
  )

  # --------------------------------------------------------
  # Merge barcode-level taxonomy annotations
  # --------------------------------------------------------
  BC <- data.frame(BC = colnames(seu))

  sp_info <- merge(BC, sp_rep, by = "BC", all.x = TRUE)
  ge_info <- merge(BC, ge_rep, by = "BC", all.x = TRUE)

  seu$BC <- colnames(seu)

  meta <- seu@meta.data
  meta$BC <- rownames(meta)

  meta <- meta %>%
    left_join(
      sp_info[, c("BC", "taxonomy_id", "fraction_total_reads")],
      by = "BC"
    ) %>%
    left_join(
      ge_info[, c("BC", "taxonomy_id", "fraction_total_reads")],
      by = "BC",
      suffix = c("", "_G")
    )

  colnames(meta)[colnames(meta) == "taxonomy_id"]    <- "species_info"
  colnames(meta)[colnames(meta) == "taxonomy_id_G"]  <- "genus_info"
  colnames(meta)[colnames(meta) == "fraction_total_reads_G"] <- "fraction_total_reads_G"

  rownames(meta) <- meta$BC
  seu@meta.data <- meta

  # --------------------------------------------------------
  # Filtering
  # --------------------------------------------------------
  seu <- subset(seu, subset = fraction_total_reads_G > filter_frac_G)
  seu <- subset(seu, subset = species_info != "Homo sapiens")

  # Remove extremely low-abundance species
  sp_counts <- table(seu$species_info)
  min_cells_sp <- ncol(seu) * sp_rate_thres

  for (sp in names(sp_counts)) {
    if (sp_counts[[sp]] < min_cells_sp) {
      seu <- subset(seu, subset = species_info != sp)
    }
  }

  # --------------------------------------------------------
  # Add sample-level metadata
  # --------------------------------------------------------
  seu$SampleID <- sample_id
  seu$Group    <- get_group(sample_id)

  seu
}

############################################################
## 6. Merge all samples
############################################################

seu_list <- lapply(sample_ids, seurat_pipeline)
names(seu_list) <- sample_ids

message("[INFO] Merging all samples")

combined <- merge(
  seu_list[[1]],
  y = seu_list[-1],
  add.cell.ids = sample_ids,
  project = "Rumen_all"
)

############################################################
## 7. Save outputs
############################################################

saveRDS(combined, "Rumen_Seurat_AllSamples.rds")
write.csv(combined@meta.data, "Rumen_Seurat_AllMetadata.csv")

message("===== Sheep rumen Seurat pipeline completed =====")

EOF
