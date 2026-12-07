#   Export TRIPOD cell-to-metacell assignments keyed to the shared RNA and
#   ATAC atlases, using the updated cell-type names.

library(tidyverse)
library(here)
library(qs2)
library(Seurat)
library(Signac)
library(sessioninfo)

prep_path = here(
    "processed-data", "13_tripod_trios", "02_tripod_preprocess",
    "preprocessed_objects_%s.qs2"
)
sharing_dir = here("processed-data", "16_shiny_app", "05_objects_for_sharing")
cell_path = file.path(sharing_dir, "seur_cell_snMultiome_habenula_atlas.rds")
metacell_path = file.path(
    sharing_dir, "seur_metacell_snMultiome_habenula_atlas.rds"
)
cell_map_path = here("raw-data", "cell_type_map.csv")
out_path = here(
    "processed-data", "13_tripod_trios", "20_cell_metacell_map",
    "cell_metacell_map.csv"
)

#   Match the fine-type runs used to build the shared metacell atlas.
cell_types = c(
    "Astrocyte", "Ependymal", "Excit.Thal", "Inhib_LHb_4.1",
    "Inhib_LHb_4.2", "Inhib.Thal", "LHb.1.3.4", "LHb.2.7", "LHb.4", "MHb.1",
    "MHb.1.2", "MHb.2", "Microglia", "Oligo", "OPC"
)

################################################################################
#   Functions
################################################################################

read_assignments = function(old_type, new_type) {
    pre_list = qs_read(sprintf(prep_path, old_type))
    metadata = pre_list$seur[[]]
    clusters = as.character(metadata$seurat_clusters)

    if (length(clusters) != nrow(metadata) || anyNA(clusters) ||
        !setequal(paste0("metacell_", clusters),
                  rownames(pre_list$metacell_seur$rna))) {
        stop("Invalid TRIPOD cluster assignments for ", old_type, call. = FALSE)
    }

    tibble(
        cell_id = rownames(metadata),
        metacell_id = paste0(new_type, "_metacell_", clusters),
        cell_type = new_type
    )
}

################################################################################
#   Build and validate the mapping
################################################################################

cluster_map = read_csv(cell_map_path, show_col_types = FALSE)
new_types = cluster_map$new_cell_type[match(cell_types, cluster_map$old_cell_type)]
if (anyDuplicated(cluster_map$old_cell_type) || anyNA(new_types) ||
    any(new_types == "") || anyDuplicated(new_types)) {
    stop("Expected a unique rename for each TRIPOD cell type", call. = FALSE)
}

message(Sys.time(), " | Reading TRIPOD cell assignments")
cell_map = map2(cell_types, new_types, read_assignments) |>
    list_rbind()
if (anyDuplicated(cell_map$cell_id)) {
    stop("TRIPOD output assigns at least one cell more than once", call. = FALSE)
}

message(Sys.time(), " | Checking IDs against the shared atlases")
atlas_cell_ids = colnames(readRDS(cell_path))
atlas_metacell_ids = colnames(readRDS(metacell_path))

missing_cells = setdiff(cell_map$cell_id, atlas_cell_ids)
if (length(missing_cells) > 0) {
    stop(length(missing_cells), " mapped cells are absent from the shared atlas",
         call. = FALSE)
}
if (!setequal(cell_map$metacell_id, atlas_metacell_ids)) {
    stop("Mapped metacell IDs do not match the shared metacell atlas",
         call. = FALSE)
}

message(
    "Mapped ", nrow(cell_map), " of ", length(atlas_cell_ids),
    " atlas cells to ", length(atlas_metacell_ids), " metacells"
)
dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
write_csv(cell_map, out_path)

session_info()
