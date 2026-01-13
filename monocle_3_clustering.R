

# Load libraries
library(Seurat)
library(Matrix)
library(monocle3)
library(SeuratWrappers)
library(ggplot2)
library(dplyr)
library(garnett)
library(patchwork)
library(org.Ce.eg.db)

# _________________Input data and create CDS object_________________
# Load the data
expression_matrix <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/cao_l2_expression.rds"))
cell_metadata <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/cao_l2_colData.rds"))
gene_annotation <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/cao_l2_rowData.rds"))


# Make the CDS object
cds_elegans <- new_cell_data_set(expression_matrix,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)

# _________________Graph storage_________________
# Create directories if they don't already exist
if (!dir.exists("graphs")) dir.create("graphs")
if (!dir.exists("graphs/clustering")) dir.create("graphs/clustering")

# _________________Preprocessing_________________
# Preprocess with PCA normalization
cds_elegans <- preprocess_cds(cds_elegans, num_dim = 100)

# Check PC Variance
plot_pc_variance_explained(cds_elegans)
p <- plot_pc_variance_explained(cds_elegans)
ggsave("graphs/clustering/pc_variance_explained.png", p, width=6, height=4, dpi=300)

# _________________Visualization_________________
# Reduce data dimensionality
cds_elegans <- reduce_dimension(cds_elegans)

# Visualize unlabeled, uncolored, baseline graph
p <- plot_cells(cds_elegans)
ggsave("graphs/clustering/unlabeled_baseline.png", p, width=6, height=4, dpi=300)

# Color cells with premade manually annotated set
p <- plot_cells(cds_elegans, color_cells_by="cao_cell_type")
ggsave("graphs/clustering/cao_cell_type_manually_annotated_cells_pre_BEC.png", p, width=6, height=4, dpi=300)

# Test coloring by gene
p <- plot_cells(cds_elegans, genes=c("cpna-2", "egl-21", "ram-2", "inos-1"))
ggsave("graphs/clustering/test_coloring_by_gene.png", p, width=6, height=4, dpi=300)

# Explore t-SNE
cds_elegans_SNE <- reduce_dimension(cds_elegans, reduction_method="tSNE")
p <- plot_cells(cds_elegans_SNE, reduction_method="tSNE", color_cells_by="cao_cell_type")
ggsave("graphs/clustering/t-SNE_plot.png", p, width=6, height=4, dpi=300)

# _________________Correcting batch effects_________________
# Check for batch effects
p <- plot_cells(cds_elegans, color_cells_by="plate", label_cell_groups=FALSE)
ggsave("graphs/clustering/batch_effects_visual.png", p, width=6, height=4, dpi=300)

# Even though there are no visual batch effects this is an example as we try to remove what is detectable
cds_elegans <- align_cds(cds_elegans, num_dim = 100, alignment_group = "plate")
cds_elegans <- reduce_dimension(cds_elegans)
p <- plot_cells(cds_elegans, color_cells_by="plate", label_cell_groups=FALSE)
ggsave("graphs/clustering/batch_effects_corrected.png", p, width=6, height=4, dpi=300)

# _________________Clustering_________________
# Group cells into clusters
cds_elegans <- cluster_cells(cds_elegans, resolution=1e-5)
p <- plot_cells(cds_elegans)
ggsave("graphs/clustering/cells_clustered.png", p, width=6, height=4, dpi=300)


# Examine partitions (larger, more well-separated groups)
p <- plot_cells(cds_elegans, color_cells_by="partition", group_cells_by="partition")
ggsave("graphs/clustering/partitions_examination.png", p, width=6, height=4, dpi=300)

# Label and plot clustered data
p <- plot_cells(cds_elegans, color_cells_by="cao_cell_type")
ggsave("graphs/clustering/cao_cell_type_manually_annotated_cells_post_BEC.png", p, width=6, height=4, dpi=300)

# _________________Gene markers_________________
# Find marker genes expressed by each cluster
marker_test_res <- top_markers(cds_elegans, group_cells_by="partition", 
                               reference_cells=1000, cores=8)
# Ranking markers
top_specific_markers <- marker_test_res %>%
  filter(fraction_expressing >= 0.10) %>%
  group_by(cell_group) %>%
  top_n(3, pseudo_R2)

top_specific_marker_ids <- unique(top_specific_markers %>% pull(gene_id))
head(top_specific_marker_ids)

# Plot the expression and fraction of cells that express each marker in each group 
p <- plot_genes_by_group(cds_elegans,
                    top_specific_marker_ids,
                    group_cells_by="partition",
                    ordering_type="maximal_on_diag",
                    max.size=1)
ggsave("graphs/clustering/partition_top_marker_ids.png", p, width=7, height=9, dpi=300)

# _________________Annotations_________________
# Assign cell types based on clustering, beginning by creating a new column 
# in colData(cds) and initialize it with the values of partitions(cds)
colData(cds_elegans)$assigned_cell_type <- as.character(partitions(cds_elegans))

# Add in Cao & Packer manual annotations
colData(cds_elegans)$assigned_cell_type <- dplyr::recode(colData(cds_elegans)$assigned_cell_type,
                                                 "1"="Body wall muscle",
                                                 "2"="Germline",
                                                 "3"="Motor neurons",
                                                 "4"="Seam cells",
                                                 "5"="Sex myoblasts",
                                                 "6"="Socket cells",
                                                 "7"="Marginal_cell",
                                                 "8"="Coelomocyte",
                                                 "9"="Am/PH sheath cells",
                                                 "10"="Ciliated neurons",
                                                 "11"="Intestinal/rectal muscle",
                                                 "12"="Excretory gland",
                                                 "13"="Chemosensory neurons",
                                                 "14"="Interneurons",
                                                 "15"="Unclassified neurons",
                                                 "16"="Ciliated neurons",
                                                 "17"="Pharyngeal gland cells",
                                                 "18"="Unclassified neurons",
                                                 "19"="Chemosensory neurons",
                                                 "20"="Ciliated neurons",
                                                 "21"="Ciliated neurons",
                                                 "22"="Inner labial neuron",
                                                 "23"="Ciliated neurons",
                                                 "24"="Ciliated neurons",
                                                 "25"="Ciliated neurons",
                                                 "26"="Hypodermal cells",
                                                 "27"="Mesodermal cells",
                                                 "28"="Motor neurons",
                                                 "29"="Pharyngeal gland cells",
                                                 "30"="Ciliated neurons",
                                                 "31"="Excretory cells",
                                                 "32"="Amphid neuron",
                                                 "33"="Pharyngeal muscle")

# Plot manual annotations onto UMAP
p <- plot_cells(cds_elegans, group_cells_by="partition", color_cells_by="assigned_cell_type")
ggsave("graphs/clustering/partition_assigned_cell_type.png", p, width=6, height=4, dpi=300)

# _________________Subsets_________________
# Choose subset
cds_5_subset <- choose_cells(cds_elegans)

# Identify genes that are differentially expressed in 
# different subsets of cells from this partition
pr_graph_test_res <- graph_test(cds_5_subset, neighbor_graph="knn", cores=8)
pr_deg_ids <- row.names(subset(pr_graph_test_res, morans_I > 0.01 & q_value < 0.05))

# Take all the genes that vary across this set of cells and group those
# that have similar patterns of expression into modules
gene_module_df <- find_gene_modules(cds_5_subset[pr_deg_ids,], resolution=1e-3)

# Plot the modules
p <- plot_cells(cds_5_subset, genes=gene_module_df, 
           show_trajectory_graph=FALSE, 
           label_cell_groups=FALSE)
ggsave("graphs/clustering/modules_cds_5_subset.png", p, width=6, height=4, dpi=300)



# Recluster the cells at finer resolution
cds_5_subset <- cluster_cells(cds_5_subset, resolution=1e-2)
p <- plot_cells(cds_5_subset, color_cells_by="cluster")
ggsave("graphs/clustering/modules_cds_5_subset_finer_res.png", p, width=6, height=4, dpi=300)

# Add manual annotations to subset 
colData(cds_5_subset)$assigned_cell_type <- as.character(clusters(cds_5_subset)[colnames(cds_5_subset)])
colData(cds_5_subset)$assigned_cell_type <- dplyr::recode(colData(cds_5_subset)$assigned_cell_type,
                                                        "1"="Sex myoblasts",
                                                        "2"="Somatic gonad precursors",
                                                        "3"="Vulval precursors",
                                                        "4"="Sex myoblasts",
                                                        "5"="Vulval precursors",
                                                        "6"="Somatic gonad precursors",
                                                        "7"="Sex myoblasts",
                                                        "8"="Sex myoblasts",
                                                        "9"="Ciliated neurons",
                                                        "10"="Vulval precursors",
                                                        "11"="Somatic gonad precursor",
                                                        "12"="Distal tip cells",
                                                        "13"="Somatic gonad precursor",
                                                        "14"="Sex myoblasts",
                                                        "15"="Vulval precursors")

p <- plot_cells(cds_5_subset, group_cells_by="cluster", color_cells_by="assigned_cell_type")
ggsave("graphs/clustering/modules_cds_5_subset_manually_annotated.png", p, width=6, height=4, dpi=300)


# Check clusters in the subset
table(clusters(cds_5_subset))


# Transfer the annotations from the cds_subset object back to the full dataset
# and filter out low-quality cells at this stage
colData(cds_elegans)[colnames(cds_5_subset),]$assigned_cell_type <- colData(cds_5_subset)$assigned_cell_type
cds_elegans <- cds_elegans[,colData(cds_elegans)$assigned_cell_type != "Failed QC" | is.na(colData(cds_elegans)$assigned_cell_type )]
p <- plot_cells(cds_elegans, group_cells_by="partition", 
           color_cells_by="assigned_cell_type", 
           labels_per_group=5)
ggsave("graphs/clustering/merged_cluster_plot_assigned_cell_types.png", p, width=6, height=4, dpi=300)


# _________________Automated annotation with Garnett_________________
# This is scratch code in case of interest, Garnett annotations are not currently operational/compatible
# First find the top markers that each annotated cell type expresses
# assigned_type_marker_test_res <- top_markers(cds_elegans,
#                                              group_cells_by="assigned_cell_type",
#                                              reference_cells=1000,
#                                              cores=8)

# Filter these markers:
# Require that markers have at least JS specificity score > 0.5 and
# be significant in the logistic test for identifying their cell type:
# garnett_markers <- assigned_type_marker_test_res %>%
#  filter(marker_test_q_value < 0.01 & specificity >= 0.5) %>%
#  group_by(cell_group) %>%
#  top_n(5, marker_score)

# Exclude genes that are good markers for more than one cell type:
# garnett_markers <- garnett_markers %>% 
#  group_by(gene_short_name) %>%
#  filter(n() == 1)

# Create marker file
# generate_garnett_marker_file(garnett_markers, file="./marker_file.txt")

# Check how Garnett annotated the cells
# table(colData(cds_elegans)$cluster_ext_type, useNA = "ifany")

# plot_cells(cds_elegans,
#           group_cells_by="partition",
#           color_cells_by="cluster_ext_type")

# Helpful debugging statements
# print(worm_classifier)
# AnnotationDbi::keytypes(org.Ce.eg.db)
# head(rowData(cds_elegans)$gene_short_name)
# head(rownames(cds_elegans))
# cds_elegans <- estimate_size_factors(cds_elegans)  # safe to re-run
# stopifnot(length(unique(clusters(cds_elegans))) > 1)

# chk <- check_markers(
#   cds = cds_elegans,
#   marker_file = "./marker_file.txt",
#   db = org.Ce.eg.db::org.Ce.eg.db,
#   cds_gene_id_type = "WORMBASE",
#   marker_file_gene_id_type = "SYMBOL"
# )
# rm(worm_classifier); gc()

# print(chk)

# cm <- classifier_markers(worm_classifier)
# stopifnot(length(cm) > 0 && sum(lengths(lapply(cm, nrow))) > 0)





