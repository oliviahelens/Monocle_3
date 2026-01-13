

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
expression_matrix <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/packer_embryo_expression.rds"))
cell_metadata <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/packer_embryo_colData.rds"))
gene_annotation <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/packer_embryo_rowData.rds"))
# Make the CDS object
cds <- new_cell_data_set(expression_matrix,
                                 cell_metadata = cell_metadata,
                                 gene_metadata = gene_annotation)

# _________________Preprocessing and batch correction_________________
# Preprocess with PCA normalization
cds <- preprocess_cds(cds, num_dim = 100)

# Batch correction (Packer & Zhu et al, different from BEC used in monocle_3_clustering)
cds <- align_cds(cds, alignment_group = "batch", residual_model_formula_str = "~ bg.300.loading + bg.400.loading + bg.500.1.loading + bg.500.2.loading + bg.r17.loading + bg.b01.loading + bg.b02.loading")

# _________________Graph storage_________________
# Create directories if they don't already exist
if (!dir.exists("graphs")) dir.create("graphs")
if (!dir.exists("graphs/trajectories")) dir.create("graphs/trajectories")

# _________________Visualization_________________
# Reduce data dimensionality
cds <- reduce_dimension(cds)

#Check PC variance
plot_pc_variance_explained(cds)

# Visualize cells by cell type
p <- plot_cells(cds, label_groups_by_cluster=FALSE,  color_cells_by = "cell.type")
ggsave("graphs/trajectories/UMAP_by_cell_type.png", p, width=6, height=4, dpi=300)

# Visualize cells by gene
ciliated_genes <- c("che-1",
                    "hlh-17",
                    "nhr-6",
                    "dmd-6",
                    "ceh-36",
                    "ham-1")

p <- plot_cells(cds,
           genes=ciliated_genes,
           label_cell_groups=FALSE,
           show_trajectory_graph=FALSE)
ggsave("graphs/trajectories/UMAP_by_genes.png", p, width=6, height=4, dpi=300)

# _________________Clustering_________________
cds <- cluster_cells(cds)
p <- plot_cells(cds, color_cells_by = "partition")
ggsave("graphs/trajectories/UMAP_partitions.png", p, width=6, height=4, dpi=300)


# _________________Learn the trajectory graph_________________
cds <- learn_graph(cds)
p <- plot_cells(cds,
           color_cells_by = "cell.type",
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE)
ggsave("graphs/trajectories/trajectories_by_cell_type.png", p, width=6, height=4, dpi=300)


# _________________Ordering the cells in Monocle 3_________________

# Plot the cells with pseudotime
p <- plot_cells(cds,
           color_cells_by = "embryo.time.bin",
           label_cell_groups=FALSE,
           label_leaves=TRUE,
           label_branch_points=TRUE,
           graph_label_size=1.5)
ggsave("graphs/trajectories/pseudotime_ordering_initial.png", p, width=6, height=4, dpi=300)

# Choose root nodes and ordered cells
cds <- order_cells(cds)

# Graph given the root
p <- plot_cells(cds,
           color_cells_by = "pseudotime",
           label_cell_groups=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           graph_label_size=1.5)
ggsave("graphs/trajectories/pseudotime_ordering_with_manual_root.png", p, width=6, height=4, dpi=300)

# Helper function to identify the root principal points:
get_earliest_principal_node <- function(cds, time_bin="130-170"){
  cell_ids <- which(colData(cds)[, "embryo.time.bin"] == time_bin)
  
  closest_vertex <-
    cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  root_pr_nodes <-
    igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names
                                                              (which.max(table(closest_vertex[cell_ids,]))))]
  
  root_pr_nodes
}

# Pass the programmatically selected root node to order_cells()
cds <- order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds))

# Plot the trajectories with the programmatically selected root
p <- plot_cells(cds,
           color_cells_by = "pseudotime",
           label_cell_groups=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           graph_label_size=1.5)
ggsave("graphs/trajectories/pseudotime_ordering_with_programmatic_root.png", p, width=6, height=4, dpi=300)

# _________________Subset cell by branch_________________

# Choose branch subset
cds_sub <- choose_graph_segments(cds)


# _________________Working with 3d trajectories_________________
cds_3d <- reduce_dimension(cds, max_components = 3)
cds_3d <- cluster_cells(cds_3d)
cds_3d <- learn_graph(cds_3d)
cds_3d <- order_cells(cds_3d, root_pr_nodes=get_earliest_principal_node(cds))

cds_3d_plot_obj <- plot_cells_3d(cds_3d, color_cells_by="partition")

# _________________Differential expression analysis_________________
# Find genes that are differentially expressed between groups of cells and assesses 
# the statistical significance of those changes.
# Regression analysis: using fit_models(), you can evaluate whether each gene depends 
# on variables such as time, treatments, etc.
# Graph-autocorrelation analysis: using graph_test(), you can find genes that vary 
# over a trajectory or between clusters.
# Equation used: log(y_i)=β_0+β_t(x_t) where we want to know if β_t is nonzero

# _________________Regression analysis_________________
# Looking at genes important in ciliated neurons
ciliated_genes <- c("che-1",
                    "hlh-17",
                    "nhr-6",
                    "dmd-6",
                    "ceh-36",
                    "ham-1")
cds_subset <- cds[rowData(cds)$gene_short_name %in% ciliated_genes,]

gene_fits <- fit_models(cds_subset, model_formula_str = "~embryo.time")

fit_coefs <- coefficient_table(gene_fits)

# Subtract to just the time terms, since we do not care about β_0 right now
emb_time_terms <- fit_coefs %>% filter(term == "embryo.time")

# Pull out the genes that have a significant time component
emb_time_terms %>% filter (q_value < 0.05) %>%
  select(gene_short_name, term, q_value, estimate)

# Violin plot of the expression of a small set of genes 
# grouped by the factors used during differential analysis
p <- plot_genes_violin(cds_subset, group_cells_by="embryo.time.bin", ncol=2) +
  theme(axis.text.x=element_text(angle=45, hjust=1))

ggsave("graphs/trajectories/violin_subset_plot.png", p, width=6, height=4, dpi=300)

# Hybrid plot where cells appear as red dots in a Sina plot and the cell 
# distribution appears as a histogram with green bars and a blue median_qi interval
p <- plot_genes_hybrid(cds_subset, group_cells_by="embryo.time.bin", ncol=2) +
  theme(axis.text.x=element_text(angle=45, hjust=1))

ggsave("graphs/trajectories/hybrid_subset_plot.png", p, width=6, height=4, dpi=300)


# _________________Controlling for batch effects and other factors_________________

gene_fits <- fit_models(cds_subset, model_formula_str = "~embryo.time + batch")
fit_coefs <- coefficient_table(gene_fits)
fit_coefs %>% filter(term != "(Intercept)") %>%
  dplyr::select(gene_short_name, term, q_value, estimate)



# _________________Evaluating models of gene expression_________________

# Evaluating model fit
evaluate_fits(gene_fits)

# Comparing models, example with batch term included v. not (make dplyr call explicit)
time_batch_models <- fit_models(cds_subset,
                                model_formula_str = "~embryo.time + batch",
                                expression_family="negbinomial")
time_models <- fit_models(cds_subset,
                          model_formula_str = "~embryo.time",
                          expression_family="negbinomial")
compare_models(time_batch_models, time_models) %>% dplyr::select(gene_short_name, q_value)

# These gene likelihood ratio tests are all significant, so we should include the batch term

# _________________Choosing a distribution for modeling gene expression_________________

# Check distribution used
unique(sub("\\(.*\\)", "", purrr::map_chr(time_models$model, ~ .x$family$family)))

# To change distribution, make expression_family=desired_distribution when calling fit_models

# _________________Graph-autocorrelation analysis for comparing clusters_________________

# Load and process the Cao_12 L2 worm data
expression_matrix <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/cao_l2_expression.rds"))
cell_metadata <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/cao_l2_colData.rds"))
gene_annotation <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/cao_l2_rowData.rds"))

# Make the CDS object
cds <- new_cell_data_set(expression_matrix,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)
cds <- preprocess_cds(cds, num_dim = 100)
cds <- reduce_dimension(cds)
cds <- cluster_cells(cds, resolution=1e-5)

colData(cds)$assigned_cell_type <- as.character(partitions(cds))
colData(cds)$assigned_cell_type <- dplyr::recode(colData(cds)$assigned_cell_type,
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


# Subset just the neurons and plot
neurons_cds <- cds[,grepl("neurons", colData(cds)$assigned_cell_type, ignore.case=TRUE)]
p <- plot_cells(neurons_cds, color_cells_by = "partition")
ggsave("graphs/trajectories/neurons_subset.png", p, width=6, height=4, dpi=300)

# Finding genes that vary between groups of cells in UMAP space using graph_test
# over regression analysis tools
pr_graph_test_res <- graph_test(neurons_cds, neighbor_graph="knn", cores=8)

# Pull out the significant genes
pr_deg_ids <- row.names(subset(pr_graph_test_res, q_value < 0.05))

# See the top spatially variable genes by effect size
pr_graph_test_res %>%
  filter(q_value < 0.05) %>%
  arrange(desc(morans_I)) %>%
  head(20)

# Visualize top hits
p <- plot_cells(neurons_cds, 
           genes = c("flp-1", "flp-17", "gcy-11", "cut-2"),
           show_trajectory_graph = FALSE,
           label_cell_groups = FALSE)
ggsave("graphs/trajectories/neuron_top_hits.png", p, width=6, height=4, dpi=300)

# _________________Finding modules of co-regulated genes_________________

# Call find_gene_modules(), which essentially runs UMAP on the genes 
# (as opposed to the cells) and then groups them into modules using Louvain community analysis
gene_module_df <- find_gene_modules(neurons_cds[pr_deg_ids,], resolution=1e-2)

# Table that shows the aggregate expression of all genes in each module across all the clusters
cell_group_df <- tibble::tibble(cell=row.names(colData(neurons_cds)), 
                                cell_group=partitions(cds)[colnames(neurons_cds)])
agg_mat <- aggregate_gene_expression(neurons_cds, gene_module_df, cell_group_df)
row.names(agg_mat) <- stringr::str_c("Module ", row.names(agg_mat))
colnames(agg_mat) <- stringr::str_c("Partition ", colnames(agg_mat))

pheatmap::pheatmap(agg_mat, cluster_rows=TRUE, cluster_cols=TRUE,
                   scale="column", clustering_method="ward.D2",
                   fontsize=6)

# Plot of gene_module_df subset
p <- plot_cells(neurons_cds, 
           genes=gene_module_df %>% filter(module %in% c(8, 28, 33, 37)),
           group_cells_by="partition",
           color_cells_by="partition",
           show_trajectory_graph=FALSE)
ggsave("graphs/trajectories/gene_module_df.png", p, width=6, height=4, dpi=300)

# _________________Finding genes that change as a function of pseudotime_________________

# Reloading and reprocessing the embryo data
expression_matrix <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/packer_embryo_expression.rds"))
cell_metadata <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/packer_embryo_colData.rds"))
gene_annotation <- readRDS(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/celegans/data/packer_embryo_rowData.rds"))
cds <- new_cell_data_set(expression_matrix,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)
cds <- preprocess_cds(cds, num_dim = 50)
cds <- align_cds(cds, alignment_group = "batch", residual_model_formula_str = "~ bg.300.loading + bg.400.loading + bg.500.1.loading + bg.500.2.loading + bg.r17.loading + bg.b01.loading + bg.b02.loading")
cds <- reduce_dimension(cds)
cds <- cluster_cells(cds)
cds <- learn_graph(cds)
cds <- order_cells(cds)
p <- plot_cells(cds,
           color_cells_by = "cell.type",
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE)

# Check whether cells at similar positions on the trajectory have correlated expression
ciliated_cds_pr_test_res <- graph_test(cds, neighbor_graph="principal_graph", cores=4)
pr_deg_ids <- row.names(subset(ciliated_cds_pr_test_res, q_value < 0.05))

# Plot of  interesting genes that score as highly significant according to graph_test()
p <- plot_cells(cds, genes=c("hlh-4", "gcy-8", "dac-1", "oig-8"),
           show_trajectory_graph=FALSE,
           label_cell_groups=FALSE,
           label_leaves=FALSE)
ggsave("graphs/trajectories/significant_graph_test_genes.png", p, width=6, height=4, dpi=300)

# Collect the trajectory-variable genes into modules
gene_module_df <- find_gene_modules(cds[pr_deg_ids,], resolution=c(10^seq(-6,-1)))

# Table plot with the aggregate module scores within each group of cell types as annotated by Packer & Zhu et al.
cell_group_df <- tibble::tibble(cell=row.names(colData(cds)), 
                                cell_group=colData(cds)$cell.type)
agg_mat <- aggregate_gene_expression(cds, gene_module_df, cell_group_df)
row.names(agg_mat) <- stringr::str_c("Module ", row.names(agg_mat))
pheatmap::pheatmap(agg_mat,
                   scale="column", clustering_method="ward.D2")

# UMAP visualizing
p <-plot_cells(cds,
  genes=gene_module_df %>% filter(module %in% c(27, 10, 7, 30)),
  label_cell_groups=FALSE,
  show_trajectory_graph=FALSE)

ggsave("graphs/trajectories/UMAP_module_scores_comp.png", p, width=6, height=4, dpi=300)

# View of a gene's dynamics along a single path -- picking AFD cells as an example
AFD_genes <- c("gcy-8", "dac-1", "oig-8")
AFD_lineage_cds <- cds[rowData(cds)$gene_short_name %in% AFD_genes,
                       colData(cds)$cell.type %in% c("AFD")]
AFD_lineage_cds <- order_cells(AFD_lineage_cds)

p <- plot_genes_in_pseudotime(AFD_lineage_cds,
                         color_cells_by="embryo.time.bin",
                         min_expr=0.5)

ggsave("graphs/trajectories/genes_in_pseudotime_AFD.png", p, width=6, height=4, dpi=300)


# _________________Analyzing branches in single-cell trajectories_________________

cds_subset <- choose_cells(cds)

# Identify genes with interesting patterns of expression that fall only within the subset
subset_pr_test_res <- graph_test(cds_subset, neighbor_graph="principal_graph", cores=4)
pr_deg_ids <- row.names(subset(subset_pr_test_res, q_value < 0.05))

# Group genes into modules
gene_module_df <- find_gene_modules(cds_subset[pr_deg_ids,], resolution=0.001)

# Organize the modules by their similarity over the trajectory
agg_mat <- aggregate_gene_expression(cds_subset, gene_module_df)
module_dendro <- hclust(dist(agg_mat))
gene_module_df$module <- factor(gene_module_df$module, 
                                levels = row.names(agg_mat)[module_dendro$order])

p <- plot_cells(cds_subset,
           genes=gene_module_df,
           label_cell_groups=FALSE,
           show_trajectory_graph=FALSE)
ggsave("graphs/trajectories/modules_over_the_trajectory.png", p, width=6, height=4, dpi=300)


# _________________Projecting a query data set onto a reference data set_________________

# Increase timeout
options(timeout = 300)  

# Load the reference data set
matrix_ref <- readMM(gzcon(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/mouse/data/cao.mouse_embryo.sample.mtx.gz")))
cell_ann_ref <- read.csv(gzcon(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/mouse/data/cao.mouse_embryo.sample.coldata.txt.gz"), header=TRUE), sep='\t')
gene_ann_ref <- read.csv(gzcon(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/mouse/data/cao.mouse_embryo.sample.rowdata.txt.gz"), header=TRUE), sep='\t')

cds_ref <- new_cell_data_set(matrix_ref,
                             cell_metadata = cell_ann_ref,
                             gene_metadata = gene_ann_ref)

# Load the query data set
matrix_qry <- readMM(gzcon(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/mouse/data/srivatsan.mouse_embryo_scispace.sample.mtx.gz")))
cell_ann_qry <- read.csv(gzcon(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/mouse/data/srivatsan.mouse_embryo_scispace.sample.coldata.txt.gz"), header=TRUE), sep='\t')
gene_ann_qry <- read.csv(gzcon(url("https://depts.washington.edu:/trapnell-lab/software/monocle3/mouse/data/srivatsan.mouse_embryo_scispace.sample.rowdata.txt.gz"), header=TRUE), sep='\t')

cds_qry <- new_cell_data_set(matrix_qry,
                             cell_metadata = cell_ann_qry,
                             gene_metadata = gene_ann_qry)

# Remove genes that are not in both data sets
# Genes in reference
genes_ref <- row.names(cds_ref)

# Genes in query
genes_qry <- row.names(cds_qry)

# Shared genes
genes_shared <- intersect(genes_ref, genes_qry)

# Remove non-shared genes
cds_ref <- cds_ref[genes_shared,]
cds_qry <- cds_qry[genes_shared,]


# Apply a common UMI cutoff
# Reference data set UMI cutoff
numi_ref <- min(colData(cds_ref)[['Total_mRNAs']])
# numi_ref is 1001

numi_qry <- min(colData(cds_qry)[['n.umi']])
# numi_qry is 1000

# Re-calculate the size factors of both data sets.
cds_ref <- estimate_size_factors(cds_ref)
cds_qry <- estimate_size_factors(cds_qry)

# Process the reference data set
cds_ref <- preprocess_cds(cds_ref, num_dim=100)
cds_ref <- reduce_dimension(cds_ref, build_nn_index=TRUE)

# Save the PCA and UMAP transform models for use with projection.
save_transform_models(cds_ref, 'cds_ref_test_models')

# Project the query data set into the reference space
# Load the reference transform models into the query cds
cds_qry <- load_transform_models(cds_qry, 'cds_ref_test_models')

# Apply the reference transform models to the query cds
cds_qry <- preprocess_transform(cds_qry)
cds_qry <- reduce_dimension_transform(cds_qry)

# Plot the combined data sets initial visualization
plot_cells(cds_ref)
plot_cells(cds_qry)

# Label the data sets
colData(cds_ref)[['data_set']] <- 'reference'
colData(cds_qry)[['data_set']] <- 'query'

# Combine the reference and query data sets
cds_combined <- combine_cds(list(cds_ref, cds_qry),  keep_all_genes=TRUE, cell_names_unique=TRUE, keep_reduced_dims=TRUE)
p <- plot_cells(cds_combined, color_cells_by='data_set')
ggsave("graphs/reference_and_query_datasets.png", p, width=6, height=4, dpi=300)

# Transfer the reference cell labels to the query data set
cds_qry_lab_xfr <- transfer_cell_labels(cds_qry, reduction_method='UMAP', ref_coldata=colData(cds_ref), ref_column_name='Main_cell_type', query_column_name='cell_type_xfr', transform_models_dir='cds_ref_test_models')
cds_qry_lab_fix <- fix_missing_cell_labels(cds_qry_lab_xfr, reduction_method='UMAP', from_column_name='cell_type_xfr', to_column_name='cell_type_fix')

# Visualize the transferred labels
p <- plot_cells(cds_qry_lab_fix, 
           color_cells_by = "cell_type_fix",
           label_cell_groups = FALSE)
ggsave("graphs/query_dataset_with_labels.png", p, width=9, height=6, dpi=300)
