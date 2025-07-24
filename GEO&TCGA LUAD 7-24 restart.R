library(TCGAbiolinks)
library("SummarizedExperiment")
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggpubr)
library(tidyr)
library(VennDiagram)
library(grid)
library(preprocessCore)
library(SummarizedExperiment)
library(Biobase)
library(data.table)


cancer_type <- "TCGA-LUAD"

TCGAbiolinks:::getProjectSummary(cancer_type)

query <- GDCquery(
  project = cancer_type,
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
)
GDCdownload(query, method = "api", files.per.chunk = 100, directory = "GDCdata")

getProjectSummary("TCGA-LUAD")
View(query)
output_result <- getResults(query)
tcga_luad_data <- GDCprepare(query)
LUAD_Matrix <- assay(tcga_luad_data)



#data that is on the columns (metadata)
#variable
col_data <- as.data.frame(colData(tcga_luad_data))

#The types of tissue retrieved (TP = Primary Tumor and NT = Normal)
table(col_data$shortLetterCode)
#outputted
# NT  TP  TR 
#59 539   2 

#samples to keep for the DEGs
keep_samples <- col_data$shortLetterCode %in% c("TP", "NT")

count_data <- LUAD_Matrix[, keep_samples]
col_data <- col_data[keep_samples, ]


# Create 'condition' from existing col_data
condition <- ifelse(col_data$shortLetterCode == "TP", "tumor", "normal")
condition <- factor(condition, levels = c("normal", "tumor"))  
# Set "normal" as reference

dds <- DESeqDataSetFromMatrix(
  countData = count_data,
  colData = data.frame(condition = condition, row.names = colnames(count_data)),
  design = ~ condition
)

#Filters out low expressed genes or very rare (keeps P-Value high)
dds <- dds[rowSums(counts(dds)) > 10, ]

#runs the DESeq command to do normalization and identify the DEGs
dds <- DESeq(dds)

#gets the results from the Data done and stores it
res <- results(dds)

#Summary of res
summary(res)

#Use as.data.frame over as.data since it preserves the data better
data_frame_res <- as.data.frame(res)

#added a gene id column to make it easier to export
data_frame_res$gene_id <- rownames(data_frame_res)

#list of DEGs between CANCER AND NORMAL
DEG_can_vs_norm_df <- subset(
  x = data_frame_res,                   
  subset = (pvalue < 0.05 & abs(log2FoldChange) > 1)
)


# ---------------------------------------------------------------------------------------------------------------------------
# Stage-Based Comparisons                 :D Hope This Works                    "crossing my fingers"
# ---------------------------------------------------------------------------------------------------------------------------

#made copies to preserve the oringal data
col_data_copy <- col_data
count_data_copy <- count_data

table(col_data_copy$ajcc_pathologic_stage)
#returns the sample number and the name
#Stage I   Stage IA   Stage IB   Stage II  Stage IIA  Stage IIB Stage IIIA Stage IIIB   Stage IV 
#6        123        130          1         42         57         63         10         23 

# Clean and classify pathological stage into stage groups
#Grepl() function checks for substring macthes so that it can use like the Stage 1A or Stage 1B
stage_group <- ifelse(col_data_copy$shortLetterCode == "NT", "normal",
               ifelse(col_data_copy$ajcc_pathologic_stage %in% c("Stage I", "Stage IA", "Stage IB"), "stage1",
               ifelse(col_data_copy$ajcc_pathologic_stage == "Stage IV", "stage4", NA)))

#Factored all metadata into the the stage group
col_data_copy$stage_group <- factor(stage_group, levels = c("normal", "stage1", "stage4"))


table(col_data_copy$stage_group, useNA = "ifany")
#returns metadata stage group using variable names given ("normal", stage1", "stage4", NA(not any of them))
#normal stage1 stage4   <NA> 
#  59    233     22    284 

#stages to keep for DESeq2 analysis not NA
keep_stage <- !is.na(col_data_copy$stage_group)

#Filters out the copy with the stages
col_data_stage <- col_data_copy[keep_stage, ]
count_data_stage <- count_data_copy[, keep_stage]

#Order of progression and sets normal as the reference. Used primary for the lfc or log force 2 change
col_data_stage$stage_group <- factor(col_data_stage$stage_group, levels = c("normal", "stage1", "stage4"))

#tells DESeq2 that I am interested in differences across the stage_group condition or differences in stages
dds_stage <- DESeqDataSetFromMatrix(
  countData = count_data_stage,
  colData = data.frame(stage_group = col_data_stage$stage_group, row.names = colnames(count_data_stage)),
  design = ~ stage_group
)

##Filters out low expressed genes or very rare (keeps P-Value high) same as before
dds_stage <- dds_stage[rowSums(counts(dds_stage)) > 10, ]

#runs the DESeq command to do normalization and identify the DEGs in the differring stages
dds_stage <- DESeq(dds_stage)

#DEseq analysis between stage 1 and normal
results_stage1_vs_normal <- results(dds_stage, contrast = c("stage_group", "stage1", "normal"))

#DEseq analysis between stage 4 and normal
results_stage4_vs_normal <- results(dds_stage, contrast = c("stage_group", "stage4", "normal"))

#DEseq analysis between stage 1 and stage 4
results_stage1_vs_stage4 <- results(dds_stage, contrast = c("stage_group", "stage1", "stage4"))

#Convert results to data frames
data_frame_res_s1_vs_norm <- as.data.frame(results_stage1_vs_normal)
data_frame_res_s4_vs_norm <- as.data.frame(results_stage4_vs_normal)
data_frame_res_s1_vs_s4 <- as.data.frame(results_stage1_vs_stage4)

#added a gene id column to make it easier to export for all data frames
data_frame_res_s1_vs_norm$gene_id <- rownames(data_frame_res_s1_vs_norm)
data_frame_res_s4_vs_norm$gene_id <- rownames(data_frame_res_s4_vs_norm)
data_frame_res_s1_vs_s4$gene_id <- rownames(data_frame_res_s1_vs_s4)

View(data_frame_res_s1_vs_norm)
#list of DEGs between STAGE 1 AND NORMAL
DEG_s1_vs_norm_df <- subset(
  x = data_frame_res_s1_vs_norm,                   
  subset = (pvalue < 0.05 & abs(log2FoldChange) > 1)
)

#list of DEGS between STAGE 4 AND NORMAL
DEG_s4_vs_norm_df <- subset(
  x = data_frame_res_s4_vs_norm,                   
  subset = (pvalue < 0.05 & abs(log2FoldChange) > 1)
)

#list of DEGs between STAGE 1 AND STAGE 4
DEG_s1_vs_s4_df <- subset(
  x = data_frame_res_s1_vs_s4,                   
  subset = (pvalue < 0.05 & abs(log2FoldChange) > 1)
)




# ---------------------------------------------------------------------------------------------------------------------------
# VOLCANO PLOTS               :D Hope This Works                    "crossing my fingers"
# ---------------------------------------------------------------------------------------------------------------------------


#checks to see if the genes are significant in the original data set for all different versions
#If they are significant it will make a new column and say wither significant or not significant
#Will use this data in the plot

data_frame_res_s1_vs_norm$significant <- ifelse(
  data_frame_res_s1_vs_norm$padj < 0.05 & abs(data_frame_res_s1_vs_norm$log2FoldChange) > 1,
  "Significant", "Not Significant"
)

data_frame_res_s4_vs_norm$significant <- ifelse(
  data_frame_res_s4_vs_norm$padj < 0.05 & abs(data_frame_res_s4_vs_norm$log2FoldChange) > 1,
  "Significant", "Not Significant"
)

data_frame_res_s1_vs_s4$significant <- ifelse(
  data_frame_res_s1_vs_s4$padj < 0.05 & abs(data_frame_res_s1_vs_s4$log2FoldChange) > 1,
  "Significant", "Not Significant"
)





#Volcano plot for stage 1 vs normal
ggplot(data_frame_res_s1_vs_norm, mapping = aes(x = log2FoldChange, y = -log10(padj), color = significant)) +
  geom_point(alpha = 0.6) +
  scale_color_manual(values = c("grey", "red")) +
  labs(
    title = "Volcano Plot: Stage 1 vs Normal",
    x = "Log2 Fold Change",
    y = "-log10 Adjusted P-value"
  ) +
  theme_bw()


#Volcano plot for stage 4 vs normal
ggplot(data_frame_res_s4_vs_norm, mapping = aes(x = log2FoldChange, y = -log10(padj), color = significant)) +
  geom_point(alpha = 0.6) +
  scale_color_manual(values = c("grey", "red")) +
  labs(
    title = "Volcano Plot: Stage 4 vs Normal",
    x = "Log2 Fold Change",
    y = "-log10 Adjusted P-value"
  ) +
  theme_bw()


#Volcano plot for stage 1 vs stage 4
ggplot(data_frame_res_s1_vs_s4, mapping = aes(x = log2FoldChange, y = -log10(padj), color = significant)) +
  geom_point(alpha = 0.6) +
  scale_color_manual(values = c("grey", "red")) +
  labs(
    title = "Volcano Plot: Stage 1 vs Stage 4",
    x = "Log2 Fold Change",
    y = "-log10 Adjusted P-value"
  ) +
  theme_bw()



# ---------------------------------------------------------------------------------------------------------------------------
# HEATMAPS              :D Hope This Works                    "crossing my fingers"
# ---------------------------------------------------------------------------------------------------------------------------


#orders the DEGs_s1_vs_norm data frame based on the p adjusted value
deg_results_s1_vs_norm <- DEG_s1_vs_norm_df[order(DEG_s1_vs_norm_df$padj), ]

#get the top 10
top_genes_s1_vs_norm <- rownames(deg_results_s1_vs_norm)[1:10]

vsd <- vst(dds_stage, blind = FALSE) 
exprSet <- assay(vsd)
expr_top10_s1_vs_norm <- exprSet[top_genes_s1_vs_norm, ]


#All of the following code is for the annotations for the heatmap 
#-----------------------------------------------------------------------
#extracts the sample names
s1_norm_samples <- colnames(expr_top10_s1_vs_norm)
#looks up the stage groups
group_labels <- col_data_stage[s1_norm_samples, "stage_group"]
#creates a new dataframe with a column named "Stage" to contain the group labels
annotation_col <- data.frame(Stage = group_labels)
rownames(annotation_col) <- s1_norm_samples
#-----------------------------------------------------------------------

#Heatmap time!!!!!
vsd <- vst(dds_stage, blind = FALSE)
exprSet <- assay(vsd)

#Made this a function so it easier to call them
heatmap_plot <- function(top_genes, title) {
  expr <- exprSet[top_genes, ]
  samples <- colnames(expr)
  group_labels <- col_data_stage[samples, "stage_group"]
  annotation_col <- data.frame(Stage = group_labels)
  rownames(annotation_col) <- samples
  pheatmap(expr, scale = "row", annotation_col = annotation_col, 
           show_rownames = TRUE, show_colnames = FALSE,
           clustering_distance_rows = "euclidean", 
           clustering_distance_cols = "euclidean", 
           main = title)
}

#The top genes used in the heatmap, "top_genes" in the heatmap function
top10_s1_vs_norm <- rownames(DEG_s1_vs_norm_df[order(DEG_s1_vs_norm_df$padj), ])[1:10]
top10_s4_vs_norm <- rownames(DEG_s4_vs_norm_df[order(DEG_s4_vs_norm_df$padj), ])[1:10]
top10_s1_vs_s4 <- rownames(DEG_s1_vs_s4_df[order(DEG_s1_vs_s4_df$padj), ])[1:50]

#Calling of the function
heatmap_plot(top10_s1_vs_norm, "Top 10 DEGs: Stage 1 vs Normal")
heatmap_plot(top10_s4_vs_norm, "Top 10 DEGs: Stage 4 vs Normal")
heatmap_plot(top10_s1_vs_s4, "Top 50 DEGs: Stage 1 vs Stage 4")


# ---------------------------------------------------------------------------------------------------------------------------
# Box Plot of Specific Genes          :D Hope This Works                    "crossing my fingers"
# ---------------------------------------------------------------------------------------------------------------------------

#Made a fucntion to simply the chnaging of genes
plot_gene_expression <- function(gene_id, expr_matrix, metadata, group_column = "stage_group") {
  #If its not there it will give me an error but hopefully that doesn't have to happen
  if (!(gene_id %in% rownames(expr_matrix))) {
    stop("Gene ID not found in expression matrix.")
  }
  
  expression_values <- expr_matrix[gene_id, ]
  group <- metadata[colnames(expr_matrix), group_column]
  
  boxplot(expression_values ~ group,
          main = paste("Expression of", gene_id),
          ylab = "Gene Expression",
          xlab = "Group",
          col = c("skyblue", "lightgreen", "salmon"),
          border = "black",
          las = 1,
          cex.axis = 0.9,
          notch = FALSE)  
  

}

#Change the stuff here and then run the function below
top_gene <- rownames(DEG_s1_vs_s4_df[order(DEG_s1_vs_s4_df$baseMean), ])[5]



plot_gene_expression(top_gene, exprSet, col_data_stage)


# ---------------------------------------------------------------------------------------------------------------------------
# PCA PLOTS            :D Hope This Works                    "crossing my fingers"
# ---------------------------------------------------------------------------------------------------------------------------

#Runs the Principal Component Analysis which stores the values in the new list
pca_plot_stages <- plotPCA(vsd, intgroup = "stage_group", returnData = TRUE)

# Extract the percentage of variance instead of raw data
percentVar <- round(100 * attr(pca_plot_stages, "percentVar"))


# THE ULTIMATE PCA PLOTTTTTT
ggplot(pca_plot_stages, aes(x = PC1, y = PC2, color = stage_group)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(title = "PCA of Gene Expression: Normal vs. Stage 1 vs. Stage 4 in LUAD",
       x = paste0("PC1: ", percentVar[1], "% variance"), # Custom x-axis label
       y = paste0("PC2: ", percentVar[2], "% variance"), # Custom y-axis label 
       color = "Sample Group") + # Legend title
  theme_minimal() + # Use a clean, minimalist theme
  geom_text(aes(label = name), vjust = 1.5, size = 3, check_overlap = TRUE) + 
  #Added this last minute to see the density or where the samples mostly are
  stat_ellipse(aes(group = stage_group), type = "norm", linetype = 2) 




vsd <- vst(dds_stage, blind = FALSE) 
exprSet <- assay(vsd)

# Get DEGs from Stage 1 vs Stage 4
deg_genes <- rownames(DEG_s1_vs_s4_df)

# Subset to DEGs only
exprSet_deg <- exprSet[deg_genes, ]

# Subset only Stage 1 and Stage 4 patients
col_data_stage_1_4 <- col_data_stage[col_data_stage$stage_group %in% c("stage1", "stage4"), ]
exprSet_deg_stage_1_4 <- exprSet_deg[, rownames(col_data_stage_1_4)]

# Transpose expression matrix for PCA
exprSet_deg_t <- t(exprSet_deg_stage_1_4)

# Run PCA
pca <- prcomp(exprSet_deg_t, center = TRUE, scale. = TRUE)
percentVar <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)

# Dataframe for ggplot
pca_df <- data.frame(
  PC1 = pca$x[,1],
  PC2 = pca$x[,2],
  stage_group = col_data_stage_1_4$stage_group,
  sample = rownames(pca$x)
)

# Plot
ggplot(pca_df, aes(x = PC1, y = PC2, color = stage_group)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    title = "PCA of DEGs: Stage 1 vs Stage 4",
    x = paste0("PC1: ", percentVar[1], "% variance"),
    y = paste0("PC2: ", percentVar[2], "% variance"),
    color = "Sample Group"
  ) +
  theme_minimal() +
  geom_text(aes(label = sample), vjust = 1.5, size = 3, check_overlap = TRUE) +
  stat_ellipse(aes(group = stage_group), type = "norm", linetype = 2)



# ------------------------------------------------------------------------------------------------------------------------------------------
#  GENE ONTOLOGICAL Enrichment of the Functional for Genes that are expressed Differentially (GO Functional Enrichment of DEGs) LOL
# ------------------------------------------------------------------------------------------------------------------------------------------

#Cleans up the suffix with point, run head() if you want to see it
clean_ids <- gsub("\\..*$", "", DEG_s1_vs_norm_df$gene_id)

#Uses the database to clean the ENSEMBL ids to ENTREZID
gene_map <- AnnotationDbi::select(org.Hs.eg.db, keys = clean_ids, keytype = "ENSEMBL", columns = c("ENTREZID", "SYMBOL"))

#Gets rid of the ones that couldn't be mapped aw shucks
gene_entrez_ids <- na.omit(gene_map$ENTREZID)

#Runs the GO enrichment using thr new key type and only the Biological Processes
enrich_result <- enrichGO(gene = gene_entrez_ids,
                          OrgDb = org.Hs.eg.db,
                          keyType = "ENTREZID",
                          ont = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff = 0.05,
                          readable = TRUE)

dotplot(enrich_result, showCategory = 15, title = "GO Enrichment: Stage 1 vs Normal")



# ------------------------------------------------------------------------------------------------------------------------------------------
#  KEGG (Kyoto Encyclopedia of Genes and Genomes) Functional Enrichment of DEGs        Why are there 2 :(        This is torture 
# ------------------------------------------------------------------------------------------------------------------------------------------


ekegg <- enrichKEGG(
  gene = gene_entrez_ids,
  organism = "hsa",
  pvalueCutoff = 0.05
)

dotplot(ekegg, showCategory = 10)



# ------------------------------------------------------------------------------------------------------------------------------------------
#  Bar PLot of the most significant genes      
# ------------------------------------------------------------------------------------------------------------------------------------------


plot_top_degs_barplot <- function(deg_df, comparison_label = "", top_n = 10, bar_color = "steelblue") {
  # Step 1: Remove rows with NA in padj
  deg_df <- deg_df[!is.na(deg_df$padj), ]
  
  # Step 2: Select top N by padj
  top_genes <- rownames(deg_df[order(deg_df$padj), ])[1:top_n]
  plot_data <- deg_df[top_genes, c("gene_id", "log2FoldChange", "padj")]
  
  # Step 3: Clean Ensembl IDs (remove version suffix)
  plot_data$clean_id_for_merge <- gsub("\\..*$", "", plot_data$gene_id)
  
  # Step 4: Map to gene symbols
  gene_symbols_map <- AnnotationDbi::select(org.Hs.eg.db,
                                            keys = plot_data$clean_id_for_merge,
                                            columns = "SYMBOL",
                                            keytype = "ENSEMBL")
  
  # Step 5: Remove duplicates
  gene_symbols_map <- gene_symbols_map[!duplicated(gene_symbols_map$ENSEMBL), ]
  
  # Step 6: Merge back with plot data
  plot_data_annotated <- merge(plot_data, gene_symbols_map,
                               by.x = "clean_id_for_merge", by.y = "ENSEMBL",
                               all.x = TRUE)
  
  # Step 7: Handle missing gene symbols
  plot_data_annotated$SYMBOL[is.na(plot_data_annotated$SYMBOL)] <-
    plot_data_annotated$clean_id_for_merge[is.na(plot_data_annotated$SYMBOL)]
  
  # Step 8: Order factors for plotting
  plot_data_annotated$SYMBOL <- factor(plot_data_annotated$SYMBOL,
                                       levels = rev(plot_data_annotated$SYMBOL[order(plot_data_annotated$padj)]))
  
  # Step 9: Create plot
  ggplot(plot_data_annotated, aes(x = -log10(padj), y = SYMBOL)) +
    geom_bar(stat = "identity", fill = bar_color) +
    labs(title = paste(comparison_label),
         x = "-log10(Adjusted P-value) [Significance Level]",
         y = "Gene Symbol") +
    theme_minimal() +
    theme(axis.text.y = element_text(face = "bold", size = 10),
          plot.title = element_text(hjust = 0.5, face = "bold"))
}

plot_top_degs_barplot(DEG_s1_vs_s4_df, comparison_label = "(Stage 1 vs Stage 4)")


write.csv(t(exprSet), file = "expression_matrix.csv")  
write.csv(col_data_stage["stage_group"], file = "labels.csv")





# ------------------------------------------------------------------------------------------------------------------------------------------
#  Stage 1 vs All other Stages
# ------------------------------------------------------------------------------------------------------------------------------------------

# Match samples between expression matrix and metadata
shared_samples <- intersect(colnames(LUAD_Matrix), rownames(col_data))
LUAD_Matrix <- LUAD_Matrix[, shared_samples]
col_data <- col_data[shared_samples, ]

# Verify dimensions and alignment
stopifnot(all(colnames(LUAD_Matrix) == rownames(col_data)))

# Create a copy of metadata
col_data_new_copy <- col_data

# Define stage group labels: normal, stage1, and combined stage 2/3/4 tumors
stage_group_234 <- ifelse(
  col_data_new_copy$shortLetterCode == "NT", "normal",
  ifelse(col_data_new_copy$ajcc_pathologic_stage %in% c("Stage I", "Stage IA", "Stage IB"), "stage1",
         ifelse(col_data_new_copy$ajcc_pathologic_stage %in% c("Stage II", "Stage IIA", "Stage IIB", "Stage IIIA", "Stage IIIB", "Stage IV"), "stage_2_3_4", NA))
)

col_data_new_copy$stage_group <- factor(stage_group_234, levels = c("normal", "stage1", "stage_2_3_4"))

# Keep samples with defined stage_group (exclude NA)
keep_stage_234 <- !is.na(col_data_new_copy$stage_group)
col_data_new_copy_stage_234 <- col_data_new_copy[keep_stage_234, ]
count_data_stage_234 <- LUAD_Matrix[, keep_stage_234]

# Verify alignment after filtering
stopifnot(all(colnames(count_data_stage_234) == rownames(col_data_new_copy_stage_234)))

# Create DESeq2 dataset for sthelp me why is thris ge comparison
dds_stage_234 <- DESeqDataSetFromMatrix(
  countData = count_data_stage_234,
  colData = col_data_new_copy_stage_234,
  design = ~ stage_group
)

# Filter low count genes (total counts > 10)
dds_stage_234 <- dds_stage_234[rowSums(counts(dds_stage_234)) > 10, ]

# Run DESeq2
dds_stage_234 <- DESeq(dds_stage_234)

# Optional: get results for stage2/3/4 vs stage1
results_stage2_3_4_vs_stage1 <- results(dds_stage_234, contrast = c("stage_group", "stage_2_3_4", "stage1"))
summary(results_stage2_3_4_vs_stage1)

# VST transformation for normalized expression
vsd_stage_234 <- vst(dds_stage_234, blind = FALSE)
exprSet_stage_234 <- assay(vsd_stage_234)

# Export expression matrix (samples as rows, genes as columns)
write.csv(t(exprSet_stage_234), file = "expression_matrix_stage1_vs_234_with_normal.csv")

# Export labels including normal and tumor stages
write.csv(col_data_new_copy_stage_234["stage_group"], file = "labels_stage1_vs_234_with_normal.csv")





# ------------------------------------------------------------------------------------------------------------------------------------------
# PCA Plot for Stage 1 vs Stage 2/3/4 (Reusing Existing DESeq2 Output, No Re-run)
# ------------------------------------------------------------------------------------------------------------------------------------------

# Filter out normals — keep only stage1 and stage_2_3_4
stage1_vs_other_stages_data <- col_data_new_copy_stage_234$stage_group %in% c("stage1", "stage_2_3_4")
col_data_stage1_vs_other <- col_data_new_copy_stage_234[stage1_vs_other_stages_data, ]
expr_stage1_vs_other <- assay(vsd_stage_234)[, stage1_vs_other_stages_data]

# Transpose expression matrix for PCA (samples as rows)
expr_stage1_vs_other_t <- t(expr_stage1_vs_other)

# Run PCA
pca_stage1_vs_other <- prcomp(expr_stage1_vs_other_t, center = TRUE, scale. = TRUE)

# Calculate variance explained
percentVar_stage1_vs_other <- round(100 * (pca_stage1_vs_other$sdev^2 / sum(pca_stage1_vs_other$sdev^2)), 1)

# Create dataframe for plotting
pca_df_stage1_vs_other <- data.frame(
  PC1 = pca_stage1_vs_other$x[, 1],
  PC2 = pca_stage1_vs_other$x[, 2],
  stage_group = col_data_stage1_vs_other$stage_group,
  sample = rownames(pca_stage1_vs_other$x)
)

ggplot(pca_df_stage1_vs_other, aes(x = PC1, y = PC2, color = stage_group)) +
  geom_point(size = 3, alpha = 0.8) +
  stat_ellipse(aes(group = stage_group), type = "norm", linetype = 2) +
  scale_color_manual(values = c("stage1" = "lightgreen", "stage_2_3_4" = "red")) +
  labs(
    title = "PCA of LUAD Tumors: Stage 1 vs Stage 2/3/4",
    x = paste0("PC1: ", percentVar_stage1_vs_other[1], "% variance"),
    y = paste0("PC2: ", percentVar_stage1_vs_other[2], "% variance"),
    color = "Stage Group"
  ) +
  theme_minimal()




#Re-define stage_group with combined stages 2,3,4 (plus stage 1 and normal)
stage_group_234 <- ifelse(
  col_data$shortLetterCode == "NT", "normal",
  ifelse(col_data$ajcc_pathologic_stage %in% c("Stage I", "Stage IA", "Stage IB"), "stage1",
         ifelse(col_data$ajcc_pathologic_stage %in% c("Stage II", "Stage IIA", "Stage IIB", "Stage IIIA", "Stage IIIB", "Stage IV"), "stage_2_3_4", NA))
)

col_data$stage_group <- factor(stage_group_234, levels = c("normal", "stage1", "stage_2_3_4"))

# Now subset count data and metadata for samples with non-NA group
keep_samples <- !is.na(col_data$stage_group)
count_data_stage <- LUAD_Matrix[, keep_samples]
col_data_stage <- col_data[keep_samples, ]

# Create a new DESeq2 dataset with the updated stage_group
dds_stage <- DESeqDataSetFromMatrix(
  countData = count_data_stage,
  colData = data.frame(stage_group = col_data_stage$stage_group, row.names = rownames(col_data_stage)),
  design = ~ stage_group
)

dds_stage <- dds_stage[rowSums(counts(dds_stage)) > 10, ]

dds_stage <- DESeq(dds_stage)

# Now get results for stage_2_3_4 vs stage1 (no need to run DESeq2 twice)
results_stage2_3_4_vs_stage1 <- results(dds_stage, contrast = c("stage_group", "stage_2_3_4", "stage1"))
summary(results_stage2_3_4_vs_stage1)

# Convert to dataframe and filter DEGs as you normally do
df_results <- as.data.frame(results_stage2_3_4_vs_stage1)
DEG_s2_3_4_vs_s1_df <- subset(df_results, padj < 0.05 & abs(log2FoldChange) > 1)
DEG_s2_3_4_vs_s1_df$gene_id <- rownames(DEG_s2_3_4_vs_s1_df)


plot_top_degs_barplot(DEG_s2_3_4_vs_s1_df, top_n = 500, comparison_label = "Stage-Wise Divergence in LUAD Transcriptome: Top 500 DEGs")





# Order DEGs by adjusted p-value (padj) ascending
deg_results_ordered <- DEG_s2_3_4_vs_s1_df[order(DEG_s2_3_4_vs_s1_df$padj), ]

# Get the top 50 DEGs
top_50_degs <- head(deg_results_ordered, 50)

# Optional: print only gene IDs
print(top_50_degs$gene_id)

# Save the top 50 DEGs to a CSV file
write.csv(top_50_degs, file = "top_50_DEGs_stage2_3_4_vs_stage1.csv", row.names = TRUE)




top10_ensembl <- rownames(DEG_s2_3_4_vs_s1_df[order(DEG_s2_3_4_vs_s1_df$padj), ])[1:10]

# Clean Ensembl IDs (remove version suffix)
top10_clean <- gsub("\\..*$", "", top10_ensembl)

# Map to gene symbols
top10_symbol_map <- AnnotationDbi::select(org.Hs.eg.db,
                                          keys = top10_clean,
                                          columns = "SYMBOL",
                                          keytype = "ENSEMBL")

# Remove duplicates and NAs
top10_symbol_map <- top10_symbol_map[!duplicated(top10_symbol_map$ENSEMBL) & !is.na(top10_symbol_map$SYMBOL), ]

# Assign gene symbols as names to Ensembl IDs
names(top10_ensembl) <- top10_symbol_map$SYMBOL[match(gsub("\\..*$", "", top10_ensembl), top10_symbol_map$ENSEMBL)]

# Call your existing heatmap function
heatmap_plot(top10_ensembl, "Top 10 DEGs (Gene Symbols): Stage 1 vs Stages 2/3/4")



































# ------------------------------
# STEP 1: Define stage grouping
# ------------------------------
stage_group_detailed <- ifelse(
  col_data$shortLetterCode == "NT", "normal",
  ifelse(col_data$ajcc_pathologic_stage %in% c("Stage I", "Stage IA", "Stage IB"), "stage1",
         ifelse(col_data$ajcc_pathologic_stage %in% c("Stage II", "Stage IIA", "Stage IIB"), "stage2",
                ifelse(col_data$ajcc_pathologic_stage %in% c("Stage IIIA", "Stage IIIB"), "stage3",
                       ifelse(col_data$ajcc_pathologic_stage == "Stage IV", "stage4", NA)))))
col_data$stage_group_detailed <- factor(stage_group_detailed, levels = c("normal", "stage1", "stage2", "stage3", "stage4"))

# Filter valid samples
keep_samples <- !is.na(col_data$stage_group_detailed)
count_data_detailed <- LUAD_Matrix[, keep_samples]
col_data_detailed <- col_data[keep_samples, ]
count_data_detailed <- count_data_detailed[, rownames(col_data_detailed)]

# -----------------------------------
# STEP 2: Run DESeq2 across all stages
# -----------------------------------
dds <- DESeqDataSetFromMatrix(countData = count_data_detailed,
                              colData = col_data_detailed,
                              design = ~ stage_group_detailed)
dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds)

# -----------------------------------
# STEP 3: Find upregulated genes per stage vs all other stages
# -----------------------------------
get_upregulated_genes_vs_others <- function(dds, stage_col = "stage_group_detailed", lfc_threshold = 1, padj_threshold = 0.05) {
  stages <- levels(colData(dds)[[stage_col]])
  stages <- stages[stages != "normal"]
  upregulated_per_stage <- list()
  
  for (stage in stages) {
    others <- setdiff(stages, stage)
    colData(dds)[[stage_col]] <- relevel(factor(colData(dds)[[stage_col]]), ref = stage)
    dds_tmp <- dds[, colData(dds)[[stage_col]] %in% c(stage, others)]
    dds_tmp$stage_vs_others <- ifelse(colData(dds_tmp)[[stage_col]] == stage, stage, "others")
    dds_tmp$stage_vs_others <- factor(dds_tmp$stage_vs_others, levels = c("others", stage))
    design(dds_tmp) <- ~ stage_vs_others
    dds_tmp <- DESeq(dds_tmp)
    res <- results(dds_tmp, contrast = c("stage_vs_others", stage, "others"))
    up_genes <- rownames(res)[which(res$padj < padj_threshold & res$log2FoldChange > lfc_threshold)]
    upregulated_per_stage[[stage]] <- up_genes
  }
  
  return(upregulated_per_stage)
}

up_genes_per_stage <- get_upregulated_genes_vs_others(dds)


# --------------------------------------------
# STEP 3.5: Find genes upregulated in stages 2+3+4 vs stage 1
# --------------------------------------------
get_upregulated_cluster_vs_stage1 <- function(dds, lfc_threshold = 1, padj_threshold = 0.05) {
  colData(dds)$cluster_vs_stage1 <- ifelse(colData(dds)$stage_group_detailed == "stage1", "stage1",
                                           ifelse(colData(dds)$stage_group_detailed %in% c("stage2", "stage3", "stage4"), "stages234", NA))
  dds_cluster <- dds[, !is.na(colData(dds)$cluster_vs_stage1)]
  dds_cluster$cluster_vs_stage1 <- factor(dds_cluster$cluster_vs_stage1, levels = c("stage1", "stages234"))
  design(dds_cluster) <- ~ cluster_vs_stage1
  dds_cluster <- DESeq(dds_cluster)
  res_cluster <- results(dds_cluster, contrast = c("cluster_vs_stage1", "stages234", "stage1"))
  up_genes <- rownames(res_cluster)[which(res_cluster$padj < padj_threshold & res_cluster$log2FoldChange > lfc_threshold)]
  return(up_genes)
}

# Run it
up_genes_cluster_vs_stage1 <- get_upregulated_cluster_vs_stage1(dds)



get_genes_up_in_any_234_vs_stage1 <- function(dds, lfc_threshold = 1, padj_threshold = 0.05) {
  stages_to_compare <- c("stage2", "stage3", "stage4")
  all_genes <- list()
  
  for (stage in stages_to_compare) {
    dds_tmp <- dds[, colData(dds)$stage_group_detailed %in% c("stage1", stage)]
    dds_tmp$comparison <- factor(ifelse(colData(dds_tmp)$stage_group_detailed == stage, stage, "stage1"), levels = c("stage1", stage))
    design(dds_tmp) <- ~ comparison
    dds_tmp <- DESeq(dds_tmp)
    res <- results(dds_tmp, contrast = c("comparison", stage, "stage1"))
    up_genes <- rownames(res)[which(res$padj < padj_threshold & res$log2FoldChange > lfc_threshold)]
    all_genes[[stage]] <- up_genes
  }
  
  unique(unlist(all_genes))
}

upregulated_in_any234_vs_stage1 <- get_genes_up_in_any_234_vs_stage1(dds)
any234_symbols <- get_gene_symbols(upregulated_in_any234_vs_stage1)

# ------------------------------
# STEP 4: Annotate gene symbols
# ------------------------------
get_gene_symbols <- function(ensembl_ids) {
  ids_no_ver <- gsub("\\..*$", "", ensembl_ids)
  symbols <- mapIds(org.Hs.eg.db,
                    keys = ids_no_ver,
                    column = "SYMBOL",
                    keytype = "ENSEMBL",
                    multiVals = "first")
  symbols <- symbols[!is.na(symbols)]
  return(symbols)
}

symbol_lists <- lapply(up_genes_per_stage, get_gene_symbols)

# Annotate symbols for stages 2+3+4 vs stage 1
cluster_symbols <- get_gene_symbols(up_genes_cluster_vs_stage1)

#----------------------------------
# STEP 5: Combine into one dataframe
#----------------------------------

# Create main upregulated dataframe from symbol_lists
all_upregulated <- bind_rows(
  lapply(names(symbol_lists), function(stage) {
    if (length(symbol_lists[[stage]]) == 0) {
      data.frame(Stage = stage, Gene = NA_character_)
    } else {
      data.frame(Stage = stage, Gene = unname(symbol_lists[[stage]]))
    }
  }), .id = "id"
) %>% select(-id)

# Add the stages234_vs_stage1 comparison as a new row
cluster_df <- if (length(cluster_symbols) == 0) {
  data.frame(Stage = "stages234_vs_stage1", Gene = NA_character_)
} else {
  data.frame(Stage = "stages234_vs_stage1", Gene = unname(cluster_symbols))
}

all_upregulated <- bind_rows(all_upregulated, cluster_df)

any234_df <- if (length(any234_symbols) == 0) {
  data.frame(Stage = "any_stage234_vs_stage1", Gene = NA_character_)
} else {
  data.frame(Stage = "any_stage234_vs_stage1", Gene = unique(unname(any234_symbols)))
}

all_upregulated <- bind_rows(all_upregulated, any234_df)

all_upregulated$Stage <- factor(all_upregulated$Stage, levels = c(
  "stage1", "stage2", "stage3", "stage4", "stages234_vs_stage1", "any_stage234_vs_stage1"
))



# ------------------------------
# STEP 6: Plot visualization
# ------------------------------
# Count bar plot
gene_counts <- all_upregulated %>%
  group_by(Stage) %>%
  summarise(Count = sum(!is.na(Gene)))

ggplot(gene_counts, aes(x = Stage, y = Count, fill = Stage)) +
  geom_col() +
  geom_text(aes(label = Count), vjust = -0.5) +
  scale_fill_manual(values = c(
    "stage1" = "#1b9e77",
    "stage2" = "#d95f02",
    "stage3" = "#7570b3",
    "stage4" = "#e7298a",
    "stages234_vs_stage1" = "#66a61e",
    "any_stage234_vs_stage1" = "#e6ab02"
  )) +
  theme_minimal() +
  labs(title = "Upregulated Genes in LUAD Stages",
       y = "Number of Upregulated Genes", x = "Stage Comparison")

# Optional: List top genes per stage
top_per_stage <- all_upregulated %>%
  group_by(Stage) %>%
  summarise(Genes = paste(na.omit(Gene)[1:10], collapse = ", "))  # Top 10 genes

print(top_per_stage)




genes_of_interest <- c("CSAG", "WNT16")

filter(all_upregulated, Gene %in% genes_of_interest)











gene_lists <- list(
  Stage1 = unique(unname(get_gene_symbols(up_genes_per_stage[["stage1"]]))),
  Stage2 = unique(unname(get_gene_symbols(up_genes_per_stage[["stage2"]]))),
  Stage3 = unique(unname(get_gene_symbols(up_genes_per_stage[["stage3"]]))),
  Stage4 = unique(unname(get_gene_symbols(up_genes_per_stage[["stage4"]]))),
  Cluster234_vs_1 = unique(unname(cluster_symbols)),
  Any234_vs_1 = unique(unname(any234_symbols))
)

# Clean sets to remove NA or empty values
gene_lists <- lapply(gene_lists, function(x) x[!is.na(x)])





venn1 <- venn.diagram(
  x = gene_lists[c("Stage1", "Stage2", "Stage3", "Stage4", "Cluster234_vs_1")],
  filename = NULL,
  category.names = c("Stage 1", "Stage 2", "Stage 3", "Stage 4", "Cluster 2/3/4 vs 1"),
  output = TRUE,
  imagetype = "png",
  height = 700,
  width = 700,
  resolution = 300,
  compression = "lzw",
  fill = c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e"),
  lwd = 2,
  cex = 1,
  fontface = "bold",
  cat.cex = 1,
  cat.fontface = "bold",
  margin = 0.05
)

grid.newpage()
grid.draw(venn1)




venn2 <- venn.diagram(
  x = gene_lists[c("Stage1", "Stage2", "Stage3", "Stage4", "Any234_vs_1")],
  filename = NULL,
  category.names = c("Stage 1", "Stage 2", "Stage 3", "Stage 4", "Any 2 or 3 or 4 vs 1"),
  output = TRUE,
  imagetype = "png",
  height = 700,
  width = 700,
  resolution = 300,
  compression = "lzw",
  fill = c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#e6ab02"),
  lwd = 2,
  cex = 1,
  fontface = "bold",
  cat.cex = 1,
  cat.fontface = "bold",
  margin = 0.05
)

grid.newpage()
grid.draw(venn2)




venn3 <- venn.diagram(
  x = gene_lists[c("Cluster234_vs_1", "Any234_vs_1")],
  filename = NULL,
  category.names = c("Cluster 2/3/4 vs 1", "Any 2 or 3 or 4 vs 1"),
  output = TRUE,
  imagetype = "png",
  height = 700,
  width = 700,
  resolution = 300,
  compression = "lzw",
  fill = c("#66a61e", "#e6ab02"),
  lwd = 2,
  cex = 1,
  fontface = "bold",
  cat.cex = 1,
  cat.fontface = "bold",
  margin = 0.05
)

grid.newpage()
grid.draw(venn3)










vsd <- vst(dds, blind = FALSE)  # vst of DESeq2 object with detailed stages
exprSet <- assay(vsd)

# Subset samples to only those with detailed stages (no NAs)
valid_samples <- !is.na(colData(dds)$stage_group_detailed)
exprSet_sub <- exprSet[, valid_samples]
col_data_sub <- colData(dds)[valid_samples, ]

# Transpose expression matrix for PCA (samples as rows)
exprSet_t <- t(exprSet_sub)

# Run PCA
pca <- prcomp(exprSet_t, center = TRUE, scale. = TRUE)

# Calculate percent variance explained
percentVar <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)

# Create dataframe for plotting
pca_df <- data.frame(
  PC1 = pca$x[,1],
  PC2 = pca$x[,2],
  stage_group = col_data_sub$stage_group_detailed,
  sample = rownames(pca$x)
)

plot_pca_stage <- function(pca_df, percentVar, include_stage1 = TRUE, include_normal = FALSE, include_stage2 = TRUE, include_stage3 = TRUE, include_stage4= TRUE) {
  
  # Filter based on user input
  filtered_df <- pca_df %>%
    filter(
      (include_stage1 | stage_group != "stage1") &
        (include_stage2 | stage_group != "stage2") &
        (include_stage3 | stage_group != "stage3") &
        (include_stage4 | stage_group != "stage4") &
        (include_normal | stage_group != "normal")
    )
  
  # Define colors dynamically based on which groups remain
  colors_list <- c()
  if ("normal" %in% filtered_df$stage_group) colors_list["normal"] <- "orange"
  if ("stage1" %in% filtered_df$stage_group) colors_list["stage1"] <- "red"
  if ("stage2" %in% filtered_df$stage_group) colors_list["stage2"] <- "green"
  if ("stage3" %in% filtered_df$stage_group) colors_list["stage3"] <- "black"
  if ("stage4" %in% filtered_df$stage_group) colors_list["stage4"] <- "blue"
  
  # Calculate range and add padding on PC1
  pc1_range <- range(filtered_df$PC1)
  padding <- (pc1_range[2] - pc1_range[1]) * 0.2  # 20% padding
  
  ggplot(filtered_df, aes(x = PC1, y = PC2, color = stage_group)) +
    geom_point(size = 3, alpha = 0.5) +
    stat_ellipse(aes(group = stage_group), type = "norm", linetype = 2) +
    labs(
      title = "PCA of LUAD Gene Expression by Stage",
      x = paste0("PC1: ", percentVar[1], "% variance"),
      y = paste0("PC2: ", percentVar[2], "% variance"),
      color = "Stage"
    ) +
    theme_minimal() +
    scale_color_manual(values = colors_list) +
    coord_cartesian(xlim = c(pc1_range[1] - padding, pc1_range[2] + padding))
}

plot_pca_stage(pca_df, percentVar, include_stage1 = TRUE, include_normal = TRUE, include_stage2 = TRUE, include_stage3 = TRUE, include_stage4 = FALSE)


# Define cutoffs
log2FC_cutoff <- 1        # fold change cutoff, e.g., 2-fold
padj_cutoff <- 0.05       # adjusted p-value cutoff

res_df <- results_stage2_3_4_vs_stage1

# Add a column to define significance categories for coloring (called 'threshold' here)
res_df$threshold <- "Not Sig"
res_df$threshold[res_df$log2FoldChange > log2FC_cutoff & res_df$padj < padj_cutoff] <- "Upregulated"
res_df$threshold[res_df$log2FoldChange < -log2FC_cutoff & res_df$padj < padj_cutoff] <- "Downregulated"

theme_update(plot.title = element_text(hjust = 0.5))
ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = threshold)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Downregulated" = "blue", "Upregulated" = "red", "Not Sig" = "grey")) +
  theme(plot.title = element_text(hjust = 1)) +
  theme_minimal() +
  labs(
    title = "Volcano Plot: Stages 234 vs Stage1 DEGs",
    x = "log2 Fold Change",
    y = "-log10 Adjusted P-value"
  )













# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# Restart: All stages now
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------

# Show unique stage values and how many samples have each
table(colData(dds)$ajcc_pathologic_stage, useNA = "ifany")
# Cross-tab of ajcc_pathologic_stage and sample type
table(colData(dds)$ajcc_pathologic_stage, colData(dds)$shortLetterCode, useNA = "ifany")






# Create new stage_group_detailed column
colData(dds)$stage_group_detailed <- NA

# Map based on ajcc_pathologic_stage
colData(dds)$stage_group_detailed[colData(dds)$ajcc_pathologic_stage %in% c("Stage I", "Stage IA", "Stage IB")] <- "stage1"
colData(dds)$stage_group_detailed[colData(dds)$ajcc_pathologic_stage %in% c("Stage II", "Stage IIA", "Stage IIB")] <- "stage2"
colData(dds)$stage_group_detailed[colData(dds)$ajcc_pathologic_stage %in% c("Stage IIIA", "Stage IIIB")] <- "stage3"
colData(dds)$stage_group_detailed[colData(dds)$ajcc_pathologic_stage == "Stage IV"] <- "stage4"

# Set "normal" based on sample type (NT)
colData(dds)$stage_group_detailed[which(colData(dds)$shortLetterCode == "NT")] <- "normal"

# Optional: see result counts
table(colData(dds)$stage_group_detailed, useNA = "ifany")




design(dds)


# Convert stage_group_detailed to a factor
colData(dds)$stage_group_detailed <- as.factor(colData(dds)$stage_group_detailed)

# 1. Perform VST normalization
vsd <- vst(dds, blind = FALSE)
exprSet <- assay(vsd)  # genes x samples

# 2. Subset to only samples with valid stage_group_detailed
valid_samples <- !is.na(colData(dds)$stage_group_detailed)
exprSet_sub <- exprSet[, valid_samples]
col_data_sub <- colData(dds)[valid_samples, ]

# 3. Transpose expression matrix (samples as rows)
exprSet_transposed <- t(exprSet_sub)

# 4. Save expression matrix to CSV
write.csv(exprSet_transposed, "expression_matrix_luad_stages.csv")

# 5. Save stage labels to CSV (with sample IDs as rownames)
labels_df <- data.frame(stage_group_detailed = col_data_sub$stage_group_detailed)
rownames(labels_df) <- rownames(col_data_sub)
write.csv(labels_df, "labels_luad_stages.csv")

# Define the directory path with correct folder name
output_dir <- "/Users/rauts/TCGA LUAD"

# Make sure the directory exists
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Write expression matrix CSV
write.csv(exprSet_transposed, file = file.path(output_dir, "expression_matrix_luad_stages.csv"))

# Write stage labels CSV
write.csv(labels_df, file = file.path(output_dir, "labels_luad_stages.csv"))





# Make sure your dds has the stage_group_detailed factor with levels: normal, stage1, stage2, stage3, stage4
dds$stage_group_detailed <- factor(dds$stage_group_detailed, levels = c("normal", "stage1", "stage2", "stage3", "stage4"))

# Re-run DESeq (if not already done)
dds <- DESeq(dds)

# Initialize list for DEGs per stage
deg_list <- list()

# Loop over cancer stages vs normal
for(stage in levels(dds$stage_group_detailed)[-1]) {
  res <- results(dds, contrast = c("stage_group_detailed", stage, "normal"))
  
  # Filter significant DEGs (padj < 0.05 & |log2FC| > 1)
  sig_res <- res[which(res$padj < 0.05 & abs(res$log2FoldChange) > 1), ]
  
  deg_list[[stage]] <- rownames(sig_res)
}

# Combine all unique DEGs
all_degs <- unique(unlist(deg_list))

# Set output directory (your folder)
output_dir <- "/Users/rauts/TCGA LUAD"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Write DEG gene list to your folder
write.csv(data.frame(gene=all_degs), file = file.path(output_dir, "DEG_gene_list_for_ML.csv"), row.names = FALSE, quote = FALSE)

# Optional: print DEG counts per stage
print(sapply(deg_list, length))






# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# Restart: Normal vs individual stages
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------------------------------------------------






# ------------------------------------------------------------------------------------------------------------------------------------------
#Get the upregulated genes between stage 1 and normal
# ------------------------------------------------------------------------------------------------------------------------------------------

str(DEG_s1_vs_norm_df)

# Add column with version-stripped Ensembl IDs
DEG_s1_vs_norm_df$clean_id <- sub("\\..*", "", DEG_s1_vs_norm_df$gene_id)

upregulated_df_s1_vs_norm <- DEG_s1_vs_norm_df[
  DEG_s1_vs_norm_df$log2FoldChange > 1 & DEG_s1_vs_norm_df$padj < 0.05,]





# ------------------------------------------------------------------------------------------------------------------------------------------
#Get the upregulated genes between stage 4 and normal
# ------------------------------------------------------------------------------------------------------------------------------------------

str(DEG_s4_vs_norm_df)

# Add column with version-stripped Ensembl IDs
DEG_s4_vs_norm_df$clean_id <- sub("\\..*", "", DEG_s4_vs_norm_df$gene_id)

upregulated_df_s4_vs_norm <- DEG_s4_vs_norm_df[
  DEG_s4_vs_norm_df$log2FoldChange > 4 & DEG_s4_vs_norm_df$padj < 0.05,]

# --------------------------------------------------------------------------
# Identify upregulated genes between Stage 2 and Normal using DESeq2
# --------------------------------------------------------------------------

# Assign detailed stage groups, prioritizing NT as 'normal'
stage_group_detailed <- ifelse(col_data_copy$shortLetterCode == "NT", "normal",
                               ifelse(col_data_copy$ajcc_pathologic_stage %in% c("Stage I", "Stage IA", "Stage IB"), "stage1",
                                      ifelse(col_data_copy$ajcc_pathologic_stage %in% c("Stage II", "Stage IIA", "Stage IIB"), "stage2",
                                             ifelse(col_data_copy$ajcc_pathologic_stage %in% c("Stage IIIA", "Stage IIIB"), "stage3",
                                                    ifelse(col_data_copy$ajcc_pathologic_stage == "Stage IV", "stage4", NA)))))

# Add to colData
col_data_copy$stage_group_detailed <- factor(
  stage_group_detailed,
  levels = c("normal", "stage1", "stage2", "stage3", "stage4")
)

# Filter for samples that are either 'normal' or 'stage2'
keep_stage2 <- col_data_copy$stage_group_detailed %in% c("normal", "stage2")
col_data_stage2 <- col_data_copy[keep_stage2, ]
count_data_stage2 <- count_data_copy[, keep_stage2]

# Create DESeq2 object
dds_stage2 <- DESeqDataSetFromMatrix(
  countData = count_data_stage2,
  colData = data.frame(stage_group_detailed = col_data_stage2$stage_group_detailed,
                       row.names = colnames(count_data_stage2)),
  design = ~ stage_group_detailed
)

# Filter low count genes
dds_stage2 <- dds_stage2[rowSums(counts(dds_stage2)) > 30, ]

# Run DESeq2
dds_stage2 <- DESeq(dds_stage2)

# Get results for Stage 2 vs Normal
res_stage2_vs_normal <- results(dds_stage2, contrast = c("stage_group_detailed", "stage2", "normal"))
res_df_stage2_vs_normal <- as.data.frame(res_stage2_vs_normal)
res_df_stage2_vs_normal$gene_id <- rownames(res_df_stage2_vs_normal)

# Add clean Ensembl IDs (strip version suffix)
res_df_stage2_vs_normal$clean_id <- sub("\\..*", "", res_df_stage2_vs_normal$gene_id)

# Filter significantly differentially expressed genes (padj < 0.05, |log2FC| > 1)
DEGs_stage2_vs_normal <- subset(
  res_df_stage2_vs_normal,
  padj < 0.05 & abs(log2FoldChange) > 4
)

# Extract upregulated genes (log2FC > 1)
upregulated_df_s2_vs_norm <- DEGs_stage2_vs_normal[DEGs_stage2_vs_normal$log2FoldChange > 4, ]

# View number of upregulated genes
cat("Upregulated genes (Stage2 vs Normal):", nrow(upregulated_df_s2_vs_norm), "\n")
# ------------------------------------------------------------------------------------------------------------------------------------------
#Get the upregulated genes between stage 3 and normal
# ------------------------------------------------------------------------------------------------------------------------------------------

# Assign stage group labels (if not already done)
stage_group_detailed <- ifelse(col_data_copy$shortLetterCode == "NT", "normal",
                               ifelse(col_data_copy$ajcc_pathologic_stage %in% c("Stage I", "Stage IA", "Stage IB"), "stage1",
                                      ifelse(col_data_copy$ajcc_pathologic_stage %in% c("Stage II", "Stage IIA", "Stage IIB"), "stage2",
                                             ifelse(col_data_copy$ajcc_pathologic_stage %in% c("Stage IIIA", "Stage IIIB"), "stage3",
                                                    ifelse(col_data_copy$ajcc_pathologic_stage == "Stage IV", "stage4", NA)))))

# Update column with stage group info
col_data_copy$stage_group_detailed <- factor(
  stage_group_detailed,
  levels = c("normal", "stage1", "stage2", "stage3", "stage4")
)

# Filter only 'normal' and 'stage3' samples
keep_stage3 <- col_data_copy$stage_group_detailed %in% c("normal", "stage3")
col_data_stage3 <- col_data_copy[keep_stage3, ]
count_data_stage3 <- count_data_copy[, keep_stage3]

# Build DESeq2 dataset
dds_stage3 <- DESeqDataSetFromMatrix(
  countData = count_data_stage3,
  colData = data.frame(stage_group_detailed = col_data_stage3$stage_group_detailed,
                       row.names = colnames(count_data_stage3)),
  design = ~ stage_group_detailed
)

# Filter low-expressed genes
dds_stage3 <- dds_stage3[rowSums(counts(dds_stage3)) > 10, ]

# Run DESeq2
dds_stage3 <- DESeq(dds_stage3)

# Extract results: Stage 3 vs Normal
res_stage3_vs_normal <- results(dds_stage3, contrast = c("stage_group_detailed", "stage3", "normal"))
res_df_stage3_vs_normal <- as.data.frame(res_stage3_vs_normal)
res_df_stage3_vs_normal$gene_id <- rownames(res_df_stage3_vs_normal)

# Clean Ensembl gene IDs (remove version suffix)
res_df_stage3_vs_normal$clean_id <- sub("\\..*", "", res_df_stage3_vs_normal$gene_id)

# Filter DEGs with significance (padj < 0.05 and |log2FC| > 1)
DEGs_stage3_vs_normal <- subset(
  res_df_stage3_vs_normal,
  padj < 0.05 & abs(log2FoldChange) > 4
)

# Get upregulated genes (log2FC > 1)
upregulated_df_s3_vs_norm <- DEGs_stage3_vs_normal[DEGs_stage3_vs_normal$log2FoldChange > 4, ]

# Report result
cat("Upregulated genes (Stage3 vs Normal):", nrow(upregulated_df_s3_vs_norm), "\n")


# ------------------------------------------------------------------------------------------------------------------------------------------
#Map symbols to genes for exporting
# ------------------------------------------------------------------------------------------------------------------------------------------


# Function to map Ensembl IDs (clean) to gene symbols
map_ensembl_to_symbol <- function(ensembl_ids) {
  mapped <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = ensembl_ids,
    columns = c("SYMBOL"),
    keytype = "ENSEMBL"
  )
  return(mapped)
}


# Updated function to export SYMBOL, log2FoldChange, and padj
export_symbols_with_stats <- function(df_with_stats, filename) {
  # df_with_stats must contain clean_id, log2FoldChange, and padj
  mapped <- map_ensembl_to_symbol(df_with_stats$clean_id)
  merged <- merge(df_with_stats, mapped, by.x = "clean_id", by.y = "ENSEMBL")
  merged <- merged[!is.na(merged$SYMBOL), c("SYMBOL", "log2FoldChange", "padj")]
  merged <- unique(merged)
  write.csv(merged, file = filename, row.names = FALSE, quote = FALSE)
}

# Stage 1
export_symbols_with_stats(upregulated_df_s1_vs_norm, "/Users/rauts/TCGA LUAD/upregulated_genes_stage1_vs_normal_stats.csv")
export_symbols_with_stats(DEG_s1_vs_norm_df[DEG_s1_vs_norm_df$padj < 0.05 & abs(DEG_s1_vs_norm_df$log2FoldChange) > 4, ],
                          "/Users/rauts/TCGA LUAD/all_DEGs_stage1_vs_normal_stats.csv")

# Stage 2
export_symbols_with_stats(upregulated_df_s2_vs_norm, "/Users/rauts/TCGA LUAD/upregulated_genes_stage2_vs_normal_stats.csv")
export_symbols_with_stats(DEGs_stage2_vs_normal, "/Users/rauts/TCGA LUAD/all_DEGs_stage2_vs_normal_stats.csv")

# Stage 3
export_symbols_with_stats(upregulated_df_s3_vs_norm, "/Users/rauts/TCGA LUAD/upregulated_genes_stage3_vs_normal_stats.csv")
export_symbols_with_stats(DEGs_stage3_vs_normal, "/Users/rauts/TCGA LUAD/all_DEGs_stage3_vs_normal_stats.csv")

# Stage 4
export_symbols_with_stats(upregulated_df_s4_vs_norm, "/Users/rauts/TCGA LUAD/upregulated_genes_stage4_vs_normal_stats.csv")
export_symbols_with_stats(DEG_s4_vs_norm_df[DEG_s4_vs_norm_df$padj < 0.05 & abs(DEG_s4_vs_norm_df$log2FoldChange) > 4, ],
                          "/Users/rauts/TCGA LUAD/all_DEGs_stage4_vs_normal_stats.csv")







#MAKE THE TCGA DATASET CSVS




library(TCGAbiolinks)
library(SummarizedExperiment)
library(dplyr)
library(stringr) # Make sure stringr is loaded for string manipulation

# Set chunk size (number of samples per chunk)
chunk_size <- 20

# Define your project and filters
project_id <- "TCGA-LUAD"

# Query all Primary Tumor and Solid Tissue Normal samples metadata first
query_all <- GDCquery(
  project = project_id,
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type = c("Primary Tumor", "Solid Tissue Normal")
)

# Get all sample barcodes from query results
all_samples <- getResults(query_all)$cases

# Split samples into chunks
sample_chunks <- split(all_samples, ceiling(seq_along(all_samples) / chunk_size))

# Create directory for chunk data
dir.create("GDCdata_chunks", showWarnings = FALSE)

chunk_expr_list <- list()  # To store expression data from each chunk
chunk_coldata_list <- list() # To store metadata from each chunk
# Also store gene mappings if needed, though TCGAbiolinks usually puts it in rowData

for (i in seq_along(sample_chunks)) {
  message(paste0("Processing chunk ", i, "/", length(sample_chunks)))
  
  # Build chunk query with current samples
  chunk_query <- GDCquery(
    project = project_id,
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts",
    barcode = sample_chunks[[i]]
  )
  
  # Download chunk data (skip if already downloaded)
  GDCdownload(chunk_query, method = "api", directory = "GDCdata_chunks")
  
  # Prepare chunk data
  chunk_data <- GDCprepare(chunk_query, directory = "GDCdata_chunks")
  
  # Extract expression matrix and colData
  expr_chunk <- assay(chunk_data)
  coldata_chunk <- colData(chunk_data)
  
  # Save chunk data as RDS for backup
  saveRDS(chunk_data, file = paste0("GDCdata_chunks/tcga_luad_chunk_", i, ".rds"))
  
  # Store expression and metadata in lists for later merging
  chunk_expr_list[[i]] <- expr_chunk
  chunk_coldata_list[[i]] <- coldata_chunk
  
  # Clean up memory
  rm(chunk_data, expr_chunk, coldata_chunk)
  gc()
}

# --- Merge all chunks properly ---

# 1. Merge expression matrices by sample (columns)
# Find common genes across all expression matrices
common_genes <- Reduce(intersect, lapply(chunk_expr_list, rownames))

# Subset each chunk to only common genes
chunk_expr_list_common <- lapply(chunk_expr_list, function(mat) mat[common_genes, , drop = FALSE])

# Combine all expression matrices column-wise
merged_expr <- do.call(cbind, chunk_expr_list_common)

# 2. Merge sample metadata (colData)

# Convert colData (which may be DFrame) to data.frame if not already
coldata_dfs <- lapply(chunk_coldata_list, function(x) as.data.frame(x))

# Get all unique column names across metadata
all_cols <- unique(unlist(lapply(coldata_dfs, colnames)))

# Standardize columns across all metadata chunks
standardize_cols <- function(df, all_columns) {
  missing_cols <- setdiff(all_columns, colnames(df))
  for (col in missing_cols) {
    df[[col]] <- NA
  }
  # Reorder to match the full column set
  df <- df[, all_columns, drop = FALSE]
  return(df)
}

# Harmonize and align metadata columns
coldata_aligned <- lapply(coldata_dfs, standardize_cols, all_columns = all_cols)

# Now merge row-wise
merged_coldata <- do.call(rbind, coldata_aligned)

# 3. Final checks and save

# Check dimensions
message("Merged expression matrix dimensions (genes x samples):")
print(dim(merged_expr))

message("Merged sample metadata dimensions:")
print(dim(merged_coldata))

# Convert any list-columns to character before saving CSV
# This loop processes merged_coldata directly before saving
for (col in colnames(merged_coldata)) {
  if (is.list(merged_coldata[[col]])) {
    merged_coldata[[col]] <- sapply(merged_coldata[[col]], function(x) {
      if (length(x) == 0) return(NA)
      paste(as.character(x), collapse = "; ")
    })
  }
}

# Save RDS files
saveRDS(merged_expr, file = "TCGA_LUAD_Expression_Merged.rds")
saveRDS(merged_coldata, file = "TCGA_LUAD_Metadata_Merged.rds")

# Write CSV (can be huge!) - now safe due to list-column conversion
write.csv(as.data.frame(merged_expr), "TCGA_LUAD_Expression_Merged.csv", row.names = TRUE)
write.csv(as.data.frame(merged_coldata), "TCGA_LUAD_Metadata_Merged.csv", row.names = TRUE)


# --- Stage Labeling and Filtering ---

# Load metadata and expression data (if not already loaded)
merged_expr_counts <- readRDS("TCGA_LUAD_Expression_Merged.rds") # Renamed for clarity (counts)
merged_coldata_raw <- readRDS("TCGA_LUAD_Metadata_Merged.rds") # Renamed for clarity (raw metadata)

# Extract simplified stage labels from AJCC stage
stage_raw <- merged_coldata_raw$ajcc_pathologic_stage

# Clean stage values
stage_clean <- tolower(gsub("stage ", "stage", stage_raw))
stage_clean <- gsub("[^0-9iv]+", "", stage_clean)
stage_clean <- gsub("iii", "3", stage_clean)
stage_clean <- gsub("ii", "2", stage_clean)
stage_clean <- gsub("iv", "4", stage_clean)
stage_clean <- gsub("i", "1", stage_clean)
stage_clean <- paste0("stage", stage_clean)

# Handle normal tissue samples
stage_clean[merged_coldata_raw$sample_type == "Solid Tissue Normal"] <- "normal"

# Set NA where stage couldn't be identified
stage_clean[!grepl("^stage[1-4]$|^normal$", stage_clean)] <- NA

# Create new metadata with cleaned labels
merged_coldata_raw$stage_label <- stage_clean

# Filter metadata to only keep rows with valid stage_label
valid_samples_idx <- !is.na(merged_coldata_raw$stage_label)
metadata_filtered <- merged_coldata_raw[valid_samples_idx, ]
expression_filtered_counts <- merged_expr_counts[, valid_samples_idx] # Update expression counts here

# Create stage label dataframe (1-column) - not strictly needed for merge, but good for consistency
stage_label_df <- data.frame(stage_label = metadata_filtered$stage_label,
                             row.names = rownames(metadata_filtered))

# Save results
saveRDS(expression_filtered_counts, file = "TCGA_LUAD_Expression_Filtered.rds") # Counts, filtered
saveRDS(metadata_filtered, file = "TCGA_LUAD_Metadata_Filtered.rds") # Metadata, filtered
write.csv(stage_label_df, "TCGA_LUAD_Stage_Labels.csv", row.names = TRUE)
write.csv(as.data.frame(expression_filtered_counts), "TCGA_LUAD_Expression_Filtered.csv", row.names = TRUE)


# --- Normalization (VST) and Gene Symbol Mapping ---

# Create DESeq2 object
dds <- DESeqDataSetFromMatrix(
  countData = expression_filtered_counts, # This uses the filtered counts
  colData = metadata_filtered,
  design = ~1 # No design needed for VST, just transforming counts
)

# VST normalization (non-blind retains dispersion/sizeFactors info)
vsd <- vst(dds, blind = FALSE)

# --- NEW SECTION: Map Ensembl IDs to Gene Symbols for TCGA data ---
message("\nMapping TCGA Ensembl IDs to Gene Symbols and handling duplicates...")

# Load biomaRt library
library(biomaRt)

# Extract VST-normalized expression matrix (rownames are Ensembl IDs, e.g., ENSG... .version)
expr_vst_ensembl <- assay(vsd)

# Create a dataframe for gene IDs to be mapped
gene_ids_to_map_df <- data.frame(
  ensembl_full_id = rownames(expr_vst_ensembl),
  stringsAsFactors = FALSE
) %>%
  # Extract base Ensembl ID (remove version suffix, e.g., "ENSG00000000003.10" -> "ENSG00000000003")
  mutate(ensembl_gene_id = gsub("\\..*$", "", ensembl_full_id))

# Get Ensembl BioMart dataset for mapping
message("Connecting to Ensembl BioMart for gene ID mapping. This may take a moment...")
ensembl <- tryCatch({
  useMart("ensembl", dataset = "hsapiens_gene_ensembl")
}, error = function(e) {
  stop("Could not connect to Ensembl BioMart. Please check your internet connection or try again later. Error: ", e$message)
})

# Get mapping from Ensembl ID (base) to HGNC Symbol
# It's important to query with unique base IDs to reduce redundant queries and ensure efficiency
gene_map <- getBM(attributes = c("ensembl_gene_id", "hgnc_symbol"),
                  filters = "ensembl_gene_id",
                  values = unique(gene_ids_to_map_df$ensembl_gene_id), # Query with unique base IDs
                  mart = ensembl)

# Filter out mappings where HGNC symbol is missing or empty
gene_map <- gene_map %>%
  filter(!is.na(hgnc_symbol) & hgnc_symbol != "") %>%
  # If multiple Ensembl IDs map to the same HGNC symbol, keep only unique Ensembl-Symbol pairs
  # This helps handle cases where a single Ensembl ID might be listed multiple times with the same symbol,
  # or where different Ensembl IDs might map to the same symbol (which will be handled by aggregation later).
  distinct(ensembl_gene_id, .keep_all = TRUE)

if (nrow(gene_map) == 0) {
  stop("No valid gene symbol mappings found for TCGA Ensembl IDs using BioMart. This might indicate an issue with the Ensembl IDs or BioMart connection.")
}
message(paste0("Found ", nrow(gene_map), " unique Ensembl ID to HGNC Symbol mappings from BioMart."))

# Now, prepare the expression matrix for merging with the gene map.
# Convert expression matrix to a data.frame, and add the Ensembl ID columns.
expr_vst_df <- as.data.frame(expr_vst_ensembl)
expr_vst_df$ensembl_full_id <- rownames(expr_vst_df) # Original Ensembl ID with version
expr_vst_df$ensembl_gene_id <- gsub("\\..*$", "", rownames(expr_vst_df)) # Base Ensembl ID (without version)

# Merge the expression data with the gene symbol mappings.
# Use 'ensembl_gene_id' for joining, allowing many-to-many relationship as multiple
# Ensembl IDs (e.g., different versions) might map to the same base Ensembl ID,
# and multiple base Ensembl IDs might sometimes map to the same gene symbol.
expr_vst_df_with_symbols <- left_join(expr_vst_df, gene_map, by = "ensembl_gene_id", relationship = "many-to-many")

# Filter out rows where a gene symbol couldn't be found or is empty after mapping
expr_vst_df_with_symbols <- expr_vst_df_with_symbols %>%
  filter(!is.na(hgnc_symbol) & hgnc_symbol != "")

# Aggregate by HGNC gene symbol (mean for duplicate symbols)
# Remove the Ensembl ID columns before aggregation, as we want HGNC symbols as final identifiers.
expr_vst_aggregated <- expr_vst_df_with_symbols %>%
  dplyr::select(-ensembl_full_id, -ensembl_gene_id) %>% # Remove all Ensembl ID columns
  group_by(hgnc_symbol) %>% # Group by the HGNC gene symbol
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = 'drop') # Calculate mean for all numeric columns

# Convert the aggregated data back to a matrix, setting HGNC symbols as row names
expr_vst_final <- as.matrix(expr_vst_aggregated[,-1]) # Exclude the hgnc_symbol column
rownames(expr_vst_final) <- expr_vst_aggregated$hgnc_symbol

# Transpose the matrix: samples as rows, genes (HGNC symbols) as columns
expr_vst_t <- t(expr_vst_final)

# Save the final VST-normalized, transposed expression matrix with gene symbols to CSV
write.csv(as.data.frame(expr_vst_t), "TCGA_LUAD_Expression_VST_Transposed_GeneSymbols.csv", row.names = TRUE)

message("TCGA VST expression matrix (samples x genes, with gene symbols) saved to: TCGA_LUAD_Expression_VST_Transposed_GeneSymbols.csv")

message("TCGA processing complete.")










#MAKE THE GEO DATASET CSVS






library(GEOquery)
library(Biobase)
library(dplyr)
library(stringr)

# Set a timeout for downloads, don't want it to hang forever
options(timeout = 300)
message("Libraries loaded and options set.")

# --- 2. Helper Function: investigate_geo_stage_data (for diagnostics, not directly used in final run) ---
# (This function remains unchanged)
investigate_geo_stage_data <- function(geo_id_to_investigate,
                                       stage_keywords = c("stage", "tumor", "tnm", "ajcc", "clinical", "histology", "disease", "diagnosis"),
                                       stage_patterns = c(
                                         "stage (i{1,3}|iv|v)([ab])?", # Roman numerals with optional A/B, prefixed by "stage"
                                         "^(i{1,3}|iv|v)([ab])?",      # Roman numerals with optional A/B, at start of string
                                         "stage ([1-4])([ab])?",       # Arabic numerals with optional A/B, prefixed by "stage"
                                         "^([1-4])([ab])?",            # Arabic numerals with optional A/B, at start of string
                                         "t[0-4]([ab]|is)?",           # T-stage (e.g., "T1", "T2a", "Tis")
                                         "n[0-3]x?",                   # N-stage (e.g., "N0", "N1", "Nx")
                                         "m[0-1]a?b?x?",               # M-stage (e.g., "M0", "M1a")
                                         "^([0-4])\\s*$",              # Plain numbers for T/N/M without prefix (e.g., "0", "1", "2", "3")
                                         "normal", "control", "non-tumor", "healthy", "non malignant", "adjacent normal", "benign", "healthy tissue"
                                       )) {
  message(paste0("\n--- Starting Investigation for GEO ID: ", geo_id_to_investigate, " ---"))
  gset <- tryCatch({ getGEO(geo_id_to_investigate, GSEMatrix = TRUE, AnnotGPL = TRUE, getGPL = FALSE) },
                   error = function(e) { warning(paste0("  ERROR fetching GEO data for ", geo_id_to_investigate, ": ", e$message, ". Cannot investigate.")); return(NULL) },
                   warning = function(w) { message(paste0("  Warning during GEO data fetch for ", geo_id_to_investigate, ": ", w$message)); invokeRestart("muffleWarning"); return(getGEO(geo_id_to_investigate, GSEMatrix = TRUE, AnnotGPL = TRUE, getGPL = FALSE)) })
  if (is.null(gset)) { message("  Failed to retrieve ExpressionSet. Cannot proceed with investigation for this ID."); return(NULL) }
  
  eset <- NULL
  if (is.list(gset)) { if (length(gset) == 0) { warning(paste0("  No ExpressionSet objects found for ", geo_id_to_investigate, ". Cannot investigate.")); return(NULL) }
    eset <- gset[[1]]; if (length(gset) > 1) { message(paste0("  Multiple platforms found for ", geo_id_to_investigate, ", investigating the first ExpressionSet (Platform: ", annotation(eset), ").")) }
  } else if (is(gset, "ExpressionSet")) { eset <- gset } else { warning(paste0("  Unexpected object type returned for ", geo_id_to_investigate, ". Expected ExpressionSet. Cannot investigate.")); return(NULL) }
  
  if (is.null(eset) || nrow(exprs(eset)) == 0 || ncol(exprs(eset)) == 0) { warning(paste0("  ExpressionSet for ", geo_id_to_investigate, " is empty or broken. Cannot investigate stage.")); return(NULL) }
  if (nrow(pData(eset)) == 0) { warning(paste0("  Patient metadata for ", geo_id_to_investigate, " is empty. Cannot investigate stage.")); return(NULL) }
  meta <- pData(eset); message("\n--- METADATA (pData) COLUMN NAMES ---"); print(colnames(meta))
  message("\n--- SEARCHING FOR STAGE-RELATED COLUMNS ---"); potential_stage_cols <- c(); all_col_names_lower <- tolower(colnames(meta))
  for (kw in stage_keywords) { matches <- grep(kw, all_col_names_lower, ignore.case = TRUE, value = TRUE); original_matches <- colnames(meta)[tolower(colnames(meta)) %in% matches]; potential_stage_cols <- unique(c(potential_stage_cols, original_matches)) }
  if (length(potential_stage_cols) == 0) { message("  No columns found with keywords like 'stage', 'tumor', 'tnm' etc. in their names."); message("  Consider manually inspecting all columns or expanding 'stage_keywords'.") } else {
    message(paste0("  Found potential stage-related columns based on name: ", paste(potential_stage_cols, collapse = ", "))); message("\n--- EXAMINING CONTENT OF POTENTIAL STAGE COLUMNS ---")
    for (col_name in potential_stage_cols) { message(paste0("\n  Content of column: '", col_name, "' (first 10 unique non-NA values):")); col_content <- meta[[col_name]]
    unique_content <- unique(col_content[!is.na(col_content) & col_content != ""]); if (length(unique_content) > 10) { print(head(unique_content, 10)); message(paste0("    ... and ", length(unique_content) - 10, " more unique values.")) } else if (length(unique_content) > 0) { print(unique_content) } else { message("    (Column is empty or all NA/blank)") }
    message(paste0("  Testing common stage patterns against '", col_name, "':")); sample_values <- head(unique(tolower(col_content[!is.na(col_content) & col_content != ""])), 20)
    if (length(sample_values) == 0) { message("    No non-empty values to test patterns against.") } else {
      for (val in sample_values) { matched_parts <- str_extract_all(val, paste(stage_patterns, collapse = "|"))[[1]]; if (length(matched_parts) > 0) { message(paste0("    Value: '", val, "' -> Matched: ", paste(matched_parts, collapse = ", "))) } }
    }
    }
  }
  message(paste0("\n--- END OF INVESTIGATION for ", geo_id_to_investigate, " ---")); message("  Review the output above. Look for columns containing stage information and the exact phrasing."); message("  Use this information to update 'stage_info_fields' and 'str_extract' patterns in your main script.")
  invisible(eset)
}

# --- 3. Main Function: process_geo_luad_datasets ---
# This function handles fetching, preprocessing, merging, and stage extraction.
process_geo_luad_datasets <- function(geo_ids, output_dir = NULL,
                                      output_prefix = "GEO_LUAD",
                                      zero_replacement_value = 0.0001,
                                      allow_na_gene_ids = FALSE,
                                      max_na_gene_percentage = 0.2) { # Default to 20% NA allowed per gene
  
  # Determine output directory
  if (is.null(output_dir)) {
    desktop_path <- file.path(Sys.getenv("HOME"), "Desktop")
    if (dir.exists(desktop_path)) {
      output_dir <- desktop_path
      message(paste0("Output files will be saved directly to your Desktop: ", output_dir))
    } else {
      warning("Couldn't figure out the Desktop path. Creating 'processed_geo_data' in current working directory.")
      output_dir <- "processed_geo_data"
      if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
      message(paste0("Created fallback output directory: ", output_dir))
    }
  } else {
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
    message(paste0("Output directory: ", output_dir))
  }
  
  all_expr_list <- list()
  all_meta_list <- list()
  
  for (geo_id in geo_ids) {
    message(paste0("\n--- Starting work on GEO ID: ", geo_id, " ---"))
    gset <- tryCatch({ getGEO(geo_id, GSEMatrix = TRUE, AnnotGPL = TRUE, getGPL = FALSE) },
                     error = function(e) { warning(paste0("  ERROR fetching GEO data for ", geo_id, ": ", e$message, ". Skipping.")); return(NULL) },
                     warning = function(w) { message(paste0("  Warning during GEO data fetch for ", geo_id, ": ", w$message)); invokeRestart("muffleWarning"); return(getGEO(geo_id, GSEMatrix = TRUE, AnnotGPL = TRUE, getGPL = FALSE)) })
    if (is.null(gset)) next
    
    eset <- NULL
    if (is.list(gset)) { if (length(gset) == 0) { warning(paste0("  No ExpressionSet objects found for ", geo_id, ". Skipping.")); next }
      eset <- gset[[1]]; if (length(gset) > 1) message(paste0("  Multiple platforms found for ", geo_id, ", using the first ExpressionSet (Platform: ", annotation(eset), ")."))
    } else if (is(gset, "ExpressionSet")) { eset <- gset } else { warning(paste0("  Unexpected object type for ", geo_id, ". Expected ExpressionSet. Skipping.")); next }
    
    if (is.null(eset) || nrow(exprs(eset)) == 0 || ncol(exprs(eset)) == 0) { warning(paste0("  ExpressionSet for ", geo_id, " is empty or broken. Skipping.")); next }
    if (nrow(pData(eset)) == 0) { warning(paste0("  Patient metadata for ", geo_id, " is empty. Skipping.")); next }
    
    expr <- exprs(eset)
    num_non_finite <- sum(!is.finite(expr)); if (num_non_finite > 0) { message(paste0("  Found ", num_non_finite, " non-finite numbers. Changing to NA.")); expr[!is.finite(expr)] <- NA }
    
    if (mean(expr, na.rm = TRUE) > 10 || max(expr, na.rm = TRUE) > 500) {
      if (min(expr, na.rm = TRUE) >= 0) { message("  Applying log2(x + 1) transform."); expr <- log2(expr + 1) } else { message("  Expression data contains negative values, skipping log2(x+1).") }
    } else { message("  Expression data looks already log-transformed. Skipping log2(x+1).") }
    num_zeros_in_expr <- sum(expr == 0, na.rm = TRUE); if (num_zeros_in_expr > 0) { message(paste0("  Replacing ", num_zeros_in_expr, " zero values with ", zero_replacement_value, ".")); expr[expr == 0] <- zero_replacement_value }
    
    # --- IMPROVED fData and Gene ID Handling ---
    gene_id_cols <- c("Gene_Symbol", "GENE_SYMBOL", "gene_assignment", "Gene symbol", "ID", "gene", "ORF")
    chosen_gene_ids <- NULL
    original_probe_ids <- rownames(expr) # Store original probe IDs as a fallback
    
    # Check if fData is valid and has columns
    if (is.null(fData(eset)) || ncol(fData(eset)) == 0 || nrow(fData(eset)) == 0) {
      warning(paste0("  fData (feature data) for ", geo_id, " is empty or malformed. Cannot map probe IDs to gene symbols."));
      if (allow_na_gene_ids) {
        chosen_gene_ids <- original_probe_ids # Fallback to original probe IDs
        message(paste0("  Proceeding with original probe IDs for ", geo_id, ". Total probes: ", length(original_probe_ids)))
      } else {
        warning(paste0("  'allow_na_gene_ids' is FALSE, skipping dataset ", geo_id, " due to unmappable gene IDs."));
        next # Skip to next GEO ID
      }
    } else { # fData seems valid, try to find a gene ID column
      found_gene_id_col <- FALSE
      for (col_name in gene_id_cols) {
        if (col_name %in% colnames(fData(eset))) {
          current_gene_ids <- fData(eset)[[col_name]]
          # Only proceed if the column is not all NA/empty and has enough valid entries
          if (sum(!is.na(current_gene_ids) & current_gene_ids != "") > (0.5 * nrow(expr))) {
            if (any(duplicated(current_gene_ids[!is.na(current_gene_ids) & current_gene_ids != ""]))) {
              message(paste0("  Found duplicate gene IDs for ", geo_id, " in '", col_name, "'. Averaging expression."))
              # Create a temporary dataframe for aggregation
              temp_df <- data.frame(gene_id = current_gene_ids, expr, stringsAsFactors = FALSE)
              # Aggregate by gene_id, calculating mean for numeric columns
              aggregated_expr_df <- tryCatch({
                suppressMessages(temp_df %>%
                                   group_by(gene_id) %>%
                                   summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = 'drop'))
              }, error = function(e) {
                warning(paste0("  Error during gene aggregation for ", geo_id, " using '", col_name, "': ", e$message, ". Skipping aggregation."));
                return(NULL) # Indicate aggregation failure
              })
              
              if (!is.null(aggregated_expr_df) && nrow(aggregated_expr_df) > 0) {
                expr <- as.matrix(aggregated_expr_df[,-1]) # Convert back to matrix, exclude gene_id column
                rownames(expr) <- aggregated_expr_df$gene_id
                chosen_gene_ids <- aggregated_expr_df$gene_id
                message(paste0("  Used '", col_name, "' for gene IDs. Total unique genes: ", nrow(expr)))
                found_gene_id_col <- TRUE
                break # Exit the loop after successfully using a column
              }
            } else { # No duplicates, can use directly
              # Ensure the number of gene IDs matches rows in expr and they are not NA/empty
              if (length(current_gene_ids) == nrow(expr) && all(!is.na(current_gene_ids)) && all(current_gene_ids != "")) {
                rownames(expr) <- current_gene_ids
                chosen_gene_ids <- current_gene_ids
                message(paste0("  Used '", col_name, "' for gene IDs. Total genes: ", nrow(expr)))
                found_gene_id_col <- TRUE
                break # Exit the loop after finding a suitable column
              }
            }
          }
        }
      }
      # Fallback if fData was valid but no suitable gene ID column was found within it
      if (!found_gene_id_col) {
        if (allow_na_gene_ids) {
          warning(paste0("  Couldn't find suitable gene ID column for ", geo_id, " in fData. Using original probe IDs (", length(original_probe_ids), " probes)."));
          # If we reach here, rownames(expr) is still original_probe_ids, so no change needed
          chosen_gene_ids <- original_probe_ids
        } else {
          warning(paste0("  'allow_na_gene_ids' is FALSE, couldn't find suitable gene ID column for ", geo_id, ". Skipping."));
          next # Skip to next GEO ID
        }
      }
    }
    # --- End of Improved fData and Gene ID Handling ---
    
    
    colnames(expr) <- make.names(colnames(expr), unique = TRUE)
    expr_t <- as.data.frame(t(expr))
    expr_t <- expr_t %>% mutate(across(everything(), ~as.numeric(.) %>% replace(!is.finite(.), NA)))
    
    # FILTERING 1: Remove genes (columns) with too many NAs *within this dataset*
    initial_gene_count <- ncol(expr_t)
    na_counts <- colSums(is.na(expr_t))
    na_percentages <- na_counts / nrow(expr_t)
    genes_to_keep <- na_percentages <= max_na_gene_percentage
    expr_t <- expr_t[, genes_to_keep, drop = FALSE]
    if (ncol(expr_t) < initial_gene_count) { message(paste0("  Removed ", initial_gene_count - ncol(expr_t), " genes for ", geo_id, " due to exceeding ", round(max_na_gene_percentage*100), "% NA values within this dataset.")) }
    if (ncol(expr_t) == 0) { warning(paste0("  All genes removed after NA filtering for ", geo_id, ". Skipping.")); next }
    
    # Process metadata
    meta <- pData(eset)
    sample_ids <- rownames(meta)
    meta$Overall_Stage <- NA_character_
    temp_t_stage <- rep(NA_character_, nrow(meta))
    temp_n_stage <- rep(NA_character_, nrow(meta))
    temp_m_stage <- rep(NA_character_, nrow(meta))
    temp_sample_type <- rep(NA_character_, nrow(meta))
    
    stage_info_fields <- c("pathological stage:ch1", "pstage iorii:ch1", "disease state:ch1", "disease_stage:ch1",
                           "Stage:ch1", "m-stage:ch1", "n-stage:ch1", "t-stage:ch1", paste0("characteristics_ch1.", 1:20),
                           "stage", "clinical stage", "tumor_stage", "disease_stage", "ajcc_stage", "tnm_stage",
                           "stage_tumor", "pathologic_stage", "tumor_characteristics", "diagnosis:ch1",
                           "stage (ajcc)", "ajcc stage", "histology:ch1")
    stage_info_fields <- intersect(stage_info_fields, colnames(meta))
    
    roman_patterns <- c("stage\\s*(i{1,3}|iv|v)([ab])?", "^(i{1,3}|iv|v)([ab])?")
    numeric_alpha_patterns <- c("stage\\s*([1-4])([ab])?", "^([1-4])([ab])?")
    tnm_t_pattern <- "t[0-4]([ab]|is)?"; tnm_n_pattern <- "n[0-3]x?"; tnm_m_pattern <- "m[0-1]a?b?x?"
    plain_numeric_tnm_pattern <- "^([0-4])$"; normal_patterns <- c("normal", "control", "non-tumor", "healthy", "non malignant", "adjacent normal", "benign", "healthy tissue")
    
    if (length(stage_info_fields) == 0) { message(paste0("  No stage-related columns for ", geo_id, ". All samples will have NA for stage.")) } else {
      for (i in 1:nrow(meta)) {
        raw_stage_info <- paste(sapply(stage_info_fields, function(field) { if (!is.null(meta[[field]][i]) && !is.na(meta[[field]][i])) tolower(as.character(meta[[field]][i])) else "" }), collapse = " ")
        if (str_detect(raw_stage_info, paste(normal_patterns, collapse = "|"))) {
          temp_sample_type[i] <- "Normal"; meta$Overall_Stage[i] <- "Normal"; next
        } else { temp_sample_type[i] <- "Tumor" }
        
        extracted_overall_stage_raw <- NA_character_
        roman_match <- str_extract(raw_stage_info, paste(roman_patterns, collapse = "|")); if (!is.na(roman_match)) { extracted_overall_stage_raw <- roman_match } else {
          numeric_alpha_match <- str_extract(raw_stage_info, paste(numeric_alpha_patterns, collapse = "|")); if (!is.na(numeric_alpha_match)) { extracted_overall_stage_raw <- numeric_alpha_match } }
        
        meta$Overall_Stage[i] <- case_when(
          str_detect(extracted_overall_stage_raw, "(stage\\s*)?i([ab])?") ~ "stage1",
          str_detect(extracted_overall_stage_raw, "(stage\\s*)?ii([ab])?") ~ "stage2",
          str_detect(extracted_overall_stage_raw, "(stage\\s*)?iii([ab])?") ~ "stage3",
          str_detect(extracted_overall_stage_raw, "(stage\\s*)?iv([ab])?") ~ "stage4",
          str_detect(raw_stage_info, "stage greater than 1") ~ "stage2+",
          TRUE ~ NA_character_
        )
        
        t_val_raw <- str_extract(raw_stage_info, tnm_t_pattern); n_val_raw <- str_extract(raw_stage_info, tnm_n_pattern); m_val_raw <- str_extract(raw_stage_info, tnm_m_pattern)
        for (field in stage_info_fields) {
          field_content_lower <- tolower(as.character(meta[[field]][i]))
          if (is.na(t_val_raw) && str_detect(field, "t-stage|t_stage|characteristics_ch1") && !is.na(str_extract(field_content_lower, plain_numeric_tnm_pattern))) { t_val_raw <- paste0("t", str_extract(field_content_lower, plain_numeric_tnm_pattern)) }
          if (is.na(n_val_raw) && str_detect(field, "n-stage|n_stage|characteristics_ch1") && !is.na(str_extract(field_content_lower, plain_numeric_tnm_pattern))) { n_val_raw <- paste0("n", str_extract(field_content_lower, plain_numeric_tnm_pattern)) }
          if (is.na(m_val_raw) && str_detect(field, "m-stage|m_stage|characteristics_ch1") && !is.na(str_extract(field_content_lower, plain_numeric_tnm_pattern))) { m_val_raw <- paste0("m", str_extract(field_content_lower, plain_numeric_tnm_pattern)) }
        }
        temp_t_stage[i] <- t_val_raw; temp_n_stage[i] <- n_val_raw; temp_m_stage[i] <- m_val_raw
        
        if (is.na(meta$Overall_Stage[i]) && temp_sample_type[i] == "Tumor") {
          current_t <- temp_t_stage[i]; current_n <- temp_n_stage[i]; current_m <- temp_m_stage[i]
          inferred_m_for_logic <- ifelse(is.na(current_m) | current_m == "mx", "m0", current_m)
          meta$Overall_Stage[i] <- case_when(
            !is.na(current_m) & current_m %in% c("m1", "m1a", "m1b", "m1c") ~ "stage4",
            !is.na(current_n) & current_n %in% c("n2", "n3") & inferred_m_for_logic == "m0" ~ "stage3",
            !is.na(current_t) & current_t == "t4" & inferred_m_for_logic == "m0" ~ "stage3",
            !is.na(current_n) & current_n == "n1" & inferred_m_for_logic == "m0" ~ "stage2",
            !is.na(current_t) & current_t == "t3" & (is.na(current_n) | current_n %in% c("n0", "n1")) & inferred_m_for_logic == "m0" ~ "stage2",
            !is.na(current_t) & current_t %in% c("t1", "t1a", "t1b", "t1c", "t2", "t2a", "t2b") & (is.na(current_n) | current_n == "n0") & inferred_m_for_logic == "m0" ~ "stage1",
            TRUE ~ NA_character_
          )
        }
      }
      message(paste0("  Processed stage information for ", geo_id, ". Samples classified: ",
                     sum(!is.na(meta$Overall_Stage)), " valid stages, ", sum(temp_sample_type == "Normal"), " normal, ", sum(temp_sample_type == "Tumor"), " tumor."))
    }
    
    # Create meta_final with ONLY Overall_Stage and Dataset_Source_ID (added below merging)
    meta_final <- data.frame(
      Overall_Stage = meta$Overall_Stage,
      row.names = sample_ids,
      stringsAsFactors = FALSE
    )
    
    common_samples_initial <- intersect(rownames(expr_t), rownames(meta_final))
    valid_samples_with_stage <- common_samples_initial[!is.na(meta_final[common_samples_initial, "Overall_Stage"])]
    
    if (length(valid_samples_with_stage) == 0) { warning(paste0("  No samples with valid stage for ", geo_id, ". Skipping.")); next }
    
    expr_final <- expr_t[valid_samples_with_stage, , drop = FALSE]
    meta_final <- meta_final[valid_samples_with_stage, , drop = FALSE]
    
    if (nrow(expr_final) == 0 || ncol(expr_final) == 0) { warning(paste0("  Expression data empty after final filtering for ", geo_id, ". Skipping.")); next }
    if (nrow(meta_final) == 0) { warning(paste0("  Metadata empty after final filtering for ", geo_id, ". Skipping.")); next }
    
    all_expr_list[[geo_id]] <- expr_final
    all_meta_list[[geo_id]] <- meta_final
    
    message(paste0("  Successfully processed ", nrow(expr_final), " samples and ", ncol(expr_final), " genes for ", geo_id, "."))
  }
  
  message("\n--- Merging all successfully processed datasets ---")
  if (length(all_expr_list) == 0) { message("No datasets processed. Done."); return(NULL) }
  
  all_expr_with_ids <- lapply(names(all_expr_list), function(geo_id) {
    df <- all_expr_list[[geo_id]]; df$Sample_ID <- rownames(df); df$Dataset_Source_ID <- geo_id; return(df)
  })
  merged_expr <- bind_rows(all_expr_with_ids)
  rownames(merged_expr) <- merged_expr$Sample_ID; merged_expr$Sample_ID <- NULL
  # Remove Dataset_Source_ID from expression matrix, it will be in metadata
  merged_expr$Dataset_Source_ID <- NULL
  
  all_meta_with_ids <- lapply(names(all_meta_list), function(geo_id) {
    df <- all_meta_list[[geo_id]]; df$Sample_ID <- rownames(df); df$Dataset_Source_ID <- geo_id; return(df)
  })
  merged_meta <- bind_rows(all_meta_with_ids)
  rownames(merged_meta) <- merged_meta$Sample_ID; merged_meta$Sample_ID <- NULL
  
  
  message(paste0("  Final merged expression data has ", nrow(merged_expr), " samples and ", ncol(merged_expr), " genes."))
  message(paste0("  Final merged metadata has ", nrow(merged_meta), " samples and ", ncol(merged_meta), " columns."))
  message("  Unique stages found in merged data:")
  print(unique(merged_meta$Overall_Stage))
  
  # --- NEW FILTERING STEP: Filter merged expression data for genes with > max_na_gene_percentage NAs across ALL samples ---
  message(paste0("\n--- Filtering merged expression data for genes with >", round(max_na_gene_percentage*100), "% NAs across ALL samples ---"))
  initial_merged_gene_count <- ncol(merged_expr)
  na_counts_merged_expr <- colSums(is.na(merged_expr))
  na_percentages_merged_expr <- na_counts_merged_expr / nrow(merged_expr)
  genes_to_keep_final <- na_percentages_merged_expr <= max_na_gene_percentage
  
  merged_expr_filtered <- merged_expr[, genes_to_keep_final, drop = FALSE]
  
  if (ncol(merged_expr_filtered) < initial_merged_gene_count) {
    message(paste0("  Removed ", initial_merged_gene_count - ncol(merged_expr_filtered), " genes from the merged data due to exceeding ", round(max_na_gene_percentage*100), "% NA values (final count: ", ncol(merged_expr_filtered), " genes)."))
  } else {
    message("  No additional genes removed by post-merge NA filtering.")
  }
  
  if (ncol(merged_expr_filtered) == 0) {
    warning("All genes were removed from the merged expression data after final NA filtering. Cannot proceed with imputation.")
    return(NULL)
  }
  
  # Save initial merged files (pre-imputation for expression) - now uses the *filtered* merged data
  expr_filepath_raw_filtered <- file.path(output_dir, paste0(output_prefix, "_Expression_FilteredMerged.csv"))
  meta_filepath <- file.path(output_dir, paste0(output_prefix, "_Metadata.csv")) # metadata is unchanged
  
  write.csv(merged_expr_filtered, expr_filepath_raw_filtered, row.names = TRUE)
  message(paste0("  Saved filtered merged expression data (pre-imputation) to: ", expr_filepath_raw_filtered))
  
  write.csv(merged_meta, meta_filepath, row.names = TRUE)
  message(paste0("  Saved simplified metadata to: ", meta_filepath))
  
  message("DONE with initial processing and merging.")
  
  return(list(expression_matrix = merged_expr_filtered, metadata = merged_meta, output_dir = output_dir, output_prefix = output_prefix))
}


# --- 4. Execution and Imputation Steps ---

# The GEO IDs I want to work with.
geo_ids_to_process <- c("GSE166720", "GSE31210", "GSE31267", "GSE68465", "GSE50081", "GSE81089")

# Run the data processing pipeline
processed_data_results <- process_geo_luad_datasets(
  geo_ids = geo_ids_to_process,
  allow_na_gene_ids = TRUE,
  max_na_gene_percentage = 0.70 # Keeping this filter for general data quality
)

# Check if processing was successful before proceeding to imputation
if (!is.null(processed_data_results)) {
  merged_expression_data_filtered <- processed_data_results$expression_matrix
  merged_metadata <- processed_data_results$metadata
  output_dir <- processed_data_results$output_dir
  output_prefix <- processed_data_results$output_prefix
  
  message(paste0("\n--- Starting Imputation for Filtered Merged Expression Data (using Median Imputation) ---"))
  total_nas_before_imputation <- sum(is.na(merged_expression_data_filtered))
  message(paste0("Total NAs in expression data before imputation: ", total_nas_before_imputation))
  if (total_nas_before_imputation > 0) {
    message("Percentage of NAs before imputation: ", round((total_nas_before_imputation / (nrow(merged_expression_data_filtered) * ncol(merged_expression_data_filtered))) * 100, 2), "%")
    
    # Perform Median Imputation
    message("Performing median imputation. This is a fast and memory-efficient method.")
    # For each column (gene), calculate its median, then replace NAs in that column with its median.
    imputed_expression_data <- as.data.frame(
      apply(merged_expression_data_filtered, 2, function(x) {
        # Ensure there are non-NA values to compute the median
        if (sum(!is.na(x)) > 0) {
          x[is.na(x)] <- median(x, na.rm = TRUE)
        } else {
          # If a column is all NAs (should be rare due to prior filtering), impute with 0 or a very small value
          x[is.na(x)] <- 0 # Or some other reasonable default if all values are NA
          warning(paste0("  Column with all NAs encountered during median imputation. Imputed with 0. This might indicate an issue with prior filtering or extremely sparse data."))
        }
        return(x)
      })
    )
    # Ensure row names are preserved after apply (apply can sometimes drop them)
    rownames(imputed_expression_data) <- rownames(merged_expression_data_filtered)
    
    message("Median Imputation complete.")
    total_nas_after_imputation <- sum(is.na(imputed_expression_data))
    if (total_nas_after_imputation == 0) {
      message("All NAs successfully imputed using medians.")
    } else {
      warning(paste0("After median imputation, ", total_nas_after_imputation, " NAs still remain. This is unexpected and should be investigated. It might occur if a gene had NO non-missing values."));
    }
    
  } else {
    message("No NAs were found, so no imputation was performed.")
    imputed_expression_data <- merged_expression_data_filtered
  }
  
  
  # --- 5. Save Final Imputed Expression Data ---
  imputed_expr_filepath <- file.path(output_dir, paste0(output_prefix, "_Expression_Imputed_Median.csv")) # Changed filename to reflect method
  write.csv(imputed_expression_data, imputed_expr_filepath, row.names = TRUE)
  message(paste0("  Saved imputed expression data to: ", imputed_expr_filepath))
  
} else {
  message("Data processing results not available. Imputation skipped.")
}

message("\n--- Script finished. ---")









#MAKE SURE ALL CSVS HAVE THE RIGHT DATA


# Load required library
library(dplyr)

# Define GEO input/output paths
geo_meta_input_file <- "/Users/rauts/Desktop/GEO_LUAD_Metadata.csv" # This is the file produced by the comprehensive GEO script
geo_meta_output_file_stages_only <- "GEO_LUAD_Metadata_StagesOnly.csv"

message("\n--- Processing GEO Metadata: Selecting 'Overall_Stage' ---")

if (!file.exists(geo_meta_input_file)) stop(paste0("ERROR: GEO metadata file not found at ", geo_meta_input_file))

geo_meta_raw <- read.csv(geo_meta_input_file, row.names = 1, stringsAsFactors = FALSE)
message(paste0("GEO raw metadata loaded: ", nrow(geo_meta_raw), " rows, ", ncol(geo_meta_raw), " columns."))

if (!"Overall_Stage" %in% colnames(geo_meta_raw)) {
  stop("ERROR: 'Overall_Stage' column not found in GEO metadata. Cannot proceed. Check the comprehensive GEO script's output.")
}

geo_meta_stages_only <- geo_meta_raw %>% dplyr::select(Overall_Stage)
write.csv(geo_meta_stages_only, geo_meta_output_file_stages_only, row.names = TRUE)
message(paste0("Simplified GEO metadata (stages only) saved to: ", geo_meta_output_file_stages_only))










#COMBINE EVERYTHING

# --- 1. Load Required Libraries ---
library(dplyr)
library(stringr)

# --- 2. Define File Paths for Merging ---
message("--- Merging: Defining File Paths ---")

# Input files (these are outputs from the Preprocessing Script or assumed to be ready)
# GEO expression: Assumed to already have gene symbols as columns (original input)
geo_expr_file <- "/Users/rauts/Library/Group Containers/group.com.apple.notes/Accounts/B28C977B-06D4-43D7-87F6-043B1724C3A7/Media/08201B08-8E75-4485-8EAD-065683E1E899/GEO_LUAD_Expression_Imputed_Median.csv" # <--- CORRECTED: Should be in working directory after GEO script
geo_meta_file <- "GEO_LUAD_Metadata_StagesOnly.csv" # Output from GEO metadata snippet

# TCGA expression: Output from YOUR NEW COMPREHENSIVE TCGA SCRIPT
tcga_expr_file <- "TCGA_LUAD_Expression_VST_Transposed_GeneSymbols.csv" # <--- CORRECTED: Named by your comprehensive TCGA script
# TCGA metadata: Output from YOUR NEW COMPREHENSIVE TCGA SCRIPT
tcga_meta_file <- "TCGA_LUAD_Stage_Labels.csv" # <--- CORRECTED: Should be in working directory after TCGA script


# Output file paths for the combined data (these will be created in your current working directory)
combined_expr_output_file <- "Combined_GEO_TCGA_Expression_Imputed_VST.csv"
combined_meta_output_file <- "Combined_GEO_TCGA_Metadata.csv"

library(tidyverse) # Loads dplyr, readr, tibble, etc.
library(readr)

# --- 3. Load Expression Data ---
message("\n--- Merging: Loading Expression Data ---")

# Check if files exist before trying to read them
if (!file.exists(geo_expr_file)) stop(paste0("ERROR: GEO expression file not found at ", geo_expr_file))
if (!file.exists(geo_meta_file)) stop(paste0("ERROR: GEO metadata file not found at ", geo_meta_file))
if (!file.exists(tcga_expr_file)) stop(paste0("ERROR: TCGA expression file not found at ", tcga_expr_file))
if (!file.exists(tcga_meta_file)) stop(paste0("ERROR: TCGA metadata file not found at ", tcga_meta_file))

# Use read_csv and explicitly rename the first column to 'SampleID'
# This assumes the first column in your CSVs contains the sample identifiers.
# 'show_col_types = FALSE' suppresses messages about inferred column types, making output cleaner.
geo_expr_df <- read_csv(geo_expr_file, show_col_types = FALSE) %>%
  rename(SampleID = 1) # Rename the first column (which was row.names) to SampleID
tcga_expr_df <- read_csv(tcga_expr_file, show_col_types = FALSE) %>%
  rename(SampleID = 1) # Rename the first column to SampleID

message(paste0("GEO expression data loaded: ", nrow(geo_expr_df), " samples, ", ncol(geo_expr_df) - 1, " genes (excluding SampleID)."))
message(paste0("TCGA expression data loaded (now with Gene Symbols): ", nrow(tcga_expr_df), " samples, ", ncol(tcga_expr_df) - 1, " genes (excluding SampleID)."))








# --- 3. Map GEO Probe IDs to Gene Symbols (Memory-Efficient Method) ---
message("\n--- Mapping GEO Affymetrix Probe IDs to HGNC Gene Symbols (Memory-Efficient Method) ---")

# 1. Connect to Ensembl BioMart
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", host = "https://www.ensembl.org")

# 2. Identify the correct Affymetrix platform attribute
affy_probe_attribute <- 'affy_hg_u133_plus_2' # Confirmed attribute for GPL570

# Get the mapping from Affymetrix probe IDs to HGNC gene symbols
gene_map <- getBM(attributes = c(affy_probe_attribute, 'hgnc_symbol'),
                  filters = affy_probe_attribute,
                  values = colnames(geo_expr_df)[-1], # Use gene names from the loaded 'geo_expr_df'
                  mart = ensembl)

# 3. Clean and prepare the mapping table
gene_map_clean <- gene_map %>%
  filter(!is.na(hgnc_symbol) & hgnc_symbol != "")

# Create a named list where names are HGNC symbols and values are vectors of probe IDs
hgnc_to_probes_map <- gene_map_clean %>%
  group_by(hgnc_symbol) %>%
  summarise(probes = list(!!sym(affy_probe_attribute)), .groups = 'drop') %>%
  tibble::deframe() # Converts to a named vector/list

# Get the list of unique HGNC symbols to process (used for loop and progress tracking)
unique_hgnc_symbols_to_map <- names(hgnc_to_probes_map)

# Ensure there are symbols to process, otherwise stop
if (length(unique_hgnc_symbols_to_map) == 0) {
  stop("ERROR: No unique HGNC symbols found after mapping. Please check 'gene_map_clean' content and BioMart connection.")
}

total_probes_in_data <- ncol(geo_expr_df) - 1 # Exclude SampleID
mapped_probes_count_biomart <- length(unique(gene_map_clean[[affy_probe_attribute]])) # How many unique probes biomaRt mapped
unmapped_probes_count <- total_probes_in_data - mapped_probes_count_biomart

message(paste0("Prepared mapping for ", length(unique_hgnc_symbols_to_map), " unique HGNC symbols."))
message(paste0("From ", total_probes_in_data, " initial probes, BioMart mapped ", mapped_probes_count_biomart, " unique probes."))
message(paste0(unmapped_probes_count, " probes could not be mapped by BioMart."))


# --- Memory-efficient processing of GEO expression data ---
message("\nProcessing GEO expression by gene to reduce memory footprint...")

# Initialize a list to store expression data for each unique HGNC symbol
processed_gene_columns <- list()

# Get SampleIDs once to ensure consistency and order
sample_ids_df <- geo_expr_df %>% dplyr::select(SampleID)

# Progress tracking for the loop
progress_counter <- 0
total_genes_to_process <- length(unique_hgnc_symbols_to_map) # This variable is now defined!
last_progress_percent <- 0

# Loop through each unique HGNC symbol to aggregate probe data
for (hgnc_sym in unique_hgnc_symbols_to_map) {
  progress_counter <- progress_counter + 1
  current_progress_percent <- floor((progress_counter / total_genes_to_process) * 100)
  if (current_progress_percent >= last_progress_percent + 5 || progress_counter == total_genes_to_process) {
    message(paste0("  Progress: ", current_progress_percent, "% (", progress_counter, "/", total_genes_to_process, " genes processed)"))
    last_progress_percent <- current_progress_percent
  }
  
  probes_for_current_gene <- hgnc_to_probes_map[[hgnc_sym]]
  
  # Select relevant probe columns from the original geo_expr_df
  existing_probes_for_gene <- intersect(probes_for_current_gene, colnames(geo_expr_df))
  
  if (length(existing_probes_for_gene) > 0) {
    gene_expr_data <- geo_expr_df %>% dplyr::select(all_of(existing_probes_for_gene))
    mean_expression <- rowMeans(gene_expr_data, na.rm = TRUE)
    processed_gene_columns[[hgnc_sym]] <- mean_expression
  } else {
    processed_gene_columns[[hgnc_sym]] <- rep(NA, nrow(geo_expr_df))
  }
}

message("\nCombining processed gene data columns...")

# Convert the list of gene expression vectors into a data frame
geo_expr_gene_columns <- as.data.frame(processed_gene_columns)

# Prepend SampleID column
geo_expr_final <- bind_cols(sample_ids_df, geo_expr_gene_columns)


message(paste0("GEO expression data after mapping and aggregation: ",
               nrow(geo_expr_final), " samples, ", ncol(geo_expr_final) - 1, " genes (HGNC symbols)."))
# --- END OF GEO MAPPING AND AGGREGATION BLOCK ---


# --- 4. Harmonize Gene Names (Column Names) ---
# Now, geo_expr_final should have HGNC gene symbols as column names,
# which can be directly compared with TCGA gene symbols.
common_genes <- intersect(colnames(geo_expr_final)[-1], colnames(tcga_expr_df)[-1])

if (length(common_genes) == 0) {
  stop("ERROR: No common genes found between GEO and processed TCGA expression data AFTER MAPPING. Please check mapping steps or data content.")
}

message(paste0("Found ", length(common_genes), " common genes between GEO and TCGA datasets."))

# Subset both dataframes to only include SampleID and common genes
geo_expr_common <- geo_expr_final %>% # Use the final, mapped GEO data
  dplyr::select(SampleID, all_of(common_genes))

tcga_expr_common <- tcga_expr_df %>% # Use the original TCGA data
  dplyr::select(SampleID, all_of(common_genes))

message("Subsetting expression data to common genes...")
message(paste0("GEO expression after common gene subset: ", nrow(geo_expr_common), " samples, ", ncol(geo_expr_common) - 1, " genes."))
message(paste0("TCGA expression after common gene subset: ", nrow(tcga_expr_common), " samples, ", ncol(tcga_expr_common) - 1, " genes."))


# --- 5. Combine Expression Data ---
combined_expr <- bind_rows(geo_expr_common, tcga_expr_common)

message(paste0("Combined expression matrix created: ", nrow(combined_expr), " samples, ", ncol(combined_expr) - 1, " genes (excluding SampleID)."))

# --- 6. Load and Prepare Metadata ---
message("\n--- Merging: Loading and Preparing Metadata ---")

# Use read_csv for metadata files, renaming the first column to 'SampleID'
geo_meta_raw <- read_csv(geo_meta_file, show_col_types = FALSE) %>%
  rename(SampleID = 1) %>%
  filter(SampleID %in% geo_expr_final$SampleID) # Filter against the FINAL GEO expression samples

tcga_meta_raw <- read_csv(tcga_meta_file, show_col_types = FALSE) %>%
  rename(SampleID = 1) %>%
  filter(SampleID %in% tcga_expr_df$SampleID) # Filter against the TCGA expression samples

# Add 'Dataset_Source' and 'Dataset_Source_ID'
geo_meta_final <- geo_meta_raw %>%
  mutate(Dataset_Source = "GEO",
         Dataset_Source_ID = NA_character_) %>% # Explicitly add NA column for alignment
  dplyr::select(SampleID, Overall_Stage, Dataset_Source, Dataset_Source_ID)

tcga_meta_final <- tcga_meta_raw %>%
  mutate(Dataset_Source = "TCGA",
         Dataset_Source_ID = "TCGA-LUAD") %>%
  dplyr::rename(Overall_Stage = stage_label) %>% # Rename as per your TCGA script's output
  dplyr::select(SampleID, Overall_Stage, Dataset_Source, Dataset_Source_ID)

# Combine the metadata tables using bind_rows
combined_meta <- bind_rows(geo_meta_final, tcga_meta_final)


# Ensure sample order in combined_meta matches combined_expr by SampleID.
combined_meta <- tibble(SampleID = combined_expr$SampleID) %>%
  left_join(combined_meta, by = "SampleID")

message(paste0("Combined metadata created: ", nrow(combined_meta), " samples, ", ncol(combined_meta), " columns."))

# --- NEW ADDITION STARTS HERE ---
message("\n--- Standardizing Overall_Stage Labels ---")
# Remove leading/trailing whitespace and convert to lowercase for consistency
combined_meta$Overall_Stage <- tolower(trimws(combined_meta$Overall_Stage))

# Check unique values again to confirm standardization
message("Unique stages after standardization:")
print(unique(combined_meta$Overall_Stage))
message("Sample counts per stage after standardization:")
print(table(combined_meta$Overall_Stage, combined_meta$Dataset_Source, useNA = "ifany"))


message("\n--- Analyzing Stage 3 and Stage 4 Distribution by Dataset ---")

# Filter for Stage 3 and Stage 4 samples
stage3_4_data <- combined_meta %>%
  filter(Overall_Stage %in% c("stage3", "stage4"))

if (nrow(stage3_4_data) == 0) {
  message("No 'stage3' or 'stage4' samples found after standardization. Cannot analyze distribution.")
} else {
  # Count samples per stage and dataset source
  stage3_4_distribution <- stage3_4_data %>%
    group_by(Dataset_Source, Overall_Stage) %>%
    summarise(Count = n(), .groups = 'drop') %>%
    pivot_wider(names_from = Overall_Stage, values_from = Count, values_fill = 0)
  
  message("Distribution of Stage 3 and Stage 4 samples by Dataset Source:")
  print(stage3_4_distribution)
  
  # Calculate proportions
  stage3_4_total_by_source <- stage3_4_data %>%
    group_by(Dataset_Source) %>%
    summarise(Total_Stage3_4 = n(), .groups = 'drop')
  
  message("\nTotal Stage 3 & 4 samples by Dataset Source:")
  print(stage3_4_total_by_source)
  
  # Find which source has more Stage 3 & 4
  if (nrow(stage3_4_total_by_source) > 0) {
    # Ensure 'geo' and 'tcga' are converted to lowercase for comparison, as you standardized Overall_Stage
    stage3_4_total_by_source$Dataset_Source <- tolower(stage3_4_total_by_source$Dataset_Source)
    
    if ("geo" %in% stage3_4_total_by_source$Dataset_Source && "tcga" %in% stage3_4_total_by_source$Dataset_Source) {
      geo_stage3_4_count <- stage3_4_total_by_source %>% filter(Dataset_Source == "geo") %>% pull(Total_Stage3_4)
      tcga_stage3_4_count <- stage3_4_total_by_source %>% filter(Dataset_Source == "tcga") %>% pull(Total_Stage3_4)
      
      if (geo_stage3_4_count > tcga_stage3_4_count) {
        message(paste0("\nThe GEO dataset has more 'stage3' and 'stage4' samples (", geo_stage3_4_count, ") than TCGA (", tcga_stage3_4_count, ")."))
      } else if (tcga_stage3_4_count > geo_stage3_4_count) {
        message(paste0("\nThe TCGA dataset has more 'stage3' and 'stage4' samples (", tcga_stage3_4_count, ") than GEO (", geo_stage3_4_count, ")."))
      } else {
        message("\nBoth GEO and TCGA datasets have an equal number of 'stage3' and 'stage4' samples.")
      }
    } else if ("geo" %in% stage3_4_total_by_source$Dataset_Source) {
      message("\nOnly GEO dataset contains 'stage3' and 'stage4' samples.")
    } else if ("tcga" %in% stage3_4_total_by_source$Dataset_Source) {
      message("\nOnly TCGA dataset contains 'stage3' and 'stage4' samples.")
    } else {
      message("\nUnexpected: No 'geo' or 'tcga' source found for stage 3/4, but data exists.")
    }
  }
}
# --- NEW ADDITION ENDS HERE ---


# --- 7. Final Checks ---
if (!identical(combined_expr$SampleID, combined_meta$SampleID)) {
  stop("ERROR: Sample IDs of combined expression and metadata do not match. Review merging process.")
} else {
  message("Sample IDs successfully matched between combined expression and metadata.")
}

if (sum(is.na(combined_expr %>% dplyr::select(-SampleID))) > 0) {
  warning("WARNING: NAs found in combined expression matrix after merging. This is unexpected if both sources were fully imputed/normalized.")
}

message("Unique stages in combined dataset:")
print(unique(combined_meta$Overall_Stage)) # This will now show standardized names
message("Sample counts per stage in combined dataset:")
print(table(combined_meta$Overall_Stage, combined_meta$Dataset_Source, useNA = "ifany")) # This will also use standardized names

# --- 8. Save Combined Data ---
message("Saving combined expression and metadata files...")

write_csv(combined_expr, combined_expr_output_file)
write_csv(combined_meta, combined_meta_output_file)

message(paste0("Combined expression data saved to: ", combined_expr_output_file))
message(paste0("Combined metadata saved to: ", combined_meta_output_file))
message("\n--- Merging of GEO and TCGA datasets complete! ---")















library(ggplot2)
library(dplyr)

# Function to generate and display a volcano plot for a given stage
# full_deg_df: The dataframe containing full DESeq2 results (log2FoldChange, padj/pvalue)
# stage_name: A string representing the stage (e.g., "1", "2", "3", "4")
display_volcano_plot_for_stage <- function(full_deg_df, stage_name) {
  
  # Ensure the data frame has the necessary columns
  if (!"log2FoldChange" %in% names(full_deg_df) || !("padj" %in% names(full_deg_df) || "pvalue" %in% names(full_deg_df))) {
    stop(paste0("Data frame for Stage ", stage_name, " must contain 'log2FoldChange' and either 'padj' or 'pvalue' columns."))
  }
  
  # Determine which p-value column to use
  p_col_name <- ifelse("padj" %in% names(full_deg_df), "padj", "pvalue")
  
  # Calculate -log10(p-adjusted)
  plot_df <- full_deg_df %>%
    mutate(neg_log10_p = -log10(!!sym(p_col_name))) # Use !!sym() for dynamic column naming
  
  # Define cutoffs (for coloring purposes)
  log2fc_cutoff <- 1
  padj_cutoff <- 0.05
  
  # Categorize genes for coloring:
  plot_df <- plot_df %>%
    mutate(
      category = case_when(
        log2FoldChange > log2fc_cutoff & !!sym(p_col_name) < padj_cutoff ~ "Upregulated",
        log2FoldChange < -log2fc_cutoff & !!sym(p_col_name) < padj_cutoff ~ "Downregulated",
        !is.na(padj) & !is.na(log2FoldChange) ~ "Not Significant", # Catch non-significant but valid entries
        TRUE ~ NA_character_ # Assign NA for rows where padj or log2FoldChange were originally NA
      )
    ) %>%
    # Ensure "Upregulated" and "Downregulated" are plotted on top, and define order for legend
    mutate(category = factor(category, levels = c("Not Significant", "Downregulated", "Upregulated")))
  
  
  # Create the volcano plot
  p <- ggplot(plot_df, aes(x = log2FoldChange, y = neg_log10_p, color = category, size = category, alpha = category)) +
    geom_point() +
    scale_color_manual(
      values = c(
        "Upregulated" = "red",
        "Downregulated" = "blue",
        "Not Significant" = "grey"
      ),
      na.value = "purple" # Color NA points distinctly, if any exist
    ) +
    # Adjust size and alpha for each category
    scale_size_manual(values = c(
      "Upregulated" = 1.8,
      "Downregulated" = 1.8,
      "Not Significant" = 0.8
    )) +
    scale_alpha_manual(values = c(
      "Upregulated" = 0.9,
      "Downregulated" = 0.9,
      "Not Significant" = 0.4
    )) +
    labs(
      title = paste0('Volcano Plot: Stage ', stage_name, ' vs Normal'),
      x = expression(log[2]~"Fold Change"),
      y = expression(-log[10]~italic(P)[adj])
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 20),
      axis.title = element_text(size = 25),
      axis.text = element_text(size = 10),
      legend.position = "right",
      legend.title = element_blank()
    )
  
  print(p) # Print the plot object to display it in RStudio's plot pane
  message(paste0("Volcano plot displayed for Stage ", stage_name, "."))
}

# --- Main script to call the function for all stages ---

# IMPORTANT: Ensure these dataframes are loaded in your R environment!
# Based on your previous code, these are the full DEG result dataframes:
# DEG_s1_vs_norm_df
# res_df_stage2_vs_normal
# res_df_stage3_vs_normal
# DEG_s4_vs_norm_df

# Example of how you would load them if starting a fresh session:
# library(readr) # If using read_csv
# DEG_s1_vs_norm_df <- read_csv("/path/to/your/DEG_s1_vs_norm_df.csv") # Adjust path and function as needed
# res_df_stage2_vs_normal <- read_csv("/path/to/your/res_df_stage2_vs_normal.csv")
# res_df_stage3_vs_normal <- read_csv("/path/to/your/res_df_stage3_vs_normal.csv")
# DEG_s4_vs_norm_df <- read_csv("/path/to/your/DEG_s4_vs_norm_df.csv")


# Call the function for each stage
display_volcano_plot_for_stage(data_frame_res_s1_vs_norm, "1")
display_volcano_plot_for_stage(res_df_stage2_vs_normal, "2")
display_volcano_plot_for_stage(res_df_stage3_vs_normal, "3") # Assuming this is the correct full results df
display_volcano_plot_for_stage(data_frame_res_s4_vs_norm, "4")


str(data_frame_res_s1_vs_norm)
str(DEG_s1_vs_norm_df)

str(DEGs_stage2_vs_normal)
str(DEGs_stage3_vs_normal)
str(DEG_s4_vs_norm_df)

BiocManager::install(c("sva"))





# R Script to Download, Process, and Combine GSE10072 with Existing Data

# --- 0. Load Libraries ---
library(GEOquery)   # For downloading GEO data
library(limma)     # For microarray normalization
library(sva)       # For ComBat batch correction
library(dplyr)     # For data manipulation
library(tidyr)     # For data manipulation (e.g., pivot_wider/longer if needed)
library(AnnotationDbi) # For gene ID mapping
library(org.Hs.eg.db) # Human annotation database

# --- 1. Define File Paths ---
# Path to your existing combined data
existing_expr_file <- "Combined_GEO_TCGA_Expression_Imputed_VST.csv"
existing_meta_file <- "Combined_GEO_TCGA_Metadata.csv"

# Output paths for the new combined data
output_expr_file <- "Combined_All_Expression_BatchCorrected.csv"
output_meta_file <- "Combined_All_Metadata.csv"

# --- 2. Download and Process GSE10072 ---
gse_id <- "GSE10072"
cat(paste0("--- Downloading and processing ", gse_id, " ---\n"))

# Download the GSE Series Matrix file
# GSEMatrix=TRUE ensures you get the processed expression data and metadata in ExpressionSet format
gse <- getGEO(gse_id, GSEMatrix = TRUE, AnnotGPL = FALSE) # AnnotGPL=FALSE for faster download, we'll do our own annotation

# --- FIX START ---
# Check if gse is a list (which it typically is when GSEMatrix=TRUE)
if (is.list(gse)) {
  if (length(gse) == 1) {
    gse <- gse[[1]] # Extract the single ExpressionSet object from the list
    cat("Extracted single ExpressionSet from the list returned by getGEO.\n")
  } else {
    # If there are multiple platforms, you need to decide which one to use.
    # For GSE10072, it typically only has one (GPL96), but this handles the general case.
    gse <- gse[[1]] # For simplicity, take the first ExpressionSet. Adjust if needed.
    cat("Multiple ExpressionSet objects found for GSE10072, taking the first one (gse[[1]]).\n")
  }
} else if (!is(gse, "ExpressionSet")) {
  stop("getGEO did not return an ExpressionSet or a list of ExpressionSets. Please check the GEO ID.")
}

# Extract expression data
expr_gse10072 <- exprs(gse)

# Extract metadata
meta_gse10072 <- pData(gse)

cat("Original GSE10072 dimensions: Expression (genes x samples) =", dim(expr_gse10072)[1], "x", dim(expr_gse10072)[2], "\n")
cat("Original GSE10072 metadata rows =", nrow(meta_gse10072), "\n")

# --- 3. Clean and Standardize GSE10072 Metadata ---
cat("--- Cleaning and standardizing GSE10072 metadata ---\n")

# First, create a 'SampleID' column from row names
meta_gse10072$SampleID <- rownames(meta_gse10072)

# Identify the exact column containing the pathological stage information
# *** UPDATE THIS LINE WITH THE EXACT COLUMN NAME YOU FOUND: "Stage:ch1" ***
stage_column_candidates <- c("Stage:ch1") # <--- THIS IS THE UPDATED LINE

found_stage_col <- NA
for (col_name in stage_column_candidates) {
  if (col_name %in% names(meta_gse10072)) {
    found_stage_col <- col_name
    break
  }
}

if (!is.na(found_stage_col)) {
  meta_gse10072$Overall_Stage <- meta_gse10072[[found_stage_col]]
  cat(paste0("Using '", found_stage_col, "' for staging.\n"))
} else {
  stop("Could not find a common 'stage' or 'disease state' column. Please inspect GSE10072 metadata manually (e.g., View(meta_gse10072)) and adjust the 'stage_column_candidates' vector.")
}

# Clean up stage values (remove prefixes, trim whitespace, convert to uppercase for easier matching)
# Given the column name "Stage:ch1", it's possible the values are directly "IIB", "IB", "IIA", etc.,
# without a "Stage: " prefix. Let's adjust the gsub to be safe, but primarily focus on trimws and toupper.
meta_gse10072$Overall_Stage <- toupper(gsub(".*[Ss]tage: ", "", meta_gse10072$Overall_Stage)) # Try to remove "Stage: " or "stage: "
meta_gse10072$Overall_Stage <- trimws(meta_gse10072$Overall_Stage)

# Standardize stage names to your existing format ('normal', 'stage1', 'stage2', 'stage3', 'stage4')
meta_gse10072$Overall_Stage_Standardized <- NA

# Map normal samples
meta_gse10072$Overall_Stage_Standardized[grep("NORMAL|NON-TUMOR", meta_gse10072$Overall_Stage)] <- "normal"
meta_gse10072$Overall_Stage_Standardized[grep("ADJACENT NORMAL", meta_gse10072$Overall_Stage)] <- "normal" # Specific for GSE10072

# Map tumor stages using regex for robustness
# Stage I (IA, IB)
meta_gse10072$Overall_Stage_Standardized[grep("^I[AB]?$", meta_gse10072$Overall_Stage)] <- "stage1"

# Stage II (IIA, IIB)
meta_gse10072$Overall_Stage_Standardized[grep("^II[AB]?$", meta_gse10072$Overall_Stage)] <- "stage2"

# Stage III (IIIA, IIIB)
meta_gse10072$Overall_Stage_Standardized[grep("^III[AB]?$", meta_gse10072$Overall_Stage)] <- "stage3"

# Stage IV
meta_gse10072$Overall_Stage_Standardized[grep("^IV$", meta_gse10072$Overall_Stage)] <- "stage4"


# Filter out samples that couldn't be mapped to a standard stage or are not directly tumor/normal
meta_gse10072_clean <- meta_gse10072 %>%
  filter(!is.na(Overall_Stage_Standardized)) %>%
  dplyr::select(SampleID, Overall_Stage = Overall_Stage_Standardized) # Rename to Overall_Stage

cat("GSE10072 Stage distribution after cleaning and standardization:\n")
print(table(meta_gse10072_clean$Overall_Stage))

# Add Dataset_Source column
meta_gse10072_clean$Dataset_Source <- gse_id

# --- FIX START ---
# Directly set SampleID as row names and then remove the column.
# This avoids issues with `column_to_rownames` on dataframes that already have row names.
rownames(meta_gse10072_clean) <- meta_gse10072_clean$SampleID
meta_gse10072_clean <- dplyr::select(meta_gse10072_clean, -SampleID)
# --- FIX END ---

# Ensure expression data column names match metadata row names
# Re-align expression data to the cleaned metadata
colnames(expr_gse10072) <- rownames(meta_gse10072) # Original sample IDs from metadata
expr_gse10072 <- expr_gse10072[, rownames(meta_gse10072_clean)] # Filter to only cleaned samples





# --- 4. Gene ID Mapping (Probe IDs to Ensembl/Symbol) ---
cat("--- Mapping gene IDs for GSE10072 ---\n")

# GSE10072 uses Platform GPL96 (Affymetrix Human Genome U133A Array)
# This platform uses Affy Probe IDs. We need to convert them to gene symbols
# or Ensembl IDs to match your existing data. Assuming your combined data uses Gene Symbols.

# Get annotation data for GPL96
gpl <- getGEO(gse@annotation, AnnotGPL = TRUE)
gpl_anno <- Table(gpl)

# --- FIX START ---
# Extract relevant columns for mapping: 'ID' (probe ID) and 'Gene symbol'
# We now know the exact column name is "Gene symbol"
if ("Gene symbol" %in% names(gpl_anno)) {
  probe_map <- gpl_anno %>% dplyr::select(ID, `Gene symbol`) # Use backticks for column names with spaces
  names(probe_map)[names(probe_map) == "Gene symbol"] <- "Gene Symbol" # Standardize to "Gene Symbol"
} else {
  stop("Could not find the 'Gene symbol' column in GPL96 annotation. Please inspect gpl_anno object if this error persists.")
}
# --- FIX END ---

probe_map <- probe_map %>%
  distinct(ID, .keep_all = TRUE) %>% # Remove duplicate probe IDs if any
  filter(!is.na(`Gene Symbol`) & `Gene Symbol` != "" & !grepl("---", `Gene Symbol`)) # Remove NA/empty/junk mappings

# Map probe IDs to gene symbols
expr_gse10072_mapped <- expr_gse10072[rownames(expr_gse10072) %in% probe_map$ID, ]
rownames(expr_gse10072_mapped) <- probe_map$`Gene Symbol`[match(rownames(expr_gse10072_mapped), probe_map$ID)]

# Handle duplicate gene symbols (take the mean for simplicity, or choose another method like median/max)
expr_gse10072_mapped <- as.data.frame(expr_gse10072_mapped) %>%
  tibble::rownames_to_column("GeneSymbol") %>%
  group_by(GeneSymbol) %>%
  summarise(across(everything(), mean), .groups = 'drop') %>%
  tibble::column_to_rownames("GeneSymbol")

cat("GSE10072 dimensions after gene mapping: Expression (genes x samples) =", dim(expr_gse10072_mapped)[1], "x", dim(expr_gse10072_mapped)[2], "\n")

# --- 5. Save Processed GSE10072 Data ---
cat(paste0("--- Saving processed GSE10072 data to ", output_gse10072_expr_file, " and ", output_gse10072_meta_file, " ---\n"))

# Transpose expression data back to samples as rows, genes as columns (for Python compatibility)
final_gse10072_expr_df <- as.data.frame(t(expr_gse10072_mapped))
final_gse10072_meta_df <- as.data.frame(meta_gse10072_clean)

write.csv(final_gse10072_expr_df, output_gse10072_expr_file, row.names = TRUE)
write.csv(final_gse10072_meta_df, output_gse10072_meta_file, row.names = TRUE)

cat("Script finished successfully. New files saved:\n")
cat(output_gse10072_expr_file, "\n")
cat(output_gse10072_meta_file, "\n")

# --- Optional: Verify Stage Distribution of New Data ---
cat("\nStage distribution of the newly processed GSE10072 data:\n")
print(table(final_gse10072_meta_df$Overall_Stage, final_gse10072_meta_df$Dataset_Source))







n_stage1_up <- nrow(DEG_s1_vs_norm_df[
  DEG_s1_vs_norm_df$log2FoldChange > 1 &
    DEG_s1_vs_norm_df$padj < 0.05, ])

n_stage1_down <- nrow(DEG_s1_vs_norm_df[
  DEG_s1_vs_norm_df$log2FoldChange < -1 &
    DEG_s1_vs_norm_df$padj < 0.05, ])

n_stage1_total <- n_stage1_up + n_stage1_down

# Stage 2
n_stage2_up <- nrow(DEGs_stage2_vs_normal[
  DEGs_stage2_vs_normal$log2FoldChange > 1 &
    DEGs_stage2_vs_normal$padj < 0.05, ])

n_stage2_down <- nrow(DEGs_stage2_vs_normal[
  DEGs_stage2_vs_normal$log2FoldChange < -1 &
    DEGs_stage2_vs_normal$padj < 0.05, ])

n_stage2_total <- n_stage2_up + n_stage2_down

# Stage 3
n_stage3_up <- nrow(DEGs_stage3_vs_normal[
  DEGs_stage3_vs_normal$log2FoldChange > 1 &
    DEGs_stage3_vs_normal$padj < 0.05, ])

n_stage3_down <- nrow(DEGs_stage3_vs_normal[
  DEGs_stage3_vs_normal$log2FoldChange < -1 &
    DEGs_stage3_vs_normal$padj < 0.05, ])

n_stage3_total <- n_stage3_up + n_stage3_down

# Stage 4
n_stage4_up <- nrow(DEG_s4_vs_norm_df[
  DEG_s4_vs_norm_df$log2FoldChange > 1 &
    DEG_s4_vs_norm_df$padj < 0.05, ])

n_stage4_down <- nrow(DEG_s4_vs_norm_df[
  DEG_s4_vs_norm_df$log2FoldChange < -1 &
    DEG_s4_vs_norm_df$padj < 0.05, ])

n_stage4_total <- n_stage4_up + n_stage4_down



deg_counts <- data.frame(
  Stage = c("Stage 1", "Stage 2", "Stage 3"),
  Upregulated = c(12754, 8217, 7442),
  Total = c(15854, 12429, 12066)
)

# Add a label column: "Up / Total"
deg_counts$Label <- paste0(deg_counts$Upregulated, " / ", deg_counts$Total)

# Plot
ggplot(deg_counts, aes(x = Stage, y = Total, fill = Stage)) +
  geom_col(color = "black", width = 0.7) +
  geom_text(aes(label = Label), 
            vjust = -0.5, 
            size = 5) +
  scale_fill_manual(values = c("Stage 1" = "#1f77b4", 
                               "Stage 2" = "#ff7f0e", 
                               "Stage 3" = "#2ca02c", 
                               "Stage 4" = "#d62728")) +
  theme_minimal(base_size = 14) +
  labs(
    title = "DEG Counts in LUAD Stages vs Normal",
    x = "Stage",
    y = "Total DEGs (Up + Down)"
  ) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5)
  )






















plot_gene_expression_across_stages <- function(dds_object, col_data, gene_symbol, 
                                               include_stages = c("normal", "stage1", "stage2", "stage3")) {
  
  # Get normalized counts
  normalized_counts <- counts(dds_object, normalized = TRUE)
  
  # Map gene symbol to Ensembl ID
  ensembl_map <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = gene_symbol,
    columns = c("ENSEMBL"),
    keytype = "SYMBOL"
  )
  
  if (nrow(ensembl_map) == 0) {
    stop(paste("Gene symbol", gene_symbol, "not found"))
  }
  
  # Find matching gene ID in the data (handle version suffixes)
  gene_ensembl <- ensembl_map$ENSEMBL[1]
  matching_genes <- rownames(normalized_counts)[grepl(paste0("^", gene_ensembl), rownames(normalized_counts))]
  
  if (length(matching_genes) == 0) {
    stop(paste("Gene", gene_symbol, "not found in expression data"))
  }
  
  # Use the first matching gene
  gene_id <- matching_genes[1]
  gene_expression <- normalized_counts[gene_id, ]
  
  # Create data frame with expression values and stage information
  plot_data <- data.frame(
    Sample = names(gene_expression),
    Expression = as.numeric(gene_expression),
    Stage = col_data[names(gene_expression), "stage_group_detailed"]
  )
  
  # Filter for desired stages
  plot_data <- plot_data[plot_data$Stage %in% include_stages, ]
  
  # Reorder stages
  plot_data$Stage <- factor(plot_data$Stage, levels = include_stages)
  
  # Create the plot
  p <- ggplot(plot_data, aes(x = Stage, y = Expression, fill = Stage)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.6, size = 1.5) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 12),
          axis.text.y = element_text(size = 10),
          plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          legend.position = "none") +
    labs(title = paste("Expression of", gene_symbol, "Across Cancer Stages"),
         x = "Stage",
         y = "Normalized Expression Count") +
    scale_fill_brewer(type = "qual", palette = "Set2") +
    scale_x_discrete(labels = c("normal" = "Normal", "stage1" = "Stage I", 
                                "stage2" = "Stage II", "stage3" = "Stage III"))
  
  return(p)
}

# Alternative function using the count data directly (if you have the raw data)
plot_gene_expression_from_counts <- function(count_data, col_data, gene_symbol,
                                             include_stages = c("normal", "stage1", "stage2", "stage3")) {
  
  # Map gene symbol to Ensembl ID
  ensembl_map <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = gene_symbol,
    columns = c("ENSEMBL"),
    keytype = "SYMBOL"
  )
  
  if (nrow(ensembl_map) == 0) {
    stop(paste("Gene symbol", gene_symbol, "not found"))
  }
  
  # Find matching gene ID in the data
  gene_ensembl <- ensembl_map$ENSEMBL[1]
  matching_genes <- rownames(count_data)[grepl(paste0("^", gene_ensembl), rownames(count_data))]
  
  if (length(matching_genes) == 0) {
    stop(paste("Gene", gene_symbol, "not found in count data"))
  }
  
  # Use the first matching gene
  gene_id <- matching_genes[1]
  gene_counts <- count_data[gene_id, ]
  
  # Create data frame
  plot_data <- data.frame(
    Sample = names(gene_counts),
    Expression = as.numeric(gene_counts),
    Stage = col_data[names(gene_counts), "stage_group_detailed"]
  )
  
  # Filter for desired stages
  plot_data <- plot_data[plot_data$Stage %in% include_stages, ]
  plot_data$Stage <- factor(plot_data$Stage, levels = include_stages)
  
  # Calculate log2(count + 1) for better visualization
  plot_data$log2_Expression <- log2(plot_data$Expression + 1)
  
  # Create the plot
  p <- ggplot(plot_data, aes(x = Stage, y = log2_Expression, fill = Stage)) +
    geom_boxplot(alpha = 0.7) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 12),
          axis.text.y = element_text(size = 10),
          plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          legend.position = "none") +
    labs(title = paste("Expression of", gene_symbol, "Across Cancer Stages"),
         x = "Stage",
         y = "log2(Count + 1)") +
    scale_fill_brewer(type = "qual", palette = "Set2") +
    scale_x_discrete(labels = c("normal" = "Normal", "stage1" = "Stage I", 
                                "stage2" = "Stage II", "stage3" = "Stage III"))
  
  return(p)
}

# Function to create violin plots instead of boxplots
plot_gene_expression_violin <- function(count_data, col_data, gene_symbol,
                                        include_stages = c("normal", "stage1", "stage2", "stage3")) {
  
  # Map gene symbol to Ensembl ID
  ensembl_map <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = gene_symbol,
    columns = c("ENSEMBL"),
    keytype = "SYMBOL"
  )
  
  if (nrow(ensembl_map) == 0) {
    stop(paste("Gene symbol", gene_symbol, "not found"))
  }
  
  # Find matching gene ID in the data
  gene_ensembl <- ensembl_map$ENSEMBL[1]
  matching_genes <- rownames(count_data)[grepl(paste0("^", gene_ensembl), rownames(count_data))]
  
  if (length(matching_genes) == 0) {
    stop(paste("Gene", gene_symbol, "not found in count data"))
  }
  
  # Use the first matching gene
  gene_id <- matching_genes[1]
  gene_counts <- count_data[gene_id, ]
  
  # Create data frame
  plot_data <- data.frame(
    Sample = names(gene_counts),
    Expression = as.numeric(gene_counts),
    Stage = col_data[names(gene_counts), "stage_group_detailed"]
  )
  
  # Filter for desired stages
  plot_data <- plot_data[plot_data$Stage %in% include_stages, ]
  plot_data$Stage <- factor(plot_data$Stage, levels = include_stages)
  
  # Calculate log2(count + 1) for better visualization
  plot_data$log2_Expression <- log2(plot_data$Expression + 1)
  
  # Create violin plot
  p <- ggplot(plot_data, aes(x = Stage, y = log2_Expression, fill = Stage)) +
    geom_violin(alpha = 0.7, trim = FALSE) +
    geom_boxplot(width = 0.1, fill = "white", alpha = 0.8) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 12),
          axis.text.y = element_text(size = 10),
          plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          legend.position = "none") +
    labs(title = paste("Expression Distribution of", gene_symbol, "Across Cancer Stages"),
         x = "Stage",
         y = "log2(Count + 1)") +
    scale_fill_brewer(type = "qual", palette = "Set2") +
    scale_x_discrete(labels = c("normal" = "Normal", "stage1" = "Stage I", 
                                "stage2" = "Stage II", "stage3" = "Stage III"))
  
  return(p)
}

# Function to create a comprehensive expression plot with statistics
plot_gene_expression_with_stats <- function(count_data, col_data, gene_symbol,
                                            include_stages = c("normal", "stage1", "stage2", "stage3")) {
  
  # Map gene symbol to Ensembl ID and get expression data (same as above)
  ensembl_map <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = gene_symbol,
    columns = c("ENSEMBL"),
    keytype = "SYMBOL"
  )
  
  if (nrow(ensembl_map) == 0) {
    stop(paste("Gene symbol", gene_symbol, "not found"))
  }
  
  gene_ensembl <- ensembl_map$ENSEMBL[1]
  matching_genes <- rownames(count_data)[grepl(paste0("^", gene_ensembl), rownames(count_data))]
  
  if (length(matching_genes) == 0) {
    stop(paste("Gene", gene_symbol, "not found in count data"))
  }
  
  gene_id <- matching_genes[1]
  gene_counts <- count_data[gene_id, ]
  
  plot_data <- data.frame(
    Sample = names(gene_counts),
    Expression = as.numeric(gene_counts),
    Stage = col_data[names(gene_counts), "stage_group_detailed"]
  )
  
  plot_data <- plot_data[plot_data$Stage %in% include_stages, ]
  plot_data$Stage <- factor(plot_data$Stage, levels = include_stages)
  plot_data$log2_Expression <- log2(plot_data$Expression + 1)
  
  # Calculate means for each stage
  stage_means <- plot_data %>%
    group_by(Stage) %>%
    summarise(mean_expr = mean(log2_Expression), .groups = 'drop')
  
  # Create the plot with mean values
  p <- ggplot(plot_data, aes(x = Stage, y = log2_Expression, fill = Stage)) +
    geom_boxplot(alpha = 0.7) +
    geom_point(data = stage_means, aes(x = Stage, y = mean_expr), 
               color = "red", size = 3, shape = 18) +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 12),
          axis.text.y = element_text(size = 10),
          plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          legend.position = "none") +
    labs(title = paste("Expression of", gene_symbol, "Across Cancer Stages"),
         subtitle = "Red diamonds show mean expression",
         x = "Stage",
         y = "log2(Count + 1)") +
    scale_fill_brewer(type = "qual", palette = "Set2") +
    scale_x_discrete(labels = c("normal" = "Normal", "stage1" = "Stage I", 
                                "stage2" = "Stage II", "stage3" = "Stage III"))
  
  return(p)
}



plot_gene_expression_from_counts(count_data_copy, col_data_copy, "MMP11")

plot_gene_expression_violin(count_data_copy, col_data_copy, "MMP11")


plot_gene_expression_with_stats(count_data_copy, col_data_copy, "MMP11")



plot_gene_expression_from_counts(count_data_copy, col_data_copy, "MAGEA12")

plot_gene_expression_violin(count_data_copy, col_data_copy, "MAGEA12")


plot_gene_expression_with_stats(count_data_copy, col_data_copy, "MAGEA12")




plot_gene_expression_from_counts(count_data_copy, col_data_copy, "CSAG3")

plot_gene_expression_violin(count_data_copy, col_data_copy, "CSAG3")


plot_gene_expression_with_stats(count_data_copy, col_data_copy, "CSAG3")





plot_mean_expression_bar <- function(count_data, col_data, gene_symbol, include_stages = c("stage1", "stage2", "stage3")) {
  ensembl_map <- AnnotationDbi::select(
    org.Hs.eg.db, keys = gene_symbol,
    columns = c("ENSEMBL"), keytype = "SYMBOL"
  )
  
  gene_ensembl <- ensembl_map$ENSEMBL[1]
  matching_genes <- rownames(count_data)[grepl(paste0("^", gene_ensembl), rownames(count_data))]
  if (length(matching_genes) == 0) stop(paste("Gene", gene_symbol, "not found in count data"))
  
  gene_counts <- count_data[matching_genes[1], ]
  plot_data <- data.frame(
    Sample = names(gene_counts),
    Expression = as.numeric(gene_counts),
    Stage = col_data[names(gene_counts), "stage_group_detailed"]
  )
  plot_data <- plot_data[plot_data$Stage %in% include_stages, ]
  plot_data$Stage <- factor(plot_data$Stage, levels = include_stages)
  plot_data$log2_Expression <- log2(plot_data$Expression + 1)
  
  plot_summary <- plot_data %>%
    group_by(Stage) %>%
    summarise(
      Mean = mean(log2_Expression),
      SD = sd(log2_Expression),
      SEM = SD / sqrt(n())
    )
  
  ggplot(plot_summary, aes(x = Stage, y = Mean, fill = Stage)) +
    geom_col(color = "black", width = 0.6) +
    geom_errorbar(aes(ymin = Mean - SEM, ymax = Mean + SEM), width = 0.2) +
    labs(title = paste("Mean Expression of", gene_symbol),
         y = "log2(Expression + 1)", x = "Stage") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold")) +
    scale_fill_brewer(type = "qual", palette = "Set2")
}













data <- "Pathway,Total,Expected,Hits,P.Value,FDR
Chromatin organization,637,75.3,227,2.29e-58,1.87e-55
Chromatin modification,512,60.6,189,4.78e-51,1.96e-48
Chromosome organization,878,104,260,3.84e-49,1.05e-46
Covalent chromatin modification,320,37.8,131,4.97e-41,1.02e-38
Histone modification,312,36.9,127,1.77e-39,2.9e-37
Negative regulation of metabolic process,1820,216,398,2.53e-39,3.45e-37
Negative regulation of cellular metabolic process,1660,197,367,7.01e-37,8.21e-35
Regulation of transcription from RNA polymerase II promoter,1610,190,355,1.19e-35,1.22e-33
Positive regulation of RNA metabolic process,1330,158,308,1.93e-34,1.76e-32
Transcription from RNA polymerase II promoter,1930,228,401,2.24e-34,1.84e-32
Positive regulation of transcription from RNA polymerase II promoter,800,94.6,216,6.98e-34,5.2e-32
Positive regulation of transcription, DNA_dependent,1260,149,294,1.01e-33,6.34e-32
Positive regulation of transcription, DNA_dependent,1260,149,294,1.01e-33,6.34e-32
Negative regulation of transcription, DNA_dependent,987,117,248,1.77e-33,9.68e-32
Negative regulation of transcription, DNA_dependent,987,117,248,1.77e-33,9.68e-32
Positive regulation of nucleobase_containing compound metabolic process,1490,176,329,7.93e-33,4.06e-31
Negative regulation of RNA metabolic process,1020,121,252,1.82e-32,8.8e-31
Positive regulation of cellular metabolic process,2530,299,478,7.32e-31,3.34e-29
Negative regulation of nucleobase_containing compound metabolic process,1130,134,266,7.84e-31,3.38e-29
Positive regulation of metabolic process,2690,318,497,1.51e-29,6.18e-28
Negative regulation of transcription from RNA polymerase II promoter,552,65.3,161,2.56e-29,1e-27
Negative regulation of biosynthetic process,1240,147,278,1.84e-28,6.86e-27
Negative regulation of cellular biosynthetic process,1220,145,274,3.67e-28,1.31e-26
Interaction with host,426,50.4,132,6.83e-27,2.33e-25
Viral reproductive process,597,70.6,160,1.03e-24,3.39e-23
Regulation of cell cycle,886,105,201,3.53e-21,1.11e-19
Negative regulation of apoptotic process,679,80.3,165,1.33e-20,3.89e-19
Negative regulation of apoptotic process,679,80.3,165,1.33e-20,3.89e-19
Regulation of transcription, DNA_dependent,3770,446,606,4.07e-20,1.08e-18
Regulation of transcription, DNA_dependent,3770,446,606,4.07e-20,1.08e-18
Regulation of transcription, DNA_dependent,3770,446,606,4.07e-20,1.08e-18
Regulation of RNA metabolic process,3900,462,622,7.21e-20,1.85e-18
Negative regulation of programmed cell death,691,81.7,165,8.81e-20,2.19e-18
Transcription initiation from RNA polymerase II promoter,219,25.9,77,1.02e-19,2.47e-18
Regulation of apoptotic process,1540,182,295,3.72e-19,8.71e-18
DNA_dependent transcription, initiation,257,30.4,84,4.3e-19,9.8e-18
Regulation of programmed cell death,1550,184,297,5.73e-19,1.27e-17
Regulation of gene expression,4480,530,691,8.59e-19,1.85e-17
Viral reproduction,803,95,180,1.99e-18,4.19e-17
Protein catabolic process,644,76.2,152,8.81e-18,1.81e-16
Negative regulation of catalytic activity,568,67.2,139,9.47e-18,1.89e-16
Cellular protein catabolic process,518,61.3,130,1.3e-17,2.53e-16
Intracellular receptor mediated signaling pathway,270,31.9,84,1.32e-17,2.53e-16
Organelle organization,2820,333,468,1.74e-17,3.25e-16
Cell cycle arrest,428,50.6,113,3.65e-17,6.66e-16
Negative regulation of protein metabolic process,540,63.9,132,7.37e-17,1.31e-15
Regulation of cellular protein metabolic process,1560,184,289,1.52e-16,2.65e-15
Negative regulation of cell cycle,520,61.5,127,3.17e-16,5.42e-15
Negative regulation of cellular protein metabolic process,463,54.8,117,3.46e-16,5.79e-15
Regulation of protein metabolic process,1820,216,325,5.69e-16,9.33e-15
Reproductive process,1740,206,313,7.65e-16,1.23e-14
Chromatin assembly or disassembly,152,18,56,1.01e-15,1.59e-14
Regulation of nucleobase_containing compound metabolic process,4540,537,680,2.74e-15,4.25e-14
Response to endogenous stimulus,1360,161,256,2.86e-15,4.35e-14
G1/S transition of mitotic cell cycle,209,24.7,67,5.13e-15,7.65e-14
Regulation of chromosome organization,122,14.4,48,5.88e-15,8.61e-14
Mitotic cell cycle checkpoint,149,17.6,54,7.37e-15,1.06e-13
Interphase,443,52.4,110,1.02e-14,1.44e-13
Regulation of protein modification process,1250,148,236,1.82e-14,2.53e-13
Negative regulation of cellular process,4110,486,621,1.95e-14,2.66e-13
Protein modification by small protein conjugation,713,84.3,154,2.14e-14,2.88e-13
Reproduction,1860,219,322,3.13e-14,4.13e-13
Macromolecular complex assembly,1120,133,216,4.22e-14,5.49e-13
Interphase of mitotic cell cycle,435,51.5,107,4.66e-14,5.97e-13
Peptidyl_amino acid modification,739,87.4,157,5.13e-14,6.47e-13
Regulation of mitotic cell cycle,351,41.5,92,5.52e-14,6.86e-13
Positive regulation of cellular protein metabolic process,968,114,192,7.28e-14,8.91e-13
Response to hormone stimulus,751,88.8,158,1.01e-13,1.21e-12
Cell cycle checkpoint,281,33.2,78,1.9e-13,2.26e-12
Gland development,303,35.8,82,2.07e-13,2.42e-12
Cell proliferation,1900,225,325,2.17e-13,2.5e-12
Cellular response to stress,1620,192,286,2.3e-13,2.62e-12
Apoptotic process,2130,252,355,3.75e-13,4.15e-12
Apoptotic process,2130,252,355,3.75e-13,4.15e-12
Negative regulation of biological process,4590,543,675,3.8e-13,4.16e-12
Regulation of cell proliferation,1430,169,257,3.95e-13,4.26e-12
Regulation of molecular function,2250,266,371,4.12e-13,4.39e-12
Macromolecule modification,3430,406,527,4.52e-13,4.75e-12
Programmed cell death,2160,255,358,5.23e-13,5.43e-12
Protein modification process,3290,389,508,7.3e-13,7.48e-12
Response to steroid hormone stimulus,267,31.6,74,8.68e-13,8.79e-12
Protein ubiquitination,658,77.8,140,1.19e-12,1.19e-11
DNA packaging,172,20.3,55,1.61e-12,1.59e-11
Positive regulation of protein metabolic process,1080,128,204,2.11e-12,2.06e-11
Cell cycle,1860,220,314,2.81e-12,2.71e-11
Regulation of catalytic activity,1730,205,296,3.21e-12,3.06e-11
Response to organic substance,2500,296,400,3.73e-12,3.51e-11
Cellular macromolecule catabolic process,849,100,168,3.87e-12,3.61e-11
Multi_organism process,1710,202,292,4.19e-12,3.86e-11
Embryo development,1080,128,203,4.25e-12,3.88e-11
Chromatin assembly,128,15.1,45,4.42e-12,3.98e-11
Aging,197,23.3,59,5.59e-12,4.98e-11
Protein_DNA complex assembly,143,16.9,48,5.93e-12,5.23e-11
Positive regulation of protein modification process,867,103,170,6.3e-12,5.48e-11
Chromatin remodeling,111,13.1,41,6.35e-12,5.48e-11
Protein polyubiquitination,177,20.9,54,2.01e-11,1.72e-10
S phase,153,18.1,49,2.48e-11,2.09e-10
Response to abiotic stimulus,876,104,169,2.89e-11,2.42e-10
DNA damage response, signal transduction by p53 class mediator,117,13.8,41,4.43e-11,3.67e-10
Intracellular steroid hormone receptor signaling pathway,113,13.4,40,5.33e-11,4.37e-10
Regulation of cellular metabolic process,6120,724,847,8.93e-11,7.25e-10
Signal transduction in response to DNA damage,129,15.3,43,9.64e-11,7.75e-10
S phase of mitotic cell cycle,144,17,46,1.11e-10,8.82e-10
Mitotic cell cycle,968,114,180,1.48e-10,1.17e-09
Nucleosome assembly,112,13.2,39,1.63e-10,1.28e-09
Macromolecule catabolic process,1070,127,194,2.68e-10,2.05e-09
Macromolecule catabolic process,1070,127,194,2.68e-10,2.05e-09
Cellular component assembly,1790,212,294,3.74e-10,2.84e-09
Regulation of organelle organization,589,69.7,121,4.53e-10,3.41e-09
Response to drug,344,40.7,81,5.89e-10,4.39e-09
Response to DNA damage stimulus,862,102,162,6.03e-10,4.45e-09
Positive regulation of developmental process,817,96.6,155,7.29e-10,5.34e-09
Embryonic morphogenesis,581,68.7,119,7.7e-10,5.58e-09
Cell fate commitment,254,30,65,8.48e-10,6.1e-09
Positive regulation of cell cycle,113,13.4,38,8.83e-10,6.3e-09
Regulation of binding,189,22.4,53,9.57e-10,6.77e-09
Cell cycle process,1420,167,240,1.17e-09,8.2e-09
Positive regulation of sequence_specific DNA binding transcription factor activity,198,23.4,54,2e-09,1.39e-08
Positive regulation of cell differentiation,571,67.5,116,2.1e-09,1.45e-08
Positive regulation of cellular process,4780,565,674,2.13e-09,1.46e-08"

# Read the data into a data frame
df <- read.csv(text = data, stringsAsFactors = FALSE)

# Remove duplicate entries
df <- unique(df)

# Sort the data by FDR in ascending order and select the top 20 pathways
df_sorted <- df %>%
  arrange(FDR) %>%
  head(20)

# Create the plot
# Use reorder to sort the pathways by -log10(FDR) for plotting
ggplot(df_sorted, aes(x = -log10(FDR), y = reorder(Pathway, -log10(FDR)))) +
  geom_bar(stat = "identity", fill = "steelblue") +
  labs(x = "-log10(FDR)", y = "Pathway", title = "Top 20 Pathways by FDR") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10)) # Adjust font size for readability

# Save the plot
ggsave("pathway_fdr_plot.png", width = 10, height = 8, dpi = 300)
