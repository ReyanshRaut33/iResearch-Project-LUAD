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
top_gene <- rownames(DEG_s1_vs_s4_df[order(DEG_s2_3_4_vs_s1_df$baseMean), ])[5]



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




genes_of_interest <- c("KRT81", "WNT16")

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

plot_pca_stage <- function(pca_df, percentVar, include_stage1 = TRUE, include_normal = FALSE, include_stage2 = TRUE, include_stage3 = TRUE, include_stage4 = TRUE) {
  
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

plot_pca_stage(pca_df, percentVar, include_stage1 = TRUE, include_normal = TRUE, include_stage2 = TRUE, include_stage3 = TRUE, include_stage4 = TRUE)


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
  DEG_s4_vs_norm_df$log2FoldChange > 1 & DEG_s4_vs_norm_df$padj < 0.05,]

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
dds_stage2 <- dds_stage2[rowSums(counts(dds_stage2)) > 10, ]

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
  padj < 0.05 & abs(log2FoldChange) > 1
)

# Extract upregulated genes (log2FC > 1)
upregulated_df_s2_vs_norm <- DEGs_stage2_vs_normal[DEGs_stage2_vs_normal$log2FoldChange > 1, ]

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
  padj < 0.05 & abs(log2FoldChange) > 1
)

# Get upregulated genes (log2FC > 1)
upregulated_df_s3_vs_norm <- DEGs_stage3_vs_normal[DEGs_stage3_vs_normal$log2FoldChange > 1, ]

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
export_symbols_with_stats(DEG_s1_vs_norm_df[DEG_s1_vs_norm_df$padj < 0.05 & abs(DEG_s1_vs_norm_df$log2FoldChange) > 1, ],
                          "/Users/rauts/TCGA LUAD/all_DEGs_stage1_vs_normal_stats.csv")

# Stage 2
export_symbols_with_stats(upregulated_df_s2_vs_norm, "/Users/rauts/TCGA LUAD/upregulated_genes_stage2_vs_normal_stats.csv")
export_symbols_with_stats(DEGs_stage2_vs_normal, "/Users/rauts/TCGA LUAD/all_DEGs_stage2_vs_normal_stats.csv")

# Stage 3
export_symbols_with_stats(upregulated_df_s3_vs_norm, "/Users/rauts/TCGA LUAD/upregulated_genes_stage3_vs_normal_stats.csv")
export_symbols_with_stats(DEGs_stage3_vs_normal, "/Users/rauts/TCGA LUAD/all_DEGs_stage3_vs_normal_stats.csv")

# Stage 4
export_symbols_with_stats(upregulated_df_s4_vs_norm, "/Users/rauts/TCGA LUAD/upregulated_genes_stage4_vs_normal_stats.csv")
export_symbols_with_stats(DEG_s4_vs_norm_df[DEG_s4_vs_norm_df$padj < 0.05 & abs(DEG_s4_vs_norm_df$log2FoldChange) > 1, ],
                          "/Users/rauts/TCGA LUAD/all_DEGs_stage4_vs_normal_stats.csv")






library(TCGAbiolinks)
library(SummarizedExperiment)
library(DESeq2)
library(dplyr)

query <- GDCquery(
  project = "TCGA-LUAD",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

GDCdownload(query)
se <- GDCprepare(query)

tcga_counts <- assay(se, "unstranded")


tcga_meta <- as.data.frame(colData(se))

# Add a new 'stage_group' column
tcga_meta$stage_group <- NA_character_

# Assign 'normal' to normal samples
tcga_meta$stage_group[tcga_meta$sample_type == "Solid Tissue Normal"] <- "normal"

# For tumor samples, parse 'ajcc_pathologic_stage'
library(stringr)

tcga_meta$stage_group[grepl("^Stage I", tcga_meta$ajcc_pathologic_stage)] <- "stage1"
tcga_meta$stage_group[grepl("^Stage II", tcga_meta$ajcc_pathologic_stage)] <- "stage2"
tcga_meta$stage_group[grepl("^Stage III", tcga_meta$ajcc_pathologic_stage)] <- "stage3"
tcga_meta$stage_group[grepl("^Stage IV", tcga_meta$ajcc_pathologic_stage)] <- "stage4"

# Check counts per group
table(tcga_meta$stage_group, useNA = "ifany")


# Filter out samples with NA in stage_group
tcga_meta_clean <- tcga_meta[!is.na(tcga_meta$stage_group), ]

# Check counts after filtering
table(tcga_meta_clean$stage_group)


# Samples with valid stage group
valid_samples <- rownames(tcga_meta_clean)

# Subset expression matrix columns to match valid samples
exprSet_sub <- exprSet[, colnames(exprSet) %in% valid_samples]

# Check dimensions
dim(exprSet_sub)

# Extract stage labels in the same order as exprSet_sub columns
stage_labels <- tcga_meta_clean[colnames(exprSet_sub), "stage_group"]

# Check distribution again
table(stage_labels)


# 1a) Normalize expression data (variance stabilizing transformation)
vsd <- vst(dds, blind = FALSE)
expr_mat_tcga <- assay(vsd)

# Transpose: samples as rows, genes as columns
expr_mat_tcga <- t(expr_mat_tcga)

# 1b) Extract stage labels from colData (assuming you have 'stage_group' factor)
sample_meta_tcga <- as.data.frame(colData(dds))
sample_meta_tcga$sample_id <- rownames(sample_meta_tcga)
colnames(sample_meta_tcga)



labels_tcga <- sample_meta_tcga[, c("sample_id", "stage_group_detailed")]
colnames(labels_tcga) <- c("sample_id", "stage_group")

write.csv(expr_mat_tcga, "7-19-TCGA_LUAD_expression.csv", row.names = TRUE)
write.csv(labels_tcga, "7-19-TCGA_LUAD_sample_labels.csv", row.names = FALSE)





# URL of the supplementary expression data file
suppl_url <- "ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166720/suppl/GSE166720_NIHAD_FPKM_normalized.txt.gz"

# Read expression data from the supplementary file
expr_data <- data.table::fread(suppl_url)

# Quick check
head(expr_data)
dim(expr_data)

# Convert to matrix, assuming first column is gene IDs
expr_matrix <- as.matrix(expr_data[, -1, with=FALSE])








library(hgu133plus2.db)
library(dplyr)
library(tidyr)

# Your original expression matrix (samples × probes)
# expr_matrix_t: rows = samples, columns = probes like '1007_s_at'

# Step 1: Map probe IDs to Ensembl gene IDs with suffix
probe_to_ensembl <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = colnames(expr_matrix_t),
  columns = c("ENSEMBL"),
  keytype = "PROBEID"
)

# Extract suffix from probe IDs (e.g. '_s_at', '_x_at', etc.)
probe_to_ensembl$suffix <- sub("^[0-9]+(_.*)$", "\\1", probe_to_ensembl$PROBEID)

# Combine Ensembl ID and suffix, fallback to probe ID if no mapping
probe_to_ensembl$ensembl_with_suffix <- ifelse(
  is.na(probe_to_ensembl$ENSEMBL),
  probe_to_ensembl$PROBEID,
  paste0(probe_to_ensembl$ENSEMBL, probe_to_ensembl$suffix)
)

# Create mapping vector from probe to new gene name
probe_map <- setNames(probe_to_ensembl$ensembl_with_suffix, probe_to_ensembl$PROBEID)

# Filter probe_map to probes actually in expression matrix
probe_map <- probe_map[colnames(expr_matrix_t)]

# Rename columns of expression matrix
colnames(expr_matrix_t) <- probe_map

# Step 2: Aggregate probes mapping to the same gene by mean expression
expr_df <- as.data.frame(expr_matrix_t)
expr_df$sample_id <- rownames(expr_df)

expr_long <- expr_df %>%
  pivot_longer(-sample_id, names_to = "gene", values_to = "expression")

expr_agg <- expr_long %>%
  group_by(sample_id, gene) %>%
  summarise(expression = mean(expression, na.rm = TRUE), .groups = "drop")

expr_wide <- expr_agg %>%
  pivot_wider(names_from = gene, values_from = expression)

# Convert back to matrix and set rownames
expr_final <- as.data.frame(expr_wide)
rownames(expr_final) <- expr_final$sample_id
expr_final$sample_id <- NULL

# Step 3: Normalize expression by log2(x + 1)
expr_final_norm <- log2(expr_final + 1)

# View dimensions and first few entries to verify
cat("Final normalized expression matrix dimensions (samples × genes):\n")
print(dim(expr_final_norm))

cat("Preview (first 5 samples and 5 genes):\n")
print(expr_final_norm[1:5, 1:5])

rownames(expr_matrix) <- expr_data[[1]]

# Check dimensions and top-left corner of matrix
dim(expr_matrix)
expr_matrix[1:5,1:5]

# Get phenotype data (sample metadata) from GEO ExpressionSet
pheno <- Biobase::pData(gse[[1]])
head(pheno)

# Extract stage info from phenotype columns (for example: 't.stage:ch1')
stage_info <- pheno$`t.stage:ch1`
sample_ids <- rownames(pheno)

# Prepare a dataframe for sample labels
sample_stage_df <- data.frame(sample_id = sample_ids, stage = stage_info, stringsAsFactors = FALSE)
head(sample_stage_df)



sample_stage_df <- data.frame(
  sample_id = pheno$title,
  stage = pheno$`t.stage:ch1`,
  stringsAsFactors = FALSE
)

expr_matrix <- expr_matrix[, sample_stage_df$sample_id, drop=FALSE]

write.csv(expr_matrix, file="GSE166720_expression.csv", quote=FALSE)
write.csv(sample_stage_df, file="GSE166720_sample_stages.csv", row.names=FALSE)

expr_matrix_t <- t(expr_matrix)  # now samples × genes
rownames(expr_matrix_t) <- colnames(expr_matrix)
min_pos <- min(expr_matrix_t[expr_matrix_t > 0], na.rm = TRUE)
expr_matrix_t[expr_matrix_t == 0] <- min_pos / 2

expr_df <- data.frame(sample_id = rownames(expr_matrix_t), expr_matrix_t, check.names = FALSE)
sample_stage_df <- data.frame(
  sample_id = pheno$title,
  stage = pheno$`t.stage:ch1`,
  stringsAsFactors = FALSE
)

write.csv(expr_df, file = "GSE166720_expression_samples_rows.csv", row.names = FALSE, quote = FALSE)
write.csv(sample_stage_df, file = "GSE166720_sample_stages.csv", row.names = FALSE, quote = FALSE)



# Convert raw labels to DataFrame
geo_labels_raw <- read.table(header = TRUE, text = '
sample_id	stage
NIHAD1	T1A
NIHAD10	T1A
NIHAD11	T1A
NIHAD14	T1A
NIHAD15	T1A
NIHAD18	T1A
NIHAD20	T1A
NIHAD21	T1A
NIHAD25	T1A
NIHAD28	T1A
NIHAD29	T2A
NIHAD30	T1A
NIHAD31	T1A
NIHAD32	T1B
NIHAD35	T1A
NIHAD36	T1A
NIHAD37	T1A
NIHAD38	T1A
NIHAD4	T1A
NIHAD40	T1A
NIHAD44	T1B
NIHAD45	T1A
NIHAD47	T1A
NIHAD48	T1A
NIHAD49	T1A
NIHAD50	T2A
NIHAD51	T1B
NIHAD52	T1A
NIHAD53	T1A
NIHAD58	T1B
NIHAD61	T1B
NIHAD62	T1B
NIHAD63	NA
NIHAD64	T1B
NIHAD66	T1B
NIHAD67	T1B
NIHAD68	T1B
NIHAD69	T1B
NIHAD70	T2A
NIHAD71	T1B
NIHAD73	T1A
NIHAD74	T2A
NIHAD75	T1A
NIHAD77	T1B
NIHAD8	T1A
NIHAD80	T1A
NIHAD81	T1B
NIHAD82	T1A
NIHAD83	T1B
NIHAD85	T2A
NIHAD87	T1A
NIHAD88	T1A
NIHAD9	T1A
')

# Map TNM stages to simplified stage labels
geo_labels_raw$stage_group <- NA
geo_labels_raw$stage_group[geo_labels_raw$stage %in% c("T1A", "T1B")] <- "stage1"
geo_labels_raw$stage_group[geo_labels_raw$stage %in% c("T2A")] <- "stage2"

# Drop NA stage_group
geo_labels <- geo_labels_raw[!is.na(geo_labels_raw$stage_group), ]

# Subset expression matrix to matching samples
matching_samples <- intersect(rownames(expr_matrix_t), geo_labels$sample_id)
expr_matrix_geo166720_clean <- expr_matrix_t[matching_samples, ]
geo_labels_clean <- geo_labels[geo_labels$sample_id %in% matching_samples, ]

# Save to CSV
write.csv(expr_matrix_geo166720_clean, "geo_GSE166720_expression.csv", row.names = TRUE)
write.csv(geo_labels_clean[, c("sample_id", "stage_group")], "geo_GSE166720_labels.csv", row.names = FALSE)

# Step 1: Load expression matrix
expr <- read.csv("geo_GSE166720_expression.csv", row.names = 1, check.names = FALSE)

# Step 2: Get gene symbols from column names
gene_symbols <- colnames(expr)

# Step 3: Map symbols to Ensembl IDs
gene_mapping <- AnnotationDbi::select(org.Hs.eg.db,
                                      keys = gene_symbols,
                                      columns = c("ENSEMBL", "SYMBOL"),
                                      keytype = "SYMBOL")

# Step 4: Remove duplicates and NA Ensembl IDs
gene_mapping <- gene_mapping[!is.na(gene_mapping$ENSEMBL), ]
gene_mapping <- gene_mapping[!duplicated(gene_mapping$SYMBOL), ]

# Step 5: Subset the expression matrix to genes that were mapped
common_genes <- intersect(gene_symbols, gene_mapping$SYMBOL)
expr_mapped <- expr[, common_genes]

# Step 6: Replace gene symbols with Ensembl IDs
symbol_to_ensembl <- setNames(gene_mapping$ENSEMBL, gene_mapping$SYMBOL)
colnames(expr_mapped) <- symbol_to_ensembl[colnames(expr_mapped)]

# Step 7: Save the updated expression matrix
write.csv(expr_mapped, "7-19_geo_GSE166720_expression_ensembl.csv", row.names = TRUE)
write.csv(geo_labels_clean[, c("sample_id", "stage_group")], "7-19_geo_GSE166720_labels.csv", row.names = FALSE)

# Load necessary libraries
library(biomaRt)
library(tibble)

# Load expression matrix with gene symbols
expr <- read.csv("geo_GSE166720_expression.csv", row.names = 1, check.names = FALSE)
gene_symbols <- colnames(expr)

# Use biomaRt to map gene symbols to Ensembl IDs with version suffixes
mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Get mapping with Ensembl IDs that include version suffixes
gene_map <- getBM(attributes = c("external_gene_name", "ensembl_gene_id_version"),
                  filters = "external_gene_name",
                  values = gene_symbols,
                  mart = mart)

# Clean mapping: remove duplicates
gene_map <- gene_map[!duplicated(gene_map$external_gene_name), ]

# Subset expression matrix to matched genes
common_genes <- intersect(colnames(expr), gene_map$external_gene_name)
expr_mapped <- expr[, common_genes]

# Replace gene symbols with Ensembl IDs with suffix
symbol_to_ensembl <- setNames(gene_map$ensembl_gene_id_version, gene_map$external_gene_name)
colnames(expr_mapped) <- symbol_to_ensembl[colnames(expr_mapped)]

# Save the result
write.csv(expr_mapped, "7-19_new_geo_GSE166720_expression_ensembl.csv", row.names = TRUE)





# 1. Extract the relevant columns from the pheno data
sample_stage_df <- data.frame(
  sample_id = pheno$title,  # This matches the expression matrix rownames
  geo_accession = rownames(pheno),
  stage_raw = pheno$`pathological stage:ch1`,
  stringsAsFactors = FALSE
)

# 2. Optional: clean up the stage labels (remove 'stage ' prefix if present)
sample_stage_df$stage <- toupper(gsub("^stage\\s*", "", sample_stage_df$stage_raw))

# 3. Check result
head(sample_stage_df)
table(sample_stage_df$stage)


# 4. Subset sample_stage_df to those present in the expression matrix
sample_stage_df_sub <- sample_stage_df[sample_stage_df$sample_id %in% rownames(expr_matrix_t), ]

# 5. Match and reorder expression matrix to this subset
expr_matrix_t_sub <- expr_matrix_t[sample_stage_df_sub$sample_id, , drop = FALSE]

# 6. Confirm alignment
stopifnot(all(rownames(expr_matrix_t_sub) == sample_stage_df_sub$sample_id))


cat("Expression matrix dimensions:", dim(expr_matrix_t_sub), "\n")
cat("Sample metadata dimensions:", dim(sample_stage_df_sub), "\n")
table(sample_stage_df_sub$stage)




# 1. Normalize stage labels
sample_stage_df_sub$stage_grouped <- dplyr::case_when(
  sample_stage_df_sub$stage %in% c("IA", "IB") ~ "stage1",
  sample_stage_df_sub$stage == "II" ~ "stage2",
  TRUE ~ NA_character_
)

# 2. Check distribution
table(sample_stage_df_sub$stage_grouped)

# 3. Export expression matrix (samples as rows, genes as columns)
write.csv(expr_matrix_t_sub, file = "GSE31210_expression.csv", quote = FALSE)

# 4. Export stage labels CSV with sample_id and grouped stage
write.csv(sample_stage_df_sub[, c("sample_id", "stage_grouped")],
          file = "GSE31210_stage_labels.csv", row.names = FALSE, quote = FALSE)







library(hgu133plus2.db)
library(dplyr)
library(tidyr)

# Your original expression matrix (samples × probes)
# expr_matrix_t: rows = samples, columns = probes like '1007_s_at'

# Step 1: Map probe IDs to Ensembl gene IDs with suffix
probe_to_ensembl <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = colnames(expr_matrix_t),
  columns = c("ENSEMBL"),
  keytype = "PROBEID"
)

# Extract suffix from probe IDs (e.g. '_s_at', '_x_at', etc.)
probe_to_ensembl$suffix <- sub("^[0-9]+(_.*)$", "\\1", probe_to_ensembl$PROBEID)

# Combine Ensembl ID and suffix, fallback to probe ID if no mapping
probe_to_ensembl$ensembl_with_suffix <- ifelse(
  is.na(probe_to_ensembl$ENSEMBL),
  probe_to_ensembl$PROBEID,
  paste0(probe_to_ensembl$ENSEMBL, probe_to_ensembl$suffix)
)

# Create mapping vector from probe to new gene name
probe_map <- setNames(probe_to_ensembl$ensembl_with_suffix, probe_to_ensembl$PROBEID)

# Filter probe_map to probes actually in expression matrix
probe_map <- probe_map[colnames(expr_matrix_t)]

# Rename columns of expression matrix
colnames(expr_matrix_t) <- probe_map

# Step 2: Aggregate probes mapping to the same gene by mean expression
expr_df <- as.data.frame(expr_matrix_t)
expr_df$sample_id <- rownames(expr_df)

expr_long <- expr_df %>%
  pivot_longer(-sample_id, names_to = "gene", values_to = "expression")

expr_agg <- expr_long %>%
  group_by(sample_id, gene) %>%
  summarise(expression = mean(expression, na.rm = TRUE), .groups = "drop")

expr_wide <- expr_agg %>%
  pivot_wider(names_from = gene, values_from = expression)

# Convert back to matrix and set rownames
expr_final <- as.data.frame(expr_wide)
rownames(expr_final) <- expr_final$sample_id
expr_final$sample_id <- NULL

# Step 3: Normalize expression by log2(x + 1)
expr_final_norm <- log2(expr_final + 1)

# View dimensions and first few entries to verify
cat("Final normalized expression matrix dimensions (samples × genes):\n")
print(dim(expr_final_norm))

cat("Preview (first 5 samples and 5 genes):\n")
print(expr_final_norm[1:5, 1:5])

library(hgu133plus2.db)  # for GPL570 platform
library(AnnotationDbi)

# 2. Use probe IDs from your matrix
probe_ids <- colnames(expr_final_norm)

# 3. Map probe IDs to Ensembl IDs
probe_to_ensembl <- AnnotationDbi::select(hgu133plus2.db,
                                          keys = probe_ids,
                                          keytype = "PROBEID",
                                          columns = "ENSEMBL")

# 4. Remove rows with missing mappings
probe_to_ensembl <- na.omit(probe_to_ensembl)

# 5. Keep only probes that exist in your expression matrix
probe_to_ensembl <- probe_to_ensembl[probe_to_ensembl$PROBEID %in% colnames(expr_final_norm), ]

# 6. Subset and reorder expr_final_norm columns to match probe_to_ensembl$PROBEID
expr_filtered <- expr_final_norm[, probe_to_ensembl$PROBEID]

# 7. Rename columns to Ensembl IDs
colnames(expr_filtered) <- probe_to_ensembl$ENSEMBL

# 8. Aggregate duplicate Ensembl IDs (e.g. multiple probes map to same gene)
#    Transpose first to aggregate genes by column
expr_filtered_t <- t(expr_filtered)
expr_collapsed <- aggregate(expr_filtered_t, 
                            by = list(EnsemblID = rownames(expr_filtered_t)), 
                            FUN = mean)

# 9. Final cleanup: set Ensembl ID as rownames, remove first column
rownames(expr_collapsed) <- expr_collapsed$EnsemblID
expr_collapsed$EnsemblID <- NULL

# 10. Transpose back: samples as rows, Ensembl genes as columns
expr_final_ensembl <- t(expr_collapsed)

# 11. View result
print(expr_final_ensembl[1:5, 1:5])














library(dplyr)
library(biomaRt)

probe2symbol <- gpl_table %>%
  dplyr::select(PROBEID = ID, GENE_SYMBOL = `Gene symbol`) %>%
  filter(GENE_SYMBOL != "") %>%
  distinct()

# Check how many probes have gene symbols
cat("Number of probes with gene symbols:", nrow(probe2symbol), "\n")

# 2. Use biomaRt to map gene symbols to Ensembl IDs
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Remove any extra spaces and convert gene symbols to uppercase (optional)
probe2symbol$GENE_SYMBOL <- toupper(probe2symbol$GENE_SYMBOL)

# Query biomaRt for Ensembl IDs
symbol_list <- unique(probe2symbol$GENE_SYMBOL)
mapping <- getBM(
  attributes = c("hgnc_symbol", "ensembl_gene_id"),
  filters = "hgnc_symbol",
  values = symbol_list,
  mart = ensembl
)

# 3. Join your probe2symbol with mapping to get probe->gene symbol->ensembl
probe2ensembl <- left_join(probe2symbol, mapping,
                           by = c("GENE_SYMBOL" = "hgnc_symbol"))

# 4. Check missing Ensembl
cat("Probes without Ensembl mapping:", sum(is.na(probe2ensembl$ensembl_gene_id)), "\n")

# 5. Now subset your expression matrix to probes that have Ensembl IDs
valid_probes <- probe2ensembl$PROBEID[!is.na(probe2ensembl$ensembl_gene_id)]
expr_subset <- expr_final_norm[, colnames(expr_final_norm) %in% valid_probes]

# 6. Rename columns of expression to Ensembl IDs
ensembl_ids <- probe2ensembl$ensembl_gene_id[match(colnames(expr_subset), probe2ensembl$PROBEID)]
colnames(expr_subset) <- ensembl_ids

# 7. Collapse duplicate Ensembl IDs by row mean
expr_final_ensembl <- aggregate(expr_subset, by=list(rownames(expr_subset)), FUN=mean)
rownames(expr_final_ensembl) <- expr_final_ensembl$Group.1
expr_final_ensembl$Group.1 <- NULL

# 8. Final expression matrix with samples as rows, Ensembl IDs as columns
print(dim(expr_final_ensembl))
print(head(expr_final_ensembl[, 1:5]))






# --- Step 1: Load each expression file ---

# Assuming these are CSV files. Adjust read.csv arguments as needed
# (e.g., check.names=FALSE if your gene IDs have characters R would convert)

# Dataset 1: TCGA LUAD (Lung Adenocarcinoma)
# Assuming it's already at Ensembl gene level
tcga_luad_expr <- read.csv("7-19-TCGA_LUAD_expression.csv", row.names = 1, check.names = FALSE)

# Dataset 2: New GEO GSE166720
# Assuming it's already at Ensembl gene level
gse166720_expr <- read.csv("7-19_new_geo_GSE166720_expression_ensembl.csv", row.names = 1, check.names = FALSE)

# Dataset 3: Your processed Affymetrix data
# This is the one you just saved, so it should be expr_final_ensembl
expr_affy_ensembl <- read.csv("expr_final_ensembl.csv", row.names = 1, check.names = FALSE)

# --- Step 2: Ensure consistency and find common genes ---

# Get the gene names (column names) from each dataset
genes_tcga <- colnames(tcga_luad_expr)
genes_gse166720 <- colnames(gse166720_expr)
genes_affy <- colnames(expr_affy_ensembl)

# Find the common genes across all datasets
# Use intersect() repeatedly for multiple sets
common_genes <- intersect(genes_tcga, intersect(genes_gse166720, genes_affy))

cat("Number of common genes across all datasets:", length(common_genes), "\n")

# --- Step 3: Subset each matrix to common genes ---

tcga_luad_common <- tcga_luad_expr[, common_genes]
gse166720_common <- gse166720_expr[, common_genes]
expr_affy_common <- expr_affy_ensembl[, common_genes]

# --- Step 4: Combine the datasets ---

# Use rbind() since samples are rows and genes are columns,
# and we want to stack the samples from different studies.
merged_expr_data <- rbind(tcga_luad_common, gse166720_common, expr_affy_common)

# --- Step 5: Final Check and Save (Optional) ---

cat("Dimensions of merged expression matrix:", dim(merged_expr_data), "\n")
cat("First few row names (samples from merged data):", head(rownames(merged_expr_data)), "\n")
cat("First few col names (common genes from merged data):", head(colnames(merged_expr_data)), "\n")

print(merged_expr_data[1:5, 1:5])

# Save the merged data
write.csv(merged_expr_data, file = "merged_expression_ensembl.csv", row.names = TRUE)
cat("Merged expression data saved to merged_expression_ensembl.csv\n")















library(TCGAbiolinks)
library(SummarizedExperiment)
library(dplyr)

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

# Save RDS files
saveRDS(merged_expr, file = "TCGA_LUAD_Expression_Merged.rds")
saveRDS(merged_coldata, file = "TCGA_LUAD_Metadata_Merged.rds")

# Optionally write CSV (can be huge!)
write.csv(as.data.frame(merged_expr), "TCGA_LUAD_Expression_Merged.csv", row.names = TRUE)
write.csv(as.data.frame(merged_coldata), "TCGA_LUAD_Metadata_Merged.csv", row.names = TRUE)


# Convert any list-columns to character
for (col in colnames(merged_coldata)) {
  if (is.list(merged_coldata[[col]])) {
    merged_coldata[[col]] <- sapply(merged_coldata[[col]], function(x) {
      if (length(x) == 0) return(NA)
      paste(as.character(x), collapse = "; ")
    })
  }
}

# Now safely write to CSV
write.csv(as.data.frame(merged_coldata), "TCGA_LUAD_Metadata_Merged.csv", row.names = TRUE)


# Load metadata and expression data
metadata <- readRDS("TCGA_LUAD_Metadata_Merged.rds")
metadata_df <- as.data.frame(metadata)
expression_matrix <- readRDS("TCGA_LUAD_Expression_Merged.rds")

# Extract simplified stage labels from AJCC stage
stage_raw <- metadata_df$ajcc_pathologic_stage

# Clean stage values
stage_clean <- tolower(gsub("stage ", "stage", stage_raw))
stage_clean <- gsub("[^0-9iv]+", "", stage_clean)
stage_clean <- gsub("iii", "3", stage_clean)
stage_clean <- gsub("ii", "2", stage_clean)
stage_clean <- gsub("iv", "4", stage_clean)
stage_clean <- gsub("i", "1", stage_clean)
stage_clean <- paste0("stage", stage_clean)

# Handle normal tissue samples
stage_clean[metadata_df$sample_type == "Solid Tissue Normal"] <- "normal"

# Set NA where stage couldn't be identified
stage_clean[!grepl("^stage[1-4]$|^normal$", stage_clean)] <- NA

# Create new metadata with cleaned labels
metadata_df$stage_label <- stage_clean

# Filter metadata to only keep rows with valid stage_label
valid_samples <- !is.na(metadata_df$stage_label)
metadata_filtered <- metadata_df[valid_samples, ]
expression_filtered <- expression_matrix[, valid_samples]

# Create stage label dataframe (1-column)
stage_label_df <- data.frame(stage_label = metadata_filtered$stage_label,
                             row.names = rownames(metadata_filtered))

# Save results
saveRDS(expression_filtered, file = "TCGA_LUAD_Expression_Filtered.rds")
saveRDS(metadata_filtered, file = "TCGA_LUAD_Metadata_Filtered.rds")
write.csv(stage_label_df, "TCGA_LUAD_Stage_Labels.csv", row.names = TRUE)
write.csv(as.data.frame(expression_filtered), "TCGA_LUAD_Expression_Filtered.csv", row.names = TRUE)




# Load merged expression and metadata (if not already loaded)
merged_expr <- readRDS("TCGA_LUAD_Expression_Filtered.rds")
merged_coldata <- readRDS("TCGA_LUAD_Metadata_Filtered.rds")

# Create DESeq2 object 
dds <- DESeqDataSetFromMatrix(
  countData = merged_expr,
  colData = merged_coldata,
  design = ~1
)

# VST normalization (non-blind retains dispersion/sizeFactors info)
vsd <- vst(dds, blind = FALSE)

# Extract normalized expression matrix
expr_vst <- assay(vsd)

# Transpose: samples as rows, genes as columns
expr_vst_t <- t(expr_vst)

# Save to CSV (samples x genes)
write.csv(as.data.frame(expr_vst_t), "TCGA_LUAD_Expression_VST_Transposed.csv", row.names = TRUE)











# --- Chunk 2 (GEO): Download and Process Processed Data for GSE166720 (ABSOLUTE FINAL REVISION) ---

# Install and load necessary packages
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c("GEOquery", "SummarizedExperiment", "dplyr"), update = FALSE, ask = FALSE)

library(GEOquery)
library(dplyr)


message("\n--- Manually processing supplementary data for GSE166720 (ABSOLUTE FINAL REVISION) ---")

gse_id <- "GSE166720"

# Re-download GEO data to ensure 'gse' object is available
message(paste0("Re-fetching GEO object for ", gse_id, " to ensure pData is available..."))
gse <- getGEO(gse_id, GSEMatrix = TRUE, AnnotGPL = TRUE)
if (is.list(gse) && length(gse) == 1) {
  gse <- gse[[1]]
} else if (is.list(gse) && length(gse) > 1) {
  message("Multiple platforms found, taking the first one.")
  gse <- gse[[1]]
} else if (!is(gse, "ExpressionSet")) {
  stop("Failed to get ExpressionSet object, cannot proceed with pData extraction.")
}
p_data <- pData(gse) # Keep the original p_data with GSM IDs as rownames


# 1. Identify and Download the FPKM_normalized.txt supplementary file
message("\nIdentifying and downloading 'NIHAD_FPKM_normalized.txt' supplementary file...")

supp_files <- getGEOSuppFiles(gse_id)
fpkm_file_path <- list.files(paste0(gse_id, "/"), pattern = "NIHAD_FPKM_normalized.txt.gz", full.names = TRUE)

if (length(fpkm_file_path) == 0) {
  fpkm_file_path <- list.files(paste0(gse_id, "/"), pattern = "NIHAD_FPKM_normalized.txt", full.names = TRUE)
  if (length(fpkm_file_path) == 0) {
    stop(paste0("ERROR: 'NIHAD_FPKM_normalized.txt' or 'NIHAD_FPKM_normalized.txt.gz' not found in supplementary files for ", gse_id, ". Cannot proceed."))
  }
} else {
  message(paste0("Found supplementary file: ", fpkm_file_path))
}

# 2. Read the FPKM normalized data using base R's read.delim
message("Reading the FPKM normalized expression data using read.delim...")
# This reads with gene IDs as row names and NIHAD sample IDs as column names
expression_data_raw <- read.delim(gzfile(fpkm_file_path), header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)


# 3. Clean and prepare the expression data (Transpose and Zero Replacement & Sample ID Mapping)
message("Cleaning and preparing expression data (transposing, zero replacement, and sample ID mapping)...")

# Transpose so samples are rows and genes are columns.
# Row names of expression_matrix_gse will now be NIHAD IDs.
expression_matrix_gse <- t(as.matrix(expression_data_raw))

# Replace all zero values with a very small number (e.g., 0.0001)
num_zeros <- sum(expression_matrix_gse == 0)
message(paste0("Found ", num_zeros, " zero values in the expression matrix. Replacing with 0.0001..."))
expression_matrix_gse[expression_matrix_gse == 0] <- 0.0001


# IMPORTANT: Map NIHAD sample IDs (current rownames of expression_matrix_gse) to GSM IDs
# The 'title' column in p_data has "NIHAD1", "NIHAD10" etc.
# The `rownames` of p_data are the GEO Accession numbers (GSM IDs).
title_to_gsm_map <- setNames(rownames(p_data), p_data$title)

# Get the current NIHAD-style sample names from the expression matrix
nihad_sample_names <- rownames(expression_matrix_gse)

# Map these NIHAD names to GSM IDs
gsm_sample_names <- title_to_gsm_map[nihad_sample_names]

# Check for any unmapped samples (NA values in gsm_sample_names)
unmapped_samples <- is.na(gsm_sample_names)
if (any(unmapped_samples)) {
  message(paste0("Warning: Some samples in expression matrix could not be mapped to GSM IDs: ",
                 paste(nihad_sample_names[unmapped_samples], collapse = ", ")))
  # Remove unmapped samples from expression matrix
  expression_matrix_gse <- expression_matrix_gse[!unmapped_samples, ]
  gsm_sample_names <- gsm_sample_names[!unmapped_samples]
}

# Set the row names of the expression matrix to GSM IDs
rownames(expression_matrix_gse) <- gsm_sample_names


message("\nFirst 5 rows and columns of the updated (transposed, zero-replaced, GSM-ID-mapped) expression matrix:")
print(expression_matrix_gse[1:min(5, nrow(expression_matrix_gse)), 1:min(5, ncol(expression_matrix_gse))])


# 4. Filter p_data and refine stage information to "Stage 1, 2, 3, 4"
message("\nRefining GSE166720 phenotype data to 'Stage 1, 2, 3, 4' format (and removing NAs)...")

# Filter p_data to include only samples present in the expression matrix
common_samples <- intersect(rownames(expression_matrix_gse), rownames(p_data))
if (length(common_samples) == 0) {
  stop("Error: No common samples found between expression matrix and pData after mapping. Cannot proceed.")
}
p_data_filtered <- p_data[common_samples, ]

# Ensure the order of samples is identical between matrix and p_data
p_data_filtered <- p_data_filtered[rownames(expression_matrix_gse), ]


# Extract T stage and clean it
p_data_filtered$t_stage_clean <- p_data_filtered$`characteristics_ch1.4`
if (!is.null(p_data_filtered$t_stage_clean)) {
  p_data_filtered$t_stage_clean <- gsub("t\\.stage: ", "", p_data_filtered$t_stage_clean)
  p_data_filtered$t_stage_clean <- trimws(p_data_filtered$t_stage_clean) # Remove leading/trailing whitespace
  p_data_filtered$t_stage_clean[p_data_filtered$t_stage_clean == ""] <- NA # Replace empty strings with NA
} else {
  p_data_filtered$t_stage_clean <- NA
  message("Warning: 'characteristics_ch1.4' (T-stage) column not found in pData.")
}

# Extract N stage and clean it
p_data_filtered$n_stage_clean <- p_data_filtered$`characteristics_ch1.5`
if (!is.null(p_data_filtered$n_stage_clean)) {
  p_data_filtered$n_stage_clean <- gsub("n\\.stage: ", "", p_data_filtered$n_stage_clean)
  p_data_filtered$n_stage_clean <- trimws(p_data_filtered$n_stage_clean) # Remove leading/trailing whitespace
  p_data_filtered$n_stage_clean[p_data_filtered$n_stage_clean == ""] <- NA # Replace empty strings with NA
} else {
  p_data_filtered$n_stage_clean <- NA
  message("Warning: 'characteristics_ch1.5' (N-stage) column not found in pData.")
}

message("Unique T-stages extracted (cleaned):")
print(unique(p_data_filtered$t_stage_clean))
message("Unique N-stages extracted (cleaned):")
print(unique(p_data_filtered$n_stage_clean))


# --- Implement simplified T/N to Stage mapping ---
p_data_filtered$overall_stage <- NA_character_ # Initialize with NA

# Simplified rules for NSCLC staging based on T and N (M stage missing)
# Stage I: T1/T2, N0
p_data_filtered$overall_stage[grepl("T1|T2", p_data_filtered$t_stage_clean) & p_data_filtered$n_stage_clean == "N0"] <- "Stage 1"

# Stage II: T1/T2, N1 OR T3, N0
p_data_filtered$overall_stage[ (grepl("T1|T2", p_data_filtered$t_stage_clean) & p_data_filtered$n_stage_clean == "N1") |
                                 (p_data_filtered$t_stage_clean == "T3" & p_data_filtered$n_stage_clean == "N0") ] <- "Stage 2"

# Stage III: Any T, N2/N3 OR T4, N0/N1
p_data_filtered$overall_stage[ (is.na(p_data_filtered$t_stage_clean) | TRUE) & # Any T
                                 (p_data_filtered$n_stage_clean %in% c("N2", "N3")) ] <- "Stage 3"
p_data_filtered$overall_stage[ (p_data_filtered$t_stage_clean == "T4" & p_data_filtered$n_stage_clean %in% c("N0", "N1")) ] <- "Stage 3"

# Note: Stage IV is usually defined by M1 (metastasis), which is not available in this pData.
# Samples not explicitly falling into Stage 1, 2, or 3 based on T/N will remain NA and then filtered out.

message("\nUnique Overall Stages assigned (before NA removal):")
print(unique(p_data_filtered$overall_stage))

# Check for samples that couldn't be assigned a stage
unassigned_count_before_removal <- sum(is.na(p_data_filtered$overall_stage))
if (unassigned_count_before_removal > 0) {
  message(paste0("Warning: ", unassigned_count_before_removal, " samples could not be assigned a stage based on simplified T/N rules (will be removed)."))
}


# FINAL creation of p_data_final: ONLY 'Overall_Stage' column, with GSM IDs as row names.
# And immediate removal of NAs.
p_data_final <- data.frame(
  Overall_Stage = p_data_filtered$overall_stage,
  row.names = rownames(p_data_filtered), # Set GSM ID as rownames
  stringsAsFactors = FALSE
)

# Remove rows where Overall_Stage is NA
p_data_final <- p_data_final[!is.na(p_data_final$Overall_Stage), , drop = FALSE] # drop=FALSE maintains data.frame structure if only 1 row remains


# IMPORTANT: Update expression matrix to only include samples that have a defined stage in p_data_final
# This ensures consistency between the two data objects
gse166720_expression_matrix_filtered <- expression_matrix_gse[rownames(p_data_final), ]


message("\nFirst 10 rows of the ABSOLUTE FINAL refined phenotype data for GSE166720:")
print(head(p_data_final, 10))

message(paste0("Dimensions of final pData for ", gse_id, ": ", nrow(p_data_final), " samples, ", ncol(p_data_final), " column"))
message(paste0("Dimensions of expression matrix after filtering for staged samples: ", nrow(gse166720_expression_matrix_filtered), " samples x ", ncol(gse166720_expression_matrix_filtered), " genes"))


# Store processed data for next steps (using the _filtered versions)
gse166720_expression_matrix <- gse166720_expression_matrix_filtered
gse166720_p_data <- p_data_final


# 5. Save processed data to CSV files
message("\nSaving processed GSE166720 data to CSV files...")

output_dir <- "processed_geo_data"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
  message(paste0("Created directory: ", output_dir))
}

write.csv(gse166720_expression_matrix, file = file.path(output_dir, "GSE166720_expression_matrix_samples_as_rows_no_zeros_filtered.csv"), row.names = TRUE)
message(paste0("Saved expression matrix to: ", file.path(output_dir, "GSE166720_expression_matrix_samples_as_rows_no_zeros_filtered.csv")))

write.csv(gse166720_p_data, file = file.path(output_dir, "GSE166720_phenotype_data_overall_stage_no_na_final.csv"), row.names = TRUE)
message(paste0("Saved refined phenotype data to: ", file.path(output_dir, "GSE166720_phenotype_data_overall_stage_no_na_final.csv")))

message(paste0("--- Manual processing and inspection of ", gse_id, " complete. ---"))












library(GEOquery)
library(Biobase) # For ExpressionSet and exprs/pData/fData
library(dplyr)   # For case_when, %>% (pipe), bind_rows, select
library(stringr) # For str_detect

# Optional: For robust gene ID conversion if needed later. Install if not present.
# if (!requireNamespace("AnnotationDbi", quietly = TRUE)) install.packages("AnnotationDbi")
# if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) BiocManager::install("org.Hs.eg.db")
# library(org.Hs.eg.db) # Human annotation database

# Define the function
process_geo_luad_datasets <- function(geo_ids, output_dir = "processed_geo_data", 
                                      zero_replacement_value = 0.0001) {
  
  # Create output directory if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    message(paste0("Created output directory: ", output_dir))
  }
  
  all_expr_list <- list() # Using _list to avoid conflicts with later merged object
  all_meta_list <- list()
  
  for (geo_id in geo_ids) {
    message(paste0("\n--- Processing GEO ID: ", geo_id, " ---"))
    
    # --- 1. Fetch GEO data ---
    gset_list <- tryCatch({
      getGEO(geo_id, GSEMatrix = TRUE, AnnotGPL = TRUE, getGPL = FALSE) # getGPL=FALSE to speed up if not always needed
    }, error = function(e) {
      warning(paste0("Failed to fetch GEO data for ", geo_id, ": ", e$message))
      return(NULL)
    })
    
    if (is.null(gset_list)) next
    
    eset <- NULL
    if (is.list(gset_list) && length(gset_list) > 0) {
      # Prefer the first ExpressionSet if multiple platforms are present
      eset <- gset_list[[1]]
      if (length(gset_list) > 1) {
        message(paste0("  Multiple platforms found for ", geo_id, ", using the first ExpressionSet."))
      }
    } else if (is(gset_list, "ExpressionSet")) {
      eset <- gset_list
    }
    
    if (is.null(eset)) {
      warning(paste0("  Could not obtain an ExpressionSet object for ", geo_id, ". Skipping."))
      next
    }
    
    # --- 2. Extract and Process Expression Matrix ---
    expr <- exprs(eset)
    
    # Check for non-positive values (if not already log2-transformed) and apply log2(x+1)
    # A common heuristic: if min value is significantly above 0 and max is below ~20, it's likely already log-transformed
    # If the range is very large or contains values far above typical log2 values, apply log2(x+1)
    if (min(expr, na.rm = TRUE) < 0 || max(expr, na.rm = TRUE) > 100) { # Adjust threshold based on expected data type
      message("  Applying log2(x + 1) transformation to expression data.")
      expr <- log2(expr + 1)
    }
    
    # Replace all zero values with a very small number after log-transformation,
    # or before if not log-transformed but needed for downstream analysis.
    # Note: If data was already log2(x+1) and original x had 0, then log2(1) = 0.
    # So if you want to avoid log2(0) values, apply to raw data before log2(x+1).
    # Since we are applying log2(x+1) first, any 0s *after* that would mean original was -1, or an error.
    # Let's ensure no true zeros remain if they somehow appear (e.g., from small value artifacts).
    num_zeros_in_expr <- sum(expr == 0, na.rm = TRUE)
    if (num_zeros_in_expr > 0) {
      message(paste0("  Found ", num_zeros_in_expr, " zero values in expression matrix after log transformation. Replacing with ", zero_replacement_value, "."))
      expr[expr == 0] <- zero_replacement_value
    }
    
    
    # Handle gene IDs - try to get a meaningful gene identifier
    # Common feature data column names for gene symbols/IDs
    gene_id_cols <- c("Gene_Symbol", "GENE_SYMBOL", "gene_assignment", "Gene symbol", "ID", "gene", "ORF")
    found_gene_col <- NA_character_
    for (col_name in gene_id_cols) {
      if (col_name %in% colnames(fData(eset))) {
        gene_ids <- fData(eset)[[col_name]]
        # Filter out empty or NA gene IDs, and non-unique IDs before setting row names
        valid_genes <- !is.na(gene_ids) & (gene_ids != "")
        
        # If multiple probes map to the same gene, take the mean (or median)
        # This is a common strategy to simplify to unique gene entries
        if (any(duplicated(gene_ids[valid_genes]))) {
          message(paste0("  Handling duplicate gene IDs for ", geo_id, ". Taking mean of duplicate probes."))
          unique_gene_ids <- unique(gene_ids[valid_genes])
          aggregated_expr <- do.call(rbind, lapply(unique_gene_ids, function(gene) {
            colMeans(expr[gene_ids == gene & valid_genes, , drop = FALSE])
          }))
          rownames(aggregated_expr) <- unique_gene_ids
          expr <- aggregated_expr
          gene_ids <- unique_gene_ids # Update gene_ids to be unique
          valid_genes <- rep(TRUE, length(gene_ids)) # All are valid now
        }
        
        if (length(gene_ids[valid_genes]) == nrow(expr)) {
          rownames(expr) <- gene_ids[valid_genes]
          found_gene_col <- col_name
          break
        }
      }
    }
    
    if (is.na(found_gene_col)) {
      warning(paste0("  Could not find a suitable gene ID column for ", geo_id, ". Using default probe IDs as row names."))
      # If no suitable column found, default to probe IDs (rownames of expr)
    }
    
    # Transpose so samples are rows and genes are columns
    # We transpose AFTER gene ID handling to ensure gene IDs are row names initially
    expr_t <- as.data.frame(t(expr))
    
    # Ensure all columns are numeric
    expr_t <- mutate_all(expr_t, as.numeric)
    
    
    # --- 3. Extract and Process Metadata (Phenotype Data) ---
    meta <- pData(eset)
    meta$sample_id <- rownames(meta) # Keep original sample_id for mapping
    
    # Identify potential stage columns in characteristics_ch1
    # Be more specific about characteristics_ch1 fields
    stage_info_fields <- c()
    for (i in 1:20) { # Check characteristics_ch1.1 to characteristics_ch1.20
      char_col <- paste0("characteristics_ch1.", i)
      if (char_col %in% colnames(meta)) {
        # Look for common stage keywords
        if (any(str_detect(tolower(meta[[char_col]]), "stage|tumor stage|t.stage|n.stage|m.stage|clinical stage|ajcc"), na.rm = TRUE)) {
          stage_info_fields <- c(stage_info_fields, char_col)
        }
      }
    }
    
    if (length(stage_info_fields) == 0) {
      warning(paste0("  No relevant stage-related characteristics_ch1 columns found for ", geo_id, ". Skipping stage processing for this dataset."))
      next # Skip to next GEO ID if no stage info
    }
    
    # Attempt to extract T, N, M or direct stage if available
    t_stage_val <- NA_character_
    n_stage_val <- NA_character_
    m_stage_val <- NA_character_
    overall_stage_val <- NA_character_
    
    # Prioritize direct AJCC stage if available
    for (field in stage_info_fields) {
      temp_vals <- tolower(meta[[field]])
      if (any(str_detect(temp_vals, "stage [ivxcl]+"), na.rm = TRUE)) { # Matches "stage i", "stage iv", etc.
        overall_stage_val <- temp_vals
        message(paste0("  Found direct 'overall stage' information in ", field, "."))
        break # Found overall stage, no need to parse T/N/M from characteristics_ch1
      }
    }
    
    # If no direct overall stage, try to parse T, N, M
    if (is.na(overall_stage_val[1])) { # Check if the first value of overall_stage_val is NA
      for (field in stage_info_fields) {
        temp_vals <- tolower(meta[[field]])
        if (any(str_detect(temp_vals, "t[0-4]a?b?"), na.rm = TRUE)) {
          t_stage_val <- str_extract(temp_vals, "t[0-4]a?b?")
          t_stage_val <- gsub("t\\.stage: ?", "", t_stage_val)
          message(paste0("  Found 'T-stage' in ", field, "."))
        }
        if (any(str_detect(temp_vals, "n[0-3]x?"), na.rm = TRUE)) {
          n_stage_val <- str_extract(temp_vals, "n[0-3]x?")
          n_stage_val <- gsub("n\\.stage: ?", "", n_stage_val)
          message(paste0("  Found 'N-stage' in ", field, "."))
        }
        if (any(str_detect(temp_vals, "m[0-1]x?"), na.rm = TRUE)) {
          m_stage_val <- str_extract(temp_vals, "m[0-1]x?")
          m_stage_val <- gsub("m\\.stage: ?", "", m_stage_val)
          message(paste0("  Found 'M-stage' in ", field, "."))
        }
      }
      
      # Apply simplified T/N/M staging rules if T, N, M are available (similar to GSE166720 logic)
      # Assuming NSCLC rules for now. Can be made more flexible.
      if (!all(is.na(t_stage_val)) || !all(is.na(n_stage_val)) || !all(is.na(m_stage_val))) {
        message("  Inferring overall stage from T, N, M values.")
        inferred_stage <- rep(NA_character_, nrow(meta))
        
        # Default M0 if M_stage_val is NA for simplicity in this inference
        inferred_m_stage <- ifelse(is.na(m_stage_val), "m0", m_stage_val)
        
        # Stage IV (if M1 exists)
        inferred_stage[inferred_m_stage == "m1"] <- "Stage 4"
        
        # Stage I: T1/T2, N0, M0
        inferred_stage[ (grepl("t1|t2", t_stage_val) | is.na(t_stage_val)) &
                          (n_stage_val == "n0" | is.na(n_stage_val)) &
                          (inferred_m_stage == "m0") & is.na(inferred_stage) ] <- "Stage 1"
        
        # Stage II: (T1/T2, N1, M0) OR (T3, N0, M0)
        inferred_stage[ ( (grepl("t1|t2", t_stage_val) | is.na(t_stage_val)) & (n_stage_val == "n1" | is.na(n_stage_val)) & (inferred_m_stage == "m0") ) |
                          ( (t_stage_val == "t3" | is.na(t_stage_val)) & (n_stage_val == "n0" | is.na(n_stage_val)) & (inferred_m_stage == "m0") ) & is.na(inferred_stage) ] <- "Stage 2"
        
        # Stage III: (Any T, N2/N3, M0) OR (T4, N0/N1, M0)
        inferred_stage[ ( (n_stage_val %in% c("n2", "n3")) & (inferred_m_stage == "m0") ) |
                          ( (t_stage_val == "t4" | is.na(t_stage_val)) & (n_stage_val %in% c("n0", "n1") | is.na(n_stage_val)) & (inferred_m_stage == "m0") ) & is.na(inferred_stage) ] <- "Stage 3"
        
        
        # Assign inferred stage to overall_stage_val
        overall_stage_val <- inferred_stage
      }
    }
    
    
    # Final stage mapping to 'stage1', 'stage2', 'stage3', 'stage4', 'normal'
    final_stage <- case_when(
      str_detect(tolower(overall_stage_val), "i[^v]|stage i") ~ "stage1",
      str_detect(tolower(overall_stage_val), "ii|stage ii") ~ "stage2",
      str_detect(tolower(overall_stage_val), "iii|stage iii") ~ "stage3",
      str_detect(tolower(overall_stage_val), "iv|stage iv") ~ "stage4",
      str_detect(tolower(overall_stage_val), "normal|control|non-tumor|healthy") ~ "normal",
      TRUE ~ NA_character_
    )
    
    # Combine with metadata and filter
    meta_filtered <- data.frame(
      Overall_Stage = final_stage,
      row.names = meta$sample_id, # Use original sample_id as rownames
      stringsAsFactors = FALSE
    )
    
    # Ensure consistency: Filter both expr and meta to common samples with non-NA stage
    common_samples_with_stage <- intersect(rownames(expr_t), rownames(meta_filtered))
    common_samples_with_stage <- common_samples_with_stage[!is.na(meta_filtered[common_samples_with_stage, "Overall_Stage"])]
    
    if (length(common_samples_with_stage) == 0) {
      warning(paste0("  No common samples with valid stage found for ", geo_id, ". Skipping this dataset."))
      next
    }
    
    expr_final <- expr_t[common_samples_with_stage, , drop = FALSE]
    meta_final <- meta_filtered[common_samples_with_stage, , drop = FALSE]
    
    # Store results
    all_expr_list[[geo_id]] <- expr_final
    all_meta_list[[geo_id]] <- meta_final
    
    message(paste0("  Processed ", nrow(expr_final), " samples and ", ncol(expr_final), " genes for ", geo_id, "."))
  }
  
  # --- 4. Merge all datasets ---
  message("\n--- Merging all processed datasets ---")
  
  if (length(all_expr_list) == 0) {
    message("No datasets were successfully processed. Exiting.")
    return(NULL)
  }
  
  # Align genes before merging expression data
  # Find common genes across all datasets or union and fill NAs
  # For simplicity, let's take the intersection of genes for robust merging
  # Or, to keep all genes, use bind_rows and then select common genes after merging
  
  # Option 1: Intersection of genes (more conservative)
  # common_genes <- Reduce(intersect, lapply(all_expr_list, colnames))
  # message(paste0("  Found ", length(common_genes), " common genes across all datasets."))
  # all_expr_list_aligned <- lapply(all_expr_list, function(df) df[, common_genes, drop = FALSE])
  # merged_expr <- do.call(rbind, all_expr_list_aligned)
  
  # Option 2: Union of genes (more inclusive, fills NAs) - better for downstream analysis if genes are sparse
  # This requires careful handling if many genes are dataset-specific
  merged_expr <- bind_rows(all_expr_list, .id = "Dataset") # Adds a 'Dataset' column indicating source
  
  # Remove the temporary 'Dataset' column and set row names to actual sample IDs
  merged_expr$Dataset <- NULL
  rownames(merged_expr) <- unlist(lapply(all_expr_list, rownames)) # Ensure unique row names if needed, though they should be unique GSMs
  
  # Merging metadata (should already be consistent)
  merged_meta <- bind_rows(all_meta_list, .id = "Dataset")
  merged_meta$Dataset <- NULL
  rownames(merged_meta) <- unlist(lapply(all_meta_list, rownames)) # Ensure unique row names
  
  
  message(paste0("  Final merged expression matrix dimensions: ", nrow(merged_expr), " samples x ", ncol(merged_expr), " genes."))
  message(paste0("  Final merged metadata dimensions: ", nrow(merged_meta), " samples x ", ncol(merged_meta), " columns."))
  message("  Unique stages in merged metadata:")
  print(unique(merged_meta$Overall_Stage))
  
  # --- 5. Save results to CSV files ---
  write.csv(merged_expr, file.path(output_dir, paste0(output_prefix, "_Expression.csv")), row.names = TRUE)
  message(paste0("  Saved merged expression data to: ", file.path(output_dir, paste0(output_prefix, "_Expression.csv"))))
  
  write.csv(merged_meta, file.path(output_dir, paste0(output_prefix, "_Stage_Metadata.csv")), row.names = TRUE) # row.names = TRUE for sample_id
  message(paste0("  Saved merged stage metadata to: ", file.path(output_dir, paste0(output_prefix, "_Stage_Metadata.csv"))))
  
  message("Finished processing all GEO datasets and saved merged results.")
  
  return(list(expression_matrix = merged_expr, metadata = merged_meta))
}


# Example Run:
# Ensure you have the 'processed_geo_data' folder writable in your working directory.
geo_ids_to_process <- c("GSE31210", "GSE31267", "GSE68465", "GSE50081") # Add your desired GEO IDs
# geo_ids_to_process <- c("GSE166720", "GSE31210") # Example with the one we just processed

# Run the function
processed_data <- process_geo_luad_datasets(geo_ids_to_process)