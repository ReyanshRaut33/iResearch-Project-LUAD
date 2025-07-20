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


# Helper function to export symbols only CSV
export_symbols_csv <- function(clean_ids, filename) {
  mapped <- map_ensembl_to_symbol(clean_ids)
  mapped <- unique(mapped[!is.na(mapped$SYMBOL), ])
  write.csv(mapped$SYMBOL, file = filename, row.names = FALSE, quote = FALSE)
}

# Stage 1
export_symbols_csv(
  upregulated_df_s1_vs_norm$clean_id,
  "/Users/rauts/TCGA LUAD/upregulated_genes_stage1_vs_normal_symbols.csv"
)

export_symbols_csv(
  DEG_s1_vs_norm_df$clean_id[DEG_s1_vs_norm_df$padj < 0.05 & abs(DEG_s1_vs_norm_df$log2FoldChange) > 1],
  "/Users/rauts/TCGA LUAD/all_DEGs_stage1_vs_normal_symbols.csv"
)

# Stage 2
export_symbols_csv(
  upregulated_df_s2_vs_norm$clean_id,
  "/Users/rauts/TCGA LUAD/upregulated_genes_stage2_vs_normal_symbols.csv"
)

export_symbols_csv(
  DEGs_stage2_vs_normal$clean_id,
  "/Users/rauts/TCGA LUAD/all_DEGs_stage2_vs_normal_symbols.csv"
)

# Stage 3
export_symbols_csv(
  upregulated_df_s3_vs_norm$clean_id,
  "/Users/rauts/TCGA LUAD/upregulated_genes_stage3_vs_normal_symbols.csv"
)

export_symbols_csv(
  DEGs_stage3_vs_normal$clean_id,
  "/Users/rauts/TCGA LUAD/all_DEGs_stage3_vs_normal_symbols.csv"
)

# Stage 4
export_symbols_csv(
  upregulated_df_s4_vs_norm$clean_id,
  "/Users/rauts/TCGA LUAD/upregulated_genes_stage4_vs_normal_symbols.csv"
)

export_symbols_csv(
  DEG_s4_vs_norm_df$clean_id[DEG_s4_vs_norm_df$padj < 0.05 & abs(DEG_s4_vs_norm_df$log2FoldChange) > 1],
  "/Users/rauts/TCGA LUAD/all_DEGs_stage4_vs_normal_symbols.csv"
)










# ------------------------------------------------------------------------------------------------------------------------------------------
# Geo Database extraction
# ------------------------------------------------------------------------------------------------------------------------------------------
library(GEOquery)
library(GEOmetadb)
library(DBI)
library(RSQLite)

# Path to manually downloaded GEOmetadb.sqlite
db_file <- "/Users/rauts/Downloads/GEOmetadb.sqlite"

# Connect to database
con <- dbConnect(SQLite(), dbname = db_file)

# Query LUAD-related GSMs
query <- "
SELECT DISTINCT gsm, series_id as gse, characteristics_ch1
FROM gsm
WHERE LOWER(title) LIKE '%lung adenocarcinoma%'
   OR LOWER(source_name_ch1) LIKE '%lung adenocarcinoma%'
   OR LOWER(characteristics_ch1) LIKE '%lung adenocarcinoma%'
"
hits <- dbGetQuery(con, query)
dbDisconnect(con)

# Filter GSMs that mention staging
stage_pattern <- "(stage[ ]?[i|1]+|stage[ ]?ii|stage[ ]?iii|stage[ ]?iv|stage[ ]?[1-4])"
stage_hits <- hits[grepl(stage_pattern, tolower(hits$characteristics_ch1)), ]

# Unique GSEs to download
gse_stage_ids <- unique(stage_hits$gse)

# Print stats before downloading
cat("------------------------------------------------------------\n")
cat("Number of GSE datasets with LUAD staging info:", length(gse_stage_ids), "\n")
cat("GSE IDs:\n")
print(gse_stage_ids)
cat("------------------------------------------------------------\n")

# Optional: Confirm before download
confirm <- readline(prompt = "Proceed to download these datasets? (yes/no): ")
if (tolower(confirm) != "yes") {
  stop("Download canceled by user.")
}

# Save filtered list
write.csv(data.frame(gse = gse_stage_ids), "LUAD_GSE_with_staging.csv", row.names = FALSE)

# Download only relevant GSEs
for (gse_id in gse_stage_ids) {
  message("Downloading ", gse_id)
  gse_list <- tryCatch(
    getGEO(gse_id, GSEMatrix = TRUE),
    error = function(e) {
      message("Failed to fetch ", gse_id, ": ", e$message)
      return(NULL)
    }
  )
  if (!is.null(gse_list)) {
    for (eset in gse_list) {
      fname <- paste0(gse_id, "_", annotation(eset), ".rds")
      saveRDS(eset, fname)
      message("Saved ", fname)
    }
  }
}
