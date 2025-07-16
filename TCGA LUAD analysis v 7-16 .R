library(TCGAbiolinks)
library("SummarizedExperiment")
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggpubr)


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
top_gene <- rownames(DEG_s1_vs_s4_df[order(DEG_s1_vs_s4_df$padj), ])[1]



plot_gene_expression(krt81_gene_id, exprSet, col_data_stage)




AnnotationDbi::select(org.Hs.eg.db, keys = "KRT81", keytype = "SYMBOL", columns = "ENSEMBL")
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






# Clean Ensembl IDs
DEG_s2_3_4_vs_s1_df$ensembl_clean <- gsub("\\..*$", "", DEG_s2_3_4_vs_s1_df$gene_id)

# Map to gene symbols
gene_symbol_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = DEG_s2_3_4_vs_s1_df$ensembl_clean,
  columns = c("SYMBOL"),
  keytype = "ENSEMBL"
)

# Remove duplicates and NAs
gene_symbol_map <- gene_symbol_map[!duplicated(gene_symbol_map$ENSEMBL) & !is.na(gene_symbol_map$SYMBOL), ]

# Get top N gene symbols by padj
top_gene_symbols <- head(gene_symbol_map$SYMBOL[match(
  gsub("\\..*$", "", rownames(DEG_s2_3_4_vs_s1_df)),
  gene_symbol_map$ENSEMBL
)], 100)

# Save to CSV
write.csv(data.frame(symbol = top_gene_symbols), file = "top_100_DEGs_symbols.csv", row.names = FALSE)
























# Function to clean version suffix from Ensembl IDs in matrix rownames
clean_ensembl_ids <- function(expr_matrix) {
  rownames(expr_matrix) <- sub("\\..*$", "", rownames(expr_matrix))
  return(expr_matrix)
}

# Function to get cleaned Ensembl ID from gene symbol
get_ensembl_from_symbol <- function(gene_symbol) {
  ensembl_with_version <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = gene_symbol,
    keytype = "SYMBOL",
    columns = "ENSEMBL"
  )$ENSEMBL[1]
  ensembl_clean <- sub("\\..*$", "", ensembl_with_version)
  return(ensembl_clean)
}

# Function to plot gene expression with significance test
plot_gene_expression <- function(gene_symbol, expr_matrix, metadata, group_col = "stage_group") {
  expr_matrix <- clean_ensembl_ids(expr_matrix)
  gene_id <- get_ensembl_from_symbol(gene_symbol)
  
  if (!(gene_id %in% rownames(expr_matrix))) {
    stop(paste("Gene", gene_symbol, "with Ensembl ID", gene_id, "not found in expression matrix."))
  }
  
  expression_values <- expr_matrix[gene_id, ]
  group_factor <- factor(metadata[colnames(expr_matrix), group_col])
  
  df <- data.frame(Expression = as.numeric(expression_values), Group = group_factor)
  
  # Plot using ggplot2 with Wilcoxon test significance
  p <- ggplot(df, aes(x = Group, y = Expression, fill = Group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
    stat_compare_means(method = "wilcox.test", label = "p.signif", hide.ns = TRUE) +
    labs(
      title = paste("Expression of", gene_symbol, "by", group_col),
      x = group_col,
      y = "Normalized Expression"
    ) +
    scale_fill_brewer(palette = "Set2") +
    theme_minimal() +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5))
  
  print(p)
}



plot_gene_expression("WNT16", exprSet, col_data_stage, group_col = "stage_group")















# Filter for significant upregulated genes (log2FC > 0, padj < 0.05)
upregulated_deg <- subset(DEG_s2_3_4_vs_s1_df, padj < 0.05 & log2FoldChange > 0)

# Clean Ensembl IDs (remove version suffix)
upregulated_deg$ensembl_clean <- gsub("\\..*$", "", upregulated_deg$gene_id)

# Map Ensembl gene IDs to official gene symbols
gene_symbols <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = upregulated_deg$ensembl_clean,
  columns = c("SYMBOL"),
  keytype = "ENSEMBL"
)

# Remove duplicates and NAs
gene_symbols <- gene_symbols[!duplicated(gene_symbols$ENSEMBL) & !is.na(gene_symbols$SYMBOL), ]

# Keep only symbols for the genes we want
upregulated_symbols <- gene_symbols$SYMBOL

# Write to CSV (one column with header "Gene")
write.csv(data.frame(Gene = upregulated_symbols), "upregulated_stage234_vs_stage1_symbols.csv", row.names = FALSE, quote = FALSE)
