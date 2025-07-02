library(TCGAbiolinks)
library("SummarizedExperiment")
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(clusterProfiler)
library(org.Hs.eg.db)


cancer_type <- "TCGA-LUAD"

TCGAbiolinks:::getProjectSummary(cancer_type)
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
  data_frame_res_s1_vs_s4$padj < 0.05 & abs(data_frame_res_s1_vs_norm$log2FoldChange) > 1,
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
pheatmap(
  expr_top10_s1_vs_norm,
  scale = "row",  # Normalize each gene across samples for visualization
  annotation_col = annotation_col,
  show_rownames = TRUE,
  show_colnames = FALSE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  main = "Top 10 DEGs: Stage 1 vs Normal"
)







# orders the DEGs_s4_vs_norm data frame based on the p adjusted value
deg_results_s4_vs_norm <- DEG_s4_vs_norm_df[order(DEG_s4_vs_norm_df$padj), ]

# get the top 10
top_genes_s4_vs_norm <- rownames(deg_results_s4_vs_norm)[1:10]

# vsd <- vst(dds_stage, blind = FALSE) # This line should be run once for the dds_stage object
exprSet <- assay(vsd) # Assuming vsd and exprSet are already defined from the previous heatmap or earlier in script
expr_top10_s4_vs_norm <- exprSet[top_genes_s4_vs_norm, ]


# All of the following code is for the annotations for the heatmap
#-----------------------------------------------------------------------
# extracts the sample names
s4_norm_samples <- colnames(expr_top10_s4_vs_norm)
# looks up the stage groups
group_labels_s4_norm <- col_data_stage[s4_norm_samples, "stage_group"] # Changed variable name to reflect this heatmap
# creates a new dataframe with a column named "Stage" to contain the group labels
annotation_col_s4_norm <- data.frame(Stage = group_labels_s4_norm) # Changed variable name to reflect this heatmap
rownames(annotation_col_s4_norm) <- s4_norm_samples
#-----------------------------------------------------------------------

# Heatmap time!!!!!
pheatmap(
  expr_top10_s4_vs_norm,
  scale = "row",  # Normalize each gene across samples for visualization
  annotation_col = annotation_col_s4_norm, # Changed variable name to reflect this heatmap
  show_rownames = TRUE, # Changed from FALSE for better readability of gene names
  show_colnames = FALSE, # Assuming you want this to remain FALSE
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  main = "Top 10 DEGs: Stage 4 vs Normal" # Updated title
)








# orders the DEGs_s1_vs_s4 data frame based on the p adjusted value
deg_results_s1_vs_s4 <- DEG_s1_vs_s4_df[order(DEG_s1_vs_s4_df$padj), ]

# get the top 10
top_genes_s1_vs_s4 <- rownames(deg_results_s1_vs_s4)[1:10]

# vsd <- vst(dds_stage, blind = FALSE) # This line should be run once for the dds_stage object
exprSet <- assay(vsd) # Assuming vsd and exprSet are already defined from the previous heatmap or earlier in script
expr_top10_s1_vs_s4 <- exprSet[top_genes_s1_vs_s4, ]


# All of the following code is for the annotations for the heatmap
#-----------------------------------------------------------------------
# extracts the sample names
s1_s4_samples <- colnames(expr_top10_s1_vs_s4) # Changed variable name to reflect this heatmap
# looks up the stage groups
group_labels_s1_s4 <- col_data_stage[s1_s4_samples, "stage_group"] # Changed variable name to reflect this heatmap
# creates a new dataframe with a column named "Stage" to contain the group labels
annotation_col_s1_s4 <- data.frame(Stage = group_labels_s1_s4) # Changed variable name to reflect this heatmap
rownames(annotation_col_s1_s4) <- s1_s4_samples
#-----------------------------------------------------------------------

# Heatmap time!!!!!
pheatmap(
  expr_top10_s1_vs_s4,
  scale = "row",  # Normalize each gene across samples for visualization
  annotation_col = annotation_col_s1_s4, # Changed variable name to reflect this heatmap
  show_rownames = TRUE, # Changed from FALSE for better readability of gene names
  show_colnames = FALSE, # Assuming you want this to remain FALSE
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  main = "Top 10 DEGs: Stage 1 vs Stage 4" # Updated title
)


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



# ---------------------------------------------------------------------------------------------------------------------------
# Enrichment of the Functional for Genes that are expressed Differentially (Functional Enrichment of DEGs) :)
# ---------------------------------------------------------------------------------------------------------------------------

#Made a copy to prevent any complication with.the other code JIC
genes_for_enrichment_s1_vs_norm_df <- DEG_s1_vs_norm_df

clean_ids_s1_vs_norm <- gsub("\\..*$", "", genes_for_enrichment_s1_vs_norm_df$gene_id)

gene_map <- AnnotationDbi::select(org.Hs.eg.db,
                                  keys = clean_ids_s1_vs_norm,
                                  columns = c("ENTREZID", "SYMBOL"),
                                  keytype = "ENSEMBL")

deg_annot <- merge(DEG_s1_vs_norm_df, gene_map, by.x = "row.names", by.y = "ENSEMBL ID")

head()
