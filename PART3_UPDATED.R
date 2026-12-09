```r
# ==========================================
# PART 3: DIFFERENTIAL GENE EXPRESSION
# Schizophrenia vs Control - AnCg
# ==========================================


# ==========================================
# 1. LOAD PACKAGES AND DATA
# ==========================================

library(DESeq2)
library(edgeR)
library(ggplot2)

# Set working directory
setwd("~/Desktop/Project_LSCA")

# Load metadata
metadata <- read.csv(
  "data/metadata.csv",
  row.names = 1
)

# Load raw gene expression counts
counts <- read.csv(
  "data/counts.csv",
  row.names = 1,
  check.names = FALSE
)

# Convert counts to matrix
counts <- as.matrix(counts)

# Check that counts are integers
if (any(counts %% 1 != 0)) {
  stop("The count matrix contains non-integer values.")
}

storage.mode(counts) <- "integer"

# Check dimensions
dim(metadata)
dim(counts)


# ==========================================
# 2. PREPARE METADATA
# ==========================================

# Convert categorical variables to factors
metadata$brain_region <- as.factor(metadata$brain_region)
metadata$diagnosis <- as.factor(metadata$diagnosis)
metadata$sex <- as.factor(metadata$sex)
metadata$ethnicity <- as.factor(metadata$ethnicity)
metadata$donor_id <- as.factor(metadata$donor_id)

# Assign sample names as row names
rownames(metadata) <- metadata$description

# Check sample name matching
stopifnot(
  identical(rownames(metadata), colnames(counts))
)


# ==========================================
# 3. SELECT SAMPLES FOR ANALYSIS
# ==========================================

# Select AnCg samples from Schizophrenia and Control
selected_samples <- metadata$brain_region == "AnCg" &
  metadata$diagnosis %in% c("Schizophrenia", "Control")

# Subset metadata
metadata_sub <- droplevels(
  metadata[selected_samples, ]
)

# Subset raw counts
counts_sub <- counts[
  ,
  rownames(metadata_sub),
  drop = FALSE
]

# Check number of samples per diagnosis
table(metadata_sub$diagnosis)

# Check dimensions
dim(metadata_sub)
dim(counts_sub)


# ==========================================
# 4. CHECK DONOR INDEPENDENCE
# ==========================================

# Count unique donors
length(unique(metadata_sub$donor_id))

# Check whether donors have multiple samples
anyDuplicated(metadata_sub$donor_id)

# Check number of samples per donor
table(metadata_sub$donor_id)


# ==========================================
# 5. HANDLE MISSING VALUES
# ==========================================

# Check missing values in model variables
colSums(is.na(
  metadata_sub[, c("age", "PMI", "brain_pH")]
))

# Keep samples with complete data
complete_samples <- complete.cases(
  metadata_sub[, c("age", "PMI", "brain_pH")]
)

# Subset metadata
metadata_model <- droplevels(
  metadata_sub[complete_samples, ]
)

# Subset raw counts
counts_model_raw <- counts_sub[
  ,
  complete_samples,
  drop = FALSE
]

# Check sample numbers
dim(metadata_model)
dim(counts_model_raw)

# Check diagnosis distribution
table(metadata_model$diagnosis)


# ==========================================
# 6. FILTER LOW-EXPRESSED GENES
# Based on Part 1
# ==========================================

# Create edgeR object
dge_part3 <- edgeR::DGEList(
  counts = counts_model_raw
)

# Filter low-expressed genes
keep <- edgeR::filterByExpr(
  dge_part3,
  group = metadata_model$diagnosis
)

# Keep filtered genes
counts_model <- counts_model_raw[
  keep,
  ,
  drop = FALSE
]

# Check number of genes before and after filtering
nrow(counts_model_raw)
nrow(counts_model)

# Calculate number of removed genes
sum(!keep)

# Calculate percentage of removed genes
round(
  sum(!keep) / nrow(counts_model_raw) * 100,
  2
)


# ==========================================
# 7. STANDARDIZE COVARIATES
# ==========================================

# Standardize age, PMI and brain pH
metadata_model$age_scaled <- as.numeric(
  scale(metadata_model$age)
)

metadata_model$PMI_scaled <- as.numeric(
  scale(metadata_model$PMI)
)

metadata_model$brain_pH_scaled <- as.numeric(
  scale(metadata_model$brain_pH)
)


# ==========================================
# 8. SET REFERENCE GROUP
# ==========================================

# Set Control as reference group
metadata_model$diagnosis <- relevel(
  metadata_model$diagnosis,
  ref = "Control"
)

# Check diagnosis levels
levels(metadata_model$diagnosis)

# Check sample alignment
stopifnot(
  identical(rownames(metadata_model), colnames(counts_model))
)


# ==========================================
# 9. CREATE FULL AND REDUCED MODELS
# ==========================================

# Full model includes diagnosis
full_model <- ~ age_scaled + PMI_scaled +
  brain_pH_scaled + diagnosis

# Reduced model excludes diagnosis
reduced_model <- ~ age_scaled + PMI_scaled +
  brain_pH_scaled

# Check design matrix
design_matrix <- model.matrix(
  full_model,
  data = metadata_model
)

# Check whether the model matrix has full rank
stopifnot(
  qr(design_matrix)$rank == ncol(design_matrix)
)


# ==========================================
# 10. CREATE DESEQ2 OBJECT
# ==========================================

dds <- DESeqDataSetFromMatrix(
  countData = counts_model,
  colData = metadata_model,
  design = full_model
)


# ==========================================
# 11. DIFFERENTIAL EXPRESSION ANALYSIS
# LIKELIHOOD RATIO TEST (LRT)
# ==========================================

dds_lrt <- DESeq(
  dds,
  test = "LRT",
  reduced = reduced_model
)

# Check coefficient names
resultsNames(dds_lrt)

# Get LRT results; log2FoldChange represents Schizophrenia vs Control
res_lrt <- results(
  dds_lrt,
  name = "diagnosis_Schizophrenia_vs_Control",
  alpha = 0.05,
  pAdjustMethod = "BH"
)

# Order results by adjusted p-value
res_ordered <- res_lrt[
  order(res_lrt$padj),
]


# ==========================================
# 12. COUNT SIGNIFICANT GENES
# ==========================================

# Total significant genes
total_significant <- sum(
  res_lrt$padj < 0.05,
  na.rm = TRUE
)

# Genes with higher expression in Schizophrenia
upregulated <- sum(
  res_lrt$padj < 0.05 &
    res_lrt$log2FoldChange > 0,
  na.rm = TRUE
)

# Genes with lower expression in Schizophrenia
downregulated <- sum(
  res_lrt$padj < 0.05 &
    res_lrt$log2FoldChange < 0,
  na.rm = TRUE
)

# Display results
total_significant
upregulated
downregulated

# Display top 10 genes
head(res_ordered, 10)


# ==========================================
# 13. CREATE RESULTS FOLDER
# ==========================================

dir.create(
  "results",
  showWarnings = FALSE
)

# Save differential expression results
write.csv(
  as.data.frame(res_ordered),
  "results/Part3_LRT_results.csv",
  row.names = TRUE
)


# ==========================================
# 14. CREATE MA-PLOT
# ==========================================

png(
  "results/Part3_LRT_MA_plot.png",
  width = 1200,
  height = 900
)

plotMA(
  res_lrt,
  main = "Schizophrenia vs Control - AnCg (LRT)"
)

dev.off()


# ==========================================
# 15. CREATE RESULTS SUMMARY
# ==========================================

results_summary <- data.frame(
  Comparison = "Schizophrenia vs Control",
  Brain_region = "AnCg",
  Statistical_test = "Likelihood Ratio Test",
  Total_samples = ncol(counts_model),
  Schizophrenia_samples = sum(
    metadata_model$diagnosis == "Schizophrenia"
  ),
  Control_samples = sum(
    metadata_model$diagnosis == "Control"
  ),
  Genes_before_filtering = nrow(counts_model_raw),
  Genes_after_filtering = nrow(counts_model),
  Significant_genes = total_significant,
  Higher_expression = upregulated,
  Lower_expression = downregulated
)

# Display summary
print(results_summary)

# Save summary
write.csv(
  results_summary,
  "results/Part3_LRT_summary.csv",
  row.names = FALSE
)


# ==========================================
# 16. SAVE DESEQ2 OBJECT
# ==========================================

saveRDS(
  dds_lrt,
  "results/Part3_DESeq2_LRT.rds"
)


# ==========================================
# 17. CHECK SAVED FILES
# ==========================================

file.exists("results/Part3_LRT_results.csv")
file.exists("results/Part3_LRT_MA_plot.png")
file.exists("results/Part3_LRT_summary.csv")
file.exists("results/Part3_DESeq2_LRT.rds")
```