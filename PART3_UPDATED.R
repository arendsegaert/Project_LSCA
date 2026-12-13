
# ==========================================
# PART 3: DIFFERENTIAL GENE EXPRESSION
# Schizophrenia vs Control - AnCg
# ==========================================


# ==========================================
# 1. LOAD PACKAGES AND DATA
# ==========================================

library(DESeq2)
library(ggplot2)

# Load metadata
metadata <- read.csv(
  "data/metadata.csv"
)

# Load raw gene expression counts
counts <- read.csv(
  "data/counts.csv",
  row.names = 1,
  check.names = FALSE
)

# Convert counts to matrix
counts <- as.matrix(counts)

# Check count data
if (!is.numeric(counts)) {
  stop("The count matrix must contain numeric values.")
}

if (anyNA(counts) || any(!is.finite(counts))) {
  stop("The count matrix contains missing or non-finite values.")
}

if (any(counts < 0)) {
  stop("The count matrix contains negative values.")
}

if (any(counts %% 1 != 0)) {
  stop("The count matrix contains non-integer values.")
}

storage.mode(counts) <- "integer"

# Check dimensions
cat("Metadata dimensions:", dim(metadata), "\n")
cat("Count matrix dimensions:", dim(counts), "\n")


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
if (anyNA(metadata$description) ||
    anyDuplicated(metadata$description)) {
  stop("Sample descriptions contain missing or duplicate values.")
}

rownames(metadata) <- metadata$description

# Check whether metadata and count data contain the same samples
if (!setequal(rownames(metadata), colnames(counts))) {
  stop("Sample names in metadata and counts do not match.")
}

# Align metadata to count matrix
metadata <- metadata[colnames(counts), , drop = FALSE]

# Confirm sample alignment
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
  metadata[selected_samples, , drop = FALSE]
)

# Subset raw counts
counts_sub <- counts[
  ,
  rownames(metadata_sub),
  drop = FALSE
]

# Check diagnosis distribution
print(table(metadata_sub$diagnosis))

# Check sample numbers
cat("Selected samples:", nrow(metadata_sub), "\n")

# Check that both diagnosis groups are present
if (length(unique(metadata_sub$diagnosis)) != 2) {
  stop("Both Schizophrenia and Control samples are required.")
}

# Check dimensions
dim(metadata_sub)
dim(counts_sub)


# ==========================================
# 4. HANDLE MISSING VALUES
# ==========================================

# Check that age, PMI and brain_pH are numbers
numeric_variables <- c("age", "PMI", "brain_pH")

if (!all(vapply(
  metadata_sub[, numeric_variables, drop = FALSE],
  is.numeric,
  logical(1)
))) {
  stop("Age, PMI and brain_pH must be numeric variables.")
}

# Check missing values in age, PMI, brain_pH and sex
model_variables <- c("age", "PMI", "brain_pH", "sex")

print(colSums(is.na(
  metadata_sub[, model_variables, drop = FALSE]
)))

# Keep samples with complete data
complete_samples <- complete.cases(
  metadata_sub[, model_variables, drop = FALSE]
)

# Subset metadata
metadata_model <- droplevels(
  metadata_sub[complete_samples, , drop = FALSE]
)

# Subset raw counts
counts_model_raw <- counts_sub[
  ,
  complete_samples,
  drop = FALSE
]

# Check sample numbers
cat("Samples after removing missing values:",
    nrow(metadata_model), "\n")

# Check diagnosis distribution
print(table(metadata_model$diagnosis))

# Check that both groups still have samples
if (length(unique(metadata_model$diagnosis)) != 2) {
  stop("Both diagnosis groups must remain after removing missing values.")
}

# Check dimensions
dim(metadata_model)
dim(counts_model_raw)


# ==========================================
# 5. CHECK DONOR INDEPENDENCE
# ==========================================

# Check for missing donor IDs
if (any(is.na(metadata_model$donor_id))) {
  stop("Missing donor IDs found.")
}

# If duplicate donors exist, keep only the first sample per donor
if (anyDuplicated(metadata_model$donor_id)) {
  cat("Duplicate donor IDs found. Keeping one sample per donor.\n")
  keep_unique_donor <- !duplicated(metadata_model$donor_id)
  
  metadata_model <- droplevels(
    metadata_model[keep_unique_donor, , drop = FALSE]
  )
  
  counts_model_raw <- counts_model_raw[
    ,
    rownames(metadata_model),
    drop = FALSE
  ]
} else {
  cat("No duplicate donor IDs found. Each donor has one sample.\n")
}

# Count unique donors
number_unique_donors <- length(unique(metadata_model$donor_id))

# Print summary
cat("Number of samples:", nrow(metadata_model), "\n")
cat("Number of unique donors:", number_unique_donors, "\n")


# ==========================================
# 6. FILTER LOW-EXPRESSED GENES
# Independent of diagnosis groups
# ==========================================

# Filter low-expressed genes
# Retain genes with at least 10 counts
# in at least 10 samples
keep <- rowSums(counts_model_raw >= 10) >= 10

# Keep filtered genes
counts_model <- counts_model_raw[
  keep,
  ,
  drop = FALSE
]

# Count genes before and after filtering
genes_before_filtering <- nrow(counts_model_raw)
genes_after_filtering <- nrow(counts_model)
genes_removed <- sum(!keep)

# Calculate percentage of removed genes
percentage_removed <- round(
  genes_removed / genes_before_filtering * 100,
  2
)

cat("Genes before filtering:", genes_before_filtering, "\n")
cat("Genes after filtering:", genes_after_filtering, "\n")
cat("Genes removed:", genes_removed, "\n")
cat("Percentage removed:", percentage_removed, "%\n")

# Check that enough genes remain
if (genes_after_filtering < 20) {
  stop("Fewer than 20 genes remain after filtering.")
}


# ==========================================
# 7. STANDARDIZE COVARIATES
# ==========================================

# Check that covariates have variation
if (any(sapply(
  metadata_model[, numeric_variables, drop = FALSE],
  sd
) == 0)) {
  stop("At least one covariate has zero variance.")
}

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
print(levels(metadata_model$diagnosis))

# Check sample alignment
stopifnot(
  identical(rownames(metadata_model), colnames(counts_model))
)


# ==========================================
# 9. CREATE FULL AND REDUCED MODELS
# ==========================================

# Full model includes diagnosis
full_model <- ~ sex + age_scaled + PMI_scaled +
  brain_pH_scaled + diagnosis

# Reduced model excludes diagnosis
reduced_model <- ~ sex + age_scaled + PMI_scaled +
  brain_pH_scaled

# Check design matrix
design_matrix <- model.matrix(
  full_model,
  data = metadata_model
)

# Check whether the model matrix has full rank
if (qr(design_matrix)$rank != ncol(design_matrix)) {
  stop("The design matrix is not full rank.")
}

# Check number of samples relative to model parameters
if (nrow(design_matrix) <= ncol(design_matrix)) {
  stop("There are insufficient samples for the specified model.")
}


# ==========================================
# 10. CREATE DESEQ2 OBJECT
# ==========================================

dds <- DESeqDataSetFromMatrix(
  countData = counts_model,
  colData = metadata_model,
  design = full_model
)

# Check DESeq2 object
dds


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
print(resultsNames(dds_lrt))

# Check that the diagnosis coefficient exists
coefficient_name <- "diagnosis_Schizophrenia_vs_Control"

if (!coefficient_name %in% resultsNames(dds_lrt)) {
  stop("The expected diagnosis coefficient was not found.")
}

# Get LRT results
# LRT p-value tests whether adding diagnosis improves the model
# log2FoldChange represents Schizophrenia vs Control

res_lrt <- results(
  dds_lrt,
  name = coefficient_name,
  alpha = 0.05,
  pAdjustMethod = "BH"
)

# Order results by adjusted p-value
res_ordered <- res_lrt[
  order(res_lrt$padj, na.last = TRUE),
]

# Count genes with available LRT p-values
genes_with_pvalue <- sum(!is.na(res_lrt$pvalue))

cat("Genes included after filtering:", nrow(res_lrt), "\n")
cat("Genes with available p-values:", genes_with_pvalue, "\n")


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
cat("Total significant genes:", total_significant, "\n")
cat("Higher expression in Schizophrenia:", upregulated, "\n")
cat("Lower expression in Schizophrenia:", downregulated, "\n")

# Display top 10 genes
print(head(res_ordered, 10))


# ==========================================
# 13. CREATE RESULTS FOLDER
# ==========================================

dir.create(
  "results",
  showWarnings = FALSE,
  recursive = TRUE
)

# Convert results to data frame
res_ordered_df <- as.data.frame(res_ordered)

# Add gene IDs as a separate column
res_ordered_df$gene <- rownames(res_ordered_df)

# Put gene ID in first column
res_ordered_df <- res_ordered_df[
  ,
  c("gene", setdiff(names(res_ordered_df), "gene"))
]

# Save differential expression results
write.csv(
  res_ordered_df,
  "results/Part3_LRT_results.csv",
  row.names = FALSE
)


# ==========================================
# 14. CREATE MA-PLOT
# ==========================================

png(
  "results/Part3_LRT_MA_plot.png",
  width = 1200,
  height = 900,
  res = 150
)

plotMA(
  res_lrt,
  alpha = 0.05,
  main = "Schizophrenia vs Control - AnCg (LRT)"
)

dev.off()


# ==========================================
# 15. CREATE VOLCANO PLOT
# ==========================================

# Convert results to data frame
res_df <- as.data.frame(res_lrt)

# Add gene IDs
res_df$gene <- rownames(res_df)

# Remove genes with missing adjusted p-values
# or missing log2 fold changes
res_df <- res_df[
  !is.na(res_df$padj) &
    !is.na(res_df$log2FoldChange),
  ,
  drop = FALSE
]

# Avoid infinite values when adjusted p-values equal zero
res_df$neg_log10_padj <- -log10(
  pmax(res_df$padj, .Machine$double.xmin)
)

# Classify genes based on adjusted p-value
res_df$significance <- ifelse(
  res_df$padj < 0.05,
  "Significant",
  "Not significant"
)

res_df$significance <- factor(
  res_df$significance,
  levels = c("Not significant", "Significant")
)

# Create volcano plot
volcano_plot <- ggplot(
  res_df,
  aes(
    x = log2FoldChange,
    y = neg_log10_padj,
    color = significance
  )
) +
  geom_point(
    alpha = 0.65,
    size = 1.6
  ) +
  scale_color_manual(
    values = c(
      "Not significant" = "grey70",
      "Significant" = "red"
    )
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "black"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "black"
  ) +
  labs(
    title = "Schizophrenia vs Control - AnCg",
    subtitle = "Likelihood Ratio Test",
    x = "Log2 Fold Change",
    y = "-Log10 adjusted p-value",
    color = "Significance"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

# Display volcano plot
print(volcano_plot)

# Save volcano plot
ggsave(
  filename = "results/Part3_LRT_volcano_plot.png",
  plot = volcano_plot,
  width = 10,
  height = 7,
  dpi = 300
)


# ==========================================
# 16. CREATE RESULTS SUMMARY
# ==========================================

results_summary <- data.frame(
  Comparison = "Schizophrenia vs Control",
  Brain_region = "AnCg",
  Statistical_test = "Likelihood Ratio Test",
  Model = "sex + age + PMI + brain_pH + diagnosis",
  Total_samples = ncol(counts_model),
  Schizophrenia_samples = sum(
    metadata_model$diagnosis == "Schizophrenia"
  ),
  Control_samples = sum(
    metadata_model$diagnosis == "Control"
  ),
  Unique_donors = number_unique_donors,
  Genes_before_filtering = genes_before_filtering,
  Genes_after_filtering = genes_after_filtering,
  Genes_tested = nrow(counts_model),
  Genes_with_pvalue = genes_with_pvalue,
  Filter_criterion = "At least 10 counts in at least 10 samples",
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
# 17. SAVE DESEQ2 OBJECT AND RESULTS
# ==========================================

# Save DESeq2 object
saveRDS(
  dds_lrt,
  "results/Part3_DESeq2_LRT.rds"
)

# Save raw LRT results object
saveRDS(
  res_lrt,
  "results/Part3_LRT_results.rds"
)


# ==========================================
# 18. CHECK SAVED FILES
# ==========================================

files_to_check <- c(
  "results/Part3_LRT_results.csv",
  "results/Part3_LRT_results.rds",
  "results/Part3_LRT_MA_plot.png",
  "results/Part3_LRT_volcano_plot.png",
  "results/Part3_LRT_summary.csv",
  "results/Part3_DESeq2_LRT.rds"
)

file_status <- data.frame(
  File = files_to_check,
  Exists = file.exists(files_to_check)
)

print(file_status)

# Stop if any output file is missing
if (!all(file_status$Exists)) {
  warning("One or more output files were not created.")
} else {
  cat("All Part 3 output files were saved successfully.\n")
}
