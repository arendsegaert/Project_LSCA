
# ==========================================
# PART 1: DATA EXPLORATION AND QUALITY CONTROL
# ==========================================


# ==========================================
# 1. DATA EXPLORATION AND QUALITY CONTROL
# ==========================================

# Load packages
library(ggplot2)
library(DESeq2)
library(readr)


# Load metadata and gene expression counts
#metadata <- read_csv("github/data/GSE80655_metadata.csv")
metadata <- read_csv(
  "github/data/GSE80655_metadata.csv"
) |> as.data.frame()

counts <- read.csv(
  "github/data/GSE80655_counts.csv",
  row.names = 1,
  check.names = FALSE
)

# Convert counts to a matrix
counts <- as.matrix(counts)

# Check dimensions
dim(metadata)
dim(counts)

# Check data types
str(metadata)

# Convert categorical variables to factors
metadata$brain_region <- as.factor(metadata$brain_region)
metadata$diagnosis <- as.factor(metadata$diagnosis)
metadata$sex <- as.factor(metadata$sex)
metadata$ethnicity <- as.factor(metadata$ethnicity)
metadata$donor_id <- as.factor(metadata$donor_id)

# Check updated data types
str(metadata)

# Verify that sample names and order match
stopifnot(
  identical(metadata$description, colnames(counts))
)

# Check missing values
colSums(is.na(metadata))
sum(is.na(counts))
metadata[
  !complete.cases(metadata),
]

# Check unique donors
length(unique(metadata$donor_id))

# Check diagnosis distribution
table(metadata$diagnosis)

# Check brain region distribution
table(metadata$brain_region)

# Check sex distribution
table(metadata$sex)

# Check ethnicity distribution
table(metadata$ethnicity)

# Check sample distribution per diagnosis and brain region
table(metadata$diagnosis, metadata$brain_region)

# Check age, PMI and brain pH
summary(metadata$age)
summary(metadata$PMI)
summary(metadata$brain_pH)

# Verify that counts are non-negative integers
stopifnot(
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == round(counts))
)



# ==========================================
# 2. LIBRARY SIZE AND GENE EXPRESSION QC
# ==========================================

# Calculate library sizes
library_size <- colSums(counts)

# Summary of library sizes
summary(library_size)

# Plot library sizes
boxplot(
  library_size / 1e6,
  main = "Library sizes per sample",
  ylab = "Millions of reads",
  col = "lightblue"
)

# Distribution of total gene counts
hist(
  log10(rowSums(counts) + 1),
  breaks = 50,
  main = "Distribution of total gene counts",
  xlab = "Log10(total counts + 1)",
  col = "steelblue"
)

# Count genes with zero expression
sum(rowSums(counts) == 0)

# Calculate the number of detected genes per sample
detected_genes <- colSums(counts > 0)

# Summary of detected genes
summary(detected_genes)

# Plot detected genes per sample
boxplot(
  detected_genes,
  main = "Number of detected genes per sample",
  ylab = "Number of genes",
  col = "lightblue"
)


# ==========================================
# 3. FILTERING LOW-EXPRESSED GENES
# ==========================================

# Number of genes before filtering
nrow(counts)

# Keep genes with at least 10 counts
# in at least 10 samples
keep <- rowSums(counts >= 10) >= 10

# Create filtered count matrix
counts_filtered <- counts[keep, , drop = FALSE]

# Check dimensions after filtering
dim(counts_filtered)

# Calculate number of removed genes
sum(!keep)

# Calculate percentage of removed genes
round(sum(!keep) / nrow(counts) * 100, 2)

# Summarize filtering results
filtering_summary <- data.frame(
  Original_genes = nrow(counts),
  Retained_genes = nrow(counts_filtered),
  Removed_genes = sum(!keep),
  Percentage_removed = round(
    sum(!keep) / nrow(counts) * 100, 2
  )
)

# Display filtering summary
filtering_summary


# ==========================================
# 4. DESEQ2 NORMALIZATION AND VST
# ==========================================

# Assign sample names as metadata row names
rownames(metadata) <- metadata$description

# Create DESeq2 dataset for exploratory analysis
dds_explore <- DESeqDataSetFromMatrix(
  countData = counts_filtered,
  colData = metadata,
  design = ~ 1
)

# Estimate size factors
dds_explore <- estimateSizeFactors(dds_explore)

# Inspect normalization factors
summary(sizeFactors(dds_explore))

# Extract normalized counts
normalized_counts <- DESeq2::counts(
  dds_explore,
  normalized = TRUE
)

# Perform variance stabilizing transformation
vsd_explore <- varianceStabilizingTransformation(
  dds_explore,
  blind = TRUE
)

# Extract variance-stabilized expression matrix
vst_counts <- assay(vsd_explore)

# Check dimensions
dim(normalized_counts)
dim(vst_counts)

# Inspect normalized and transformed expression
normalized_counts[1:5, 1:5]
vst_counts[1:5, 1:5]


# ==========================================
# 5. NORMALIZATION QUALITY CONTROL
# ==========================================

# Calculate expression densities before and after normalization
raw_density <- apply(
  log2(counts_filtered + 1),
  2,
  density
)

normalized_density <- apply(
  log2(normalized_counts + 1),
  2,
  density
)

# Set common axis limits
x_limits <- range(
  sapply(raw_density, function(d) d$x),
  sapply(normalized_density, function(d) d$x)
)

y_limits <- c(
  0,
  max(
    sapply(raw_density, function(d) max(d$y)),
    sapply(normalized_density, function(d) max(d$y))
  )
)

# Display plots side by side
par(mfrow = c(1, 2))

# Raw gene expression
plot(
  raw_density[[1]],
  main = "Before normalization",
  xlab = "Log2(raw counts + 1)",
  xlim = x_limits,
  ylim = y_limits,
  col = "grey70"
)

for (d in raw_density) {
  lines(d, col = adjustcolor("steelblue", alpha.f = 0.1))
}

# Normalized gene expression
plot(
  normalized_density[[1]],
  main = "After normalization",
  xlab = "Log2(normalized counts + 1)",
  xlim = x_limits,
  ylim = y_limits,
  col = "grey70"
)

for (d in normalized_density) {
  lines(d, col = adjustcolor("steelblue", alpha.f = 0.1))
}

# Reset plotting layout
par(mfrow = c(1, 1))


# ==========================================
# 6. PCA ANALYSIS
# ==========================================

# Perform PCA on variance-stabilized expression
pca <- prcomp(
  t(vst_counts),
  center = TRUE,
  scale. = FALSE
)

# Calculate explained variance
variance_explained <- pca$sdev^2 / sum(pca$sdev^2)

# Display variance explained by first five PCs
round(variance_explained[1:5] * 100, 2)

# Prepare PCA data
pca_data <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  diagnosis = metadata$diagnosis,
  brain_region = metadata$brain_region,
  sex = metadata$sex,
  age = metadata$age,
  PMI = metadata$PMI,
  brain_pH = metadata$brain_pH
)

# Create axis labels
pc1_label <- paste0(
  "PC1 (",
  round(variance_explained[1] * 100, 1),
  "%)"
)

pc2_label <- paste0(
  "PC2 (",
  round(variance_explained[2] * 100, 1),
  "%)"
)

# PCA colored by diagnosis
ggplot(
  pca_data,
  aes(x = PC1, y = PC2, color = diagnosis)
) +
  geom_point(size = 2, alpha = 0.7) +
  labs(
    title = "PCA of gene expression by diagnosis",
    x = pc1_label,
    y = pc2_label
  ) +
  theme_minimal()

# PCA colored by brain region
ggplot(
  pca_data,
  aes(x = PC1, y = PC2, color = brain_region)
) +
  geom_point(size = 2, alpha = 0.7) +
  labs(
    title = "PCA of gene expression by brain region",
    x = pc1_label,
    y = pc2_label
  ) +
  theme_minimal()

# PCA colored by sex
ggplot(
  pca_data,
  aes(x = PC1, y = PC2, color = sex)
) +
  geom_point(size = 2, alpha = 0.7) +
  labs(
    title = "PCA of gene expression by sex",
    x = pc1_label,
    y = pc2_label
  ) +
  theme_minimal()

# PCA colored by age
ggplot(
  pca_data,
  aes(x = PC1, y = PC2, color = age)
) +
  geom_point(size = 2, alpha = 0.7) +
  labs(
    title = "PCA of gene expression by age",
    x = pc1_label,
    y = pc2_label
  ) +
  theme_minimal()

# PCA colored by PMI
ggplot(
  pca_data,
  aes(x = PC1, y = PC2, color = PMI)
) +
  geom_point(size = 2, alpha = 0.7) +
  labs(
    title = "PCA of gene expression by PMI",
    x = pc1_label,
    y = pc2_label
  ) +
  theme_minimal()

# PCA colored by brain pH
ggplot(
  pca_data,
  aes(x = PC1, y = PC2, color = brain_pH)
) +
  geom_point(size = 2, alpha = 0.7) +
  labs(
    title = "PCA of gene expression by brain pH",
    x = pc1_label,
    y = pc2_label
  ) +
  theme_minimal()


# ==========================================
# 7. SAVE PART 1 RESULTS
# ==========================================

# Create results folder if it does not exist
dir.create("results", showWarnings = FALSE)

# Save filtering summary
write.csv(
  filtering_summary,
  "results/filtering_summary.csv",
  row.names = FALSE
)

# Save normalized expression data
write.csv(
  normalized_counts,
  "results/DESeq2_normalized_counts.csv"
)

# Save variance-stabilized expression data
write.csv(
  vst_counts,
  "results/VST_expression.csv"
)

# Save exploratory DESeq2 object
saveRDS(
  dds_explore,
  "results/DESeq2_exploration.rds"
)

# Save VST object
saveRDS(
  vsd_explore,
  "results/VST_exploration.rds"
)

# Save PCA results
saveRDS(
  pca,
  "results/PCA.rds"
)

# Save PCA data
write.csv(
  pca_data,
  "results/PCA_data.csv",
  row.names = TRUE
)

# Save R session information
capture.output(
  sessionInfo(),
  file = "results/sessionInfo_Part1.txt"
)

### PART 2

# ==========================================
# 1. SELECTION OF RELEVANT SAMPLES
# ==========================================

# Check available categories
levels(metadata$diagnosis)
levels(metadata$brain_region)

# Select relevant samples
metadata_part2 <- subset(
  metadata,
  brain_region == "AnCg" &
    diagnosis %in% c("Bipolar Disorder", "Control")
)

# Remove unused factor levels
metadata_part2 <- droplevels(metadata_part2)

# Check dimensions
dim(metadata_part2)

# Check diagnosis distribution
table(metadata_part2$diagnosis)

# Check brain region distribution
table(metadata_part2$brain_region)

# Inspect selected metadata
head(metadata_part2)

# ==========================================
# 2. HANDLING MISSING VALUES
# ==========================================

# Check missing values in the selected metadata
colSums(is.na(metadata_part2))

# Verify that all model variables are complete
stopifnot(
  !anyNA(metadata_part2[, c("diagnosis", "age", "brain_pH")])
)
# ==========================================
# 3. PREPARATION OF METADATA
# ==========================================

# Set healthy controls as the reference group
metadata_part2$diagnosis <- relevel(
  metadata_part2$diagnosis,
  ref = "Control"
)

# Check diagnosis levels
levels(metadata_part2$diagnosis)

# Check variable types
str(metadata_part2)

# Verify that age and brain pH are numeric
is.numeric(metadata_part2$age)
is.numeric(metadata_part2$brain_pH)

# Check the number of unique donors
length(unique(metadata_part2$donor_id))

# Check for duplicated donors
anyDuplicated(metadata_part2$donor_id)

# ==========================================
# 4. SELECTION OF RAW GENE EXPRESSION COUNTS
# ==========================================

# Select corresponding raw gene expression counts
counts_part2 <- counts[
  , metadata_part2$description,
  drop = FALSE
]

# Check dimensions
dim(counts_part2)

# Assign sample names as metadata row names
rownames(metadata_part2) <- metadata_part2$description

# Verify that sample names and order match
stopifnot(
  identical(
    colnames(counts_part2),
    rownames(metadata_part2)
  )
)

# Verify that counts are raw non-negative integers
stopifnot(
  all(is.finite(counts_part2)),
  all(counts_part2 >= 0),
  all(counts_part2 == round(counts_part2))
)

# Inspect the selected count matrix
counts_part2[1:5, 1:5]

# ==========================================
# 5. IDENTIFICATION OF CACNA1C
# ==========================================

# Define the Ensembl ID of CACNA1C
gene_id <- "ENSG00000151067"

# Check whether CACNA1C is present
gene_id %in% rownames(counts_part2)

# Verify that CACNA1C is present
stopifnot(gene_id %in% rownames(counts_part2))

# Inspect raw CACNA1C expression counts
counts_part2[gene_id, ]

# Summarize raw CACNA1C expression
summary(counts_part2[gene_id, ])

# Number of samples with detectable expression
sum(counts_part2[gene_id, ] > 0)

# Number of samples without detectable expression
sum(counts_part2[gene_id, ] == 0)

# Check whether CACNA1C passed Part 1 filtering
gene_id %in% rownames(counts_filtered)

# Summarize expression per diagnostic group
tapply(
  counts_part2[gene_id, ],
  metadata_part2$diagnosis,
  summary
)

# ==========================================
# 6. EXPLORATORY ANALYSIS OF COVARIATES
# ==========================================

# Summarize age per diagnostic group
tapply(
  metadata_part2$age,
  metadata_part2$diagnosis,
  summary
)

# Summarize brain pH per diagnostic group
tapply(
  metadata_part2$brain_pH,
  metadata_part2$diagnosis,
  summary
)

# Visualize age distribution per diagnosis
ggplot(
  metadata_part2,
  aes(x = diagnosis, y = age, fill = diagnosis)
) +
  geom_boxplot(
    alpha = 0.7,
    outlier.shape = NA
  ) +
  geom_jitter(width = 0.1, size = 2, alpha = 0.7) +
  scale_fill_manual(
    values = c(
      "Control" = "grey70",
      "Bipolar Disorder" = "steelblue"
    )
  ) +
  labs(
    title = "Age distribution by diagnosis",
    x = "Diagnosis",
    y = "Age (years)"
  ) +
  theme_classic() +
  theme(legend.position = "none")

# Visualize brain pH distribution per diagnosis
ggplot(
  metadata_part2,
  aes(x = diagnosis, y = brain_pH, fill = diagnosis)
) +
  geom_boxplot(
    alpha = 0.7,
    outlier.shape = NA
  ) +
  geom_jitter(width = 0.1, size = 2, alpha = 0.7) +
  scale_fill_manual(
    values = c(
      "Control" = "grey70",
      "Bipolar Disorder" = "steelblue"
    )
  ) +
  labs(
    title = "Brain pH distribution by diagnosis",
    x = "Diagnosis",
    y = "Brain pH"
  ) +
  theme_classic() +
  theme(legend.position = "none")

# Calculate Spearman correlation between covariates
cor(
  metadata_part2$age,
  metadata_part2$brain_pH,
  method = "spearman"
)

# Visualize the relationship between age and brain pH
ggplot(
  metadata_part2,
  aes(x = age, y = brain_pH, color = diagnosis)
) +
  geom_point(size = 3, alpha = 0.7) +
  labs(
    title = "Relationship between age and brain pH",
    x = "Age (years)",
    y = "Brain pH",
    color = "Diagnosis"
  ) +
  theme_classic()

# ==========================================
# 7. CREATION OF THE DESEQ2 DATASET
# ==========================================

# Standardize continuous covariates
metadata_part2$age_scaled <- as.numeric(
  scale(metadata_part2$age)
)

metadata_part2$brain_pH_scaled <- as.numeric(
  scale(metadata_part2$brain_pH)
)

# Rename diagnosis levels
metadata_part2$diagnosis <- factor(
  metadata_part2$diagnosis,
  levels = c("Control", "Bipolar Disorder"),
  labels = c("CTRL", "BD")
)

# Check diagnosis levels
levels(metadata_part2$diagnosis)

# Define the full statistical model
full_model <- ~ age_scaled + brain_pH_scaled + diagnosis

# Define the reduced statistical model
reduced_model <- ~ age_scaled + brain_pH_scaled

# Create the design matrix
design_matrix <- model.matrix(
  full_model,
  data = metadata_part2
)

# Inspect the design matrix
head(design_matrix)

# Check dimensions
dim(design_matrix)

# Verify that the design matrix has full rank
stopifnot(
  qr(design_matrix)$rank == ncol(design_matrix)
)

# Create DESeq2 dataset
dds_part2 <- DESeqDataSetFromMatrix(
  countData = counts_part2,
  colData = metadata_part2,
  design = full_model
)

# Inspect the DESeq2 dataset
dds_part2

# Check statistical design
design(dds_part2)


# ==========================================
# 8. LIKELIHOOD RATIO TEST
# ==========================================

# Perform differential gene expression analysis
# using the likelihood ratio test
dds_part2 <- DESeq(
  dds_part2,
  test = "LRT",
  reduced = reduced_model
)

# Inspect estimated normalization factors
summary(sizeFactors(dds_part2))

# Inspect model coefficients
resultsNames(dds_part2)

# Inspect the fitted DESeq2 object
dds_part2

# ==========================================
# 9. EXTRACTION OF STATISTICAL RESULTS
# ==========================================

# Extract differential expression results
res_part2 <- results(
  dds_part2,
  name = "diagnosis_BD_vs_CTRL",
  alpha = 0.05,
  pAdjustMethod = "BH"
)

# Summarize differential expression results
summary(res_part2)

# Inspect available model metadata
names(mcols(dds_part2))

# Check convergence of full and reduced models
full_converged <- mcols(dds_part2)$fullBetaConv

reduced_converged <- mcols(dds_part2)$reducedBetaConv

# Verify availability of convergence information
stopifnot(
  is.logical(full_converged),
  is.logical(reduced_converged),
  length(full_converged) == nrow(dds_part2),
  length(reduced_converged) == nrow(dds_part2)
)

# Identify genes for which both models converged
converged <- full_converged & reduced_converged

# Number of non-convergent genes
sum(!converged, na.rm = TRUE)

# Number of genes with unknown convergence status
sum(is.na(converged))

# Check convergence for CACNA1C
gene_index <- match(gene_id, rownames(dds_part2))

full_converged[gene_index]
reduced_converged[gene_index]

stopifnot(isTRUE(converged[gene_index]))

# Extract CACNA1C results
CACNA1C_results <- res_part2[gene_id, ]

# Display CACNA1C results
CACNA1C_results

# ==========================================
# 10. EFFECT SIZE AND CONFIDENCE INTERVAL
# ==========================================

# Extract log2 fold change
log2FC <- CACNA1C_results$log2FoldChange

# Extract standard error
SE <- CACNA1C_results$lfcSE

# Calculate fold change
fold_change <- 2^log2FC

# Calculate percentage change
percentage_change <- (fold_change - 1) * 100

# Calculate approximate 95% confidence interval
lower_CI <- log2FC - 1.96 * SE
upper_CI <- log2FC + 1.96 * SE

# Convert confidence interval to fold change
lower_FC <- 2^lower_CI
upper_FC <- 2^upper_CI

# Convert confidence interval to percentage change
lower_percentage <- (lower_FC - 1) * 100
upper_percentage <- (upper_FC - 1) * 100

# Create summary table
CACNA1C_summary <- data.frame(
  Gene = "CACNA1C",
  Ensembl_ID = gene_id,
  N_CTRL = sum(metadata_part2$diagnosis == "CTRL"),
  N_BD = sum(metadata_part2$diagnosis == "BD"),
  BaseMean = CACNA1C_results$baseMean,
  Log2FoldChange = log2FC,
  Standard_Error = SE,
  FoldChange = fold_change,
  PercentageChange = percentage_change,
  Lower_CI = lower_CI,
  Upper_CI = upper_CI,
  Lower_FC = lower_FC,
  Upper_FC = upper_FC,
  Lower_Percentage = lower_percentage,
  Upper_Percentage = upper_percentage,
  LRT_statistic = CACNA1C_results$stat,
  P_value = CACNA1C_results$pvalue,
  Adjusted_P_value = CACNA1C_results$padj
)

# Display summary table
print(CACNA1C_summary)

# ==========================================
# 11. VISUALIZATION OF RESULTS
# ==========================================

# Perform variance stabilizing transformation
vsd_part2 <- varianceStabilizingTransformation(
  dds_part2,
  blind = FALSE
)

# Create dataset for visualization
CACNA1C_data <- data.frame(
  Sample = rownames(metadata_part2),
  Diagnosis = metadata_part2$diagnosis,
  Age = metadata_part2$age,
  Brain_pH = metadata_part2$brain_pH,
  Expression = as.numeric(
    assay(vsd_part2)[gene_id, ]
  )
)

# Inspect visualization dataset
head(CACNA1C_data)

# Summarize expression per diagnostic group
tapply(
  CACNA1C_data$Expression,
  CACNA1C_data$Diagnosis,
  summary
)

# Create boxplot of CACNA1C expression
CACNA1C_plot <- ggplot(
  CACNA1C_data,
  aes(
    x = Diagnosis,
    y = Expression,
    fill = Diagnosis
  )
) +
  geom_boxplot(
    alpha = 0.7,
    outlier.shape = NA,
    width = 0.5
  ) +
  geom_jitter(
    width = 0.12,
    size = 2,
    alpha = 0.7
  ) +
  scale_fill_manual(
    values = c(
      "CTRL" = "grey70",
      "BD" = "steelblue"
    )
  ) +
  labs(
    title = "CACNA1C expression in the AnCg",
    subtitle = paste(
      "Covariate-adjusted LRT p-value =",
      round(CACNA1C_results$pvalue, 3)
    ),
    x = "Diagnosis",
    y = "Variance-stabilized expression"
  ) +
  theme_classic() +
  theme(legend.position = "none")

# Display boxplot
CACNA1C_plot

# Prepare data for the adjusted effect plot
effect_data <- data.frame(
  Gene = "CACNA1C",
  Log2FoldChange = log2FC,
  Lower_CI = lower_CI,
  Upper_CI = upper_CI
)

# Create adjusted effect plot
effect_plot <- ggplot(
  effect_data,
  aes(x = Gene, y = Log2FoldChange)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_errorbar(
    aes(
      ymin = Lower_CI,
      ymax = Upper_CI
    ),
    width = 0.15,
    linewidth = 0.8
  ) +
  geom_point(
    size = 4,
    color = "steelblue"
  ) +
  coord_flip() +
  labs(
    title = "Adjusted CACNA1C expression difference",
    subtitle = "Adjusted for age and brain pH",
    x = NULL,
    y = "Log2 fold change (BD vs CTRL)",
    caption = "Error bars represent the approximate 95% Wald confidence interval"
  ) +
  theme_classic()

# Display adjusted effect plot
effect_plot

# ==========================================
# 12. FINAL MODEL QUALITY CONTROL
# ==========================================

# Extract Cook's distances for CACNA1C
CACNA1C_cooks <- assay(
  dds_part2, "cooks"
)[gene_id, ]

# Calculate Cook's distance threshold
p <- ncol(design_matrix)
m <- ncol(dds_part2)

cooks_cutoff <- qf(0.99, p, m - p)

# Display threshold
cooks_cutoff

# Summarize Cook's distances
summary(CACNA1C_cooks)

# Create dataset for visualization
cooks_data <- data.frame(
  Sample = colnames(dds_part2),
  Diagnosis = metadata_part2$diagnosis,
  CooksDistance = as.numeric(CACNA1C_cooks)
)

# Identify potentially influential samples
influential_samples <- subset(
  cooks_data,
  CooksDistance > cooks_cutoff
)

# Display potentially influential samples
influential_samples

# Count potentially influential samples
nrow(influential_samples)

# Display the five most influential samples
head(
  cooks_data[
    order(cooks_data$CooksDistance, decreasing = TRUE),
  ],
  5
)

# Visualize Cook's distances
cooks_plot <- ggplot(
  cooks_data,
  aes(
    x = Diagnosis,
    y = CooksDistance,
    color = Diagnosis
  )
) +
  geom_jitter(
    width = 0.15,
    size = 2.5,
    alpha = 0.8
  ) +
  geom_hline(
    yintercept = cooks_cutoff,
    linetype = "dashed",
    color = "red"
  ) +
  scale_color_manual(
    values = c(
      "CTRL" = "grey50",
      "BD" = "steelblue"
    )
  ) +
  labs(
    title = "Cook's distances for CACNA1C",
    subtitle = "Assessment of influential observations",
    x = "Diagnosis",
    y = "Cook's distance",
    caption = "Red dashed line indicates the diagnostic threshold"
  ) +
  theme_classic() +
  theme(legend.position = "none")

# Display Cook's distance plot
cooks_plot

# ==========================================
# 13. SAVE RESULTS
# ==========================================

# Create output directory for Part 2
dir.create(
  "results/Part2",
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------
# 13.1. Save statistical results
# ------------------------------------------

# Save CACNA1C statistical summary
write.csv(
  CACNA1C_summary,
  "results/Part2/CACNA1C_summary.csv",
  row.names = FALSE
)

# Save differential expression results for all genes
write.csv(
  as.data.frame(res_part2),
  "results/Part2/DESeq2_results.csv"
)

# Save selected sample metadata
write.csv(
  metadata_part2,
  "results/Part2/metadata_part2.csv"
)

# Save variance-stabilized CACNA1C expression
write.csv(
  CACNA1C_data,
  "results/Part2/CACNA1C_VST_expression.csv",
  row.names = FALSE
)

# Save Cook's distances
write.csv(
  cooks_data,
  "results/Part2/CACNA1C_Cooks_distance.csv",
  row.names = FALSE
)

# ------------------------------------------
# 13.2. Save R objects
# ------------------------------------------

# Save fitted DESeq2 object
saveRDS(
  dds_part2,
  "results/Part2/dds_part2.rds"
)

# Save variance-stabilized object
saveRDS(
  vsd_part2,
  "results/Part2/vsd_part2.rds"
)

# ------------------------------------------
# 13.3. Save visualizations
# ------------------------------------------

# Save CACNA1C expression boxplot
ggsave(
  filename = "results/Part2/CACNA1C_boxplot.png",
  plot = CACNA1C_plot,
  width = 7,
  height = 6,
  dpi = 300,
  bg = "white"
)

# Save adjusted effect plot
ggsave(
  filename = "results/Part2/CACNA1C_effect_plot.png",
  plot = effect_plot,
  width = 8,
  height = 4,
  dpi = 300,
  bg = "white"
)

# Save Cook's distance plot
ggsave(
  filename = "results/Part2/CACNA1C_Cooks_plot.png",
  plot = cooks_plot,
  width = 7,
  height = 6,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------
# 13.4. Save session information
# ------------------------------------------

# Save R and package version information
capture.output(
  sessionInfo(),
  file = "results/Part2/session_info.txt"
)

# ------------------------------------------
# 13.5. Verify saved files
# ------------------------------------------

# List all saved Part 2 files
list.files("results/Part2")

# Count saved files
length(list.files("results/Part2"))

# Display current working directory
getwd()

### PART 2 NIEUW
# Research question: Does the expression of CACNA1C differ between Bipolar Disorder patients and healthy controls in the anterior cingulate cortex (AnCg),after adjusting for age and brain pH?
# ==========================================

# ==========================================
# 1. LOAD REQUIRED PACKAGES
# ==========================================

library(DESeq2)
library(ggplot2)
library(dplyr)

# ==========================================
# 2. SELECT RELEVANT SAMPLES
# ==========================================

# Select AnCg samples from Bipolar Disorder
# and Control groups

metadata_part2 <- subset(
  metadata,
  brain_region == "AnCg" &
    diagnosis %in% c(
      "Control",
      "Bipolar Disorder"
    )
)

# Remove unused factor levels

metadata_part2 <- droplevels(
  metadata_part2
)

# Check sample distribution

table(metadata_part2$diagnosis)
table(metadata_part2$brain_region)

# ==========================================
# 3. HANDLE MISSING VALUES
# ==========================================

# Remove samples with missing values in model variables

metadata_part2 <- metadata_part2[
  complete.cases(
    metadata_part2[, c(
      "diagnosis",
      "age",
      "brain_pH"
    )]
  ),
]

metadata_part2 <- droplevels(
  metadata_part2
)

# Verify completeness

colSums(is.na(metadata_part2))

# ==========================================
# 4. PREPARE METADATA
# ==========================================

# Set Control as reference group

metadata_part2$diagnosis <- factor(
  metadata_part2$diagnosis,
  levels = c(
    "Control",
    "Bipolar Disorder"
  )
)

# Set sample IDs as row names

rownames(metadata_part2) <-
  metadata_part2$description

# Check variable types

str(metadata_part2)

# Verify age and brain pH are numeric

is.numeric(metadata_part2$age)
is.numeric(metadata_part2$brain_pH)

# ==========================================
# 5. EXTRACT CACNA1C EXPRESSION
# ==========================================

# CACNA1C Ensembl identifier

gene_id <- "ENSG00000151067"

# Verify gene presence

stopifnot(
  gene_id %in% rownames(vst_counts)
)

# Extract expression values

cacna1c_expression <- as.numeric(
  vst_counts[
    gene_id,
    metadata_part2$description
  ]
)

# ==========================================
# 6. CREATE ANALYSIS DATASET
# ==========================================

analysis_df <- data.frame(
  Sample = metadata_part2$description,
  Expression = cacna1c_expression,
  Diagnosis = metadata_part2$diagnosis,
  Age = metadata_part2$age,
  Brain_pH = metadata_part2$brain_pH
)

# Check dataset

head(analysis_df)

# ==========================================
# 7. EXPLORE COVARIATES
# ==========================================

# Summary statistics

tapply(
  analysis_df$Age,
  analysis_df$Diagnosis,
  summary
)

tapply(
  analysis_df$Brain_pH,
  analysis_df$Diagnosis,
  summary
)

# Correlation between covariates

cor(
  analysis_df$Age,
  analysis_df$Brain_pH,
  method = "spearman"
)

# ==========================================
# 8. VISUALIZE COVARIATES
# ==========================================

# Age by diagnosis

ggplot(
  analysis_df,
  aes(
    x = Diagnosis,
    y = Age,
    fill = Diagnosis
  )
) +
  geom_boxplot(
    alpha = 0.7,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    alpha = 0.7
  ) +
  theme_classic() +
  theme(
    legend.position = "none"
  ) +
  labs(
    title = "Age distribution by diagnosis",
    y = "Age (years)"
  )

# Brain pH by diagnosis

ggplot(
  analysis_df,
  aes(
    x = Diagnosis,
    y = Brain_pH,
    fill = Diagnosis
  )
) +
  geom_boxplot(
    alpha = 0.7,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    alpha = 0.7
  ) +
  theme_classic() +
  theme(
    legend.position = "none"
  ) +
  labs(
    title = "Brain pH distribution by diagnosis",
    y = "Brain pH"
  )

# ==========================================
# 9. STANDARDIZE CONTINUOUS COVARIATES
# ==========================================

analysis_df$Age_scaled <-
  as.numeric(
    scale(analysis_df$Age)
  )

analysis_df$Brain_pH_scaled <-
  as.numeric(
    scale(analysis_df$Brain_pH)
  )

# ==========================================
# 10. FIT MULTIPLE LINEAR REGRESSION
# ==========================================

model <- lm(
  Expression ~
    Diagnosis +
    Age_scaled +
    Brain_pH_scaled,
  data = analysis_df
)

# Model summary

summary(model)

# 95% confidence intervals

confint(model)

# ==========================================
# 11. EXTRACT DIAGNOSIS EFFECT
# ==========================================

diagnosis_result <- data.frame(
  Estimate =
    coef(model)[
      "DiagnosisBipolar Disorder"
    ],
  Lower_CI =
    confint(model)[
      "DiagnosisBipolar Disorder",
      1
    ],
  Upper_CI =
    confint(model)[
      "DiagnosisBipolar Disorder",
      2
    ],
  P_value =
    summary(model)$coefficients[
      "DiagnosisBipolar Disorder",
      4
    ]
)

print(diagnosis_result)

# ==========================================
# 12. MODEL DIAGNOSTICS; controle van assumpties van het model
# ==========================================

par(mfrow = c(2, 2))

plot(model)

par(mfrow = c(1, 1))

# ==========================================
# 13. VISUALIZATION OF CACNA1C EXPRESSION
# ==========================================

CACNA1C_plot <- ggplot(
  analysis_df,
  aes(
    x = Diagnosis,
    y = Expression,
    fill = Diagnosis
  )
) +
  geom_boxplot(
    alpha = 0.7,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    size = 2,
    alpha = 0.7
  ) +
  scale_fill_manual(
    values = c(
      "Control" = "grey70",
      "Bipolar Disorder" = "steelblue"
    )
  ) +
  labs(
    title = "CACNA1C expression in AnCg",
    subtitle = paste(
      "Linear model p-value =",
      signif(
        diagnosis_result$P_value,
        3
      )
    ),
    x = "Diagnosis",
    y = "VST-normalized expression"
  ) +
  theme_classic() +
  theme(
    legend.position = "none"
  )

CACNA1C_plot

# ==========================================
# 14. SAVE RESULTS
# ==========================================

write.csv(
  diagnosis_result,
  "github/results/Part2_CACNA1C_results.csv",
  row.names = FALSE
)

ggsave(
  filename =
    "github/results/Part2_CACNA1C_plot.png",
  plot = CACNA1C_plot,
  width = 7,
  height = 5,
  dpi = 300
)

# ==========================================
# 15. FINAL INTERPRETATION
# ==========================================

cat(
  "\nEstimate:",
  round(
    diagnosis_result$Estimate,
    3
  ),
  "\n95% CI:",
  round(
    diagnosis_result$Lower_CI,
    3
  ),
  "to",
  round(
    diagnosis_result$Upper_CI,
    3
  ),
  "\nP-value:",
  signif(
    diagnosis_result$P_value,
    3
  ),
  "\n"
)