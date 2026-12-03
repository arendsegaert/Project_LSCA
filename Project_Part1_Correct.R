
# ==========================================
# PART 1: DATA EXPLORATION AND QUALITY CONTROL
# ==========================================


# ==========================================
# 1. DATA EXPLORATION AND QUALITY CONTROL
# ==========================================

# Load packages
library(ggplot2)
library(DESeq2)

# Load metadata and gene expression counts
metadata <- read.csv("data/metadata.csv")

counts <- read.csv(
  "data/counts.csv",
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

