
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

### PART 2 + sex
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
      "brain_pH",
      "sex"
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
  Brain_pH = metadata_part2$brain_pH,
  sex = metadata_part2$sex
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
    Brain_pH_scaled + 
    sex,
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