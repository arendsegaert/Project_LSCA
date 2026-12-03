
# ==========================================
# PART 3: DIFFERENTIAL GENE EXPRESSION
# ==========================================


# ==========================================
# 1. LOAD DATA
# Based on Part 1
# ==========================================

# Load package
library(DESeq2)

# Load metadata
metadata <- read.csv("data/metadata.csv")

# Load raw gene expression counts
counts <- read.csv(
  "data/counts.csv",
  row.names = 1,
  check.names = FALSE
)

# Convert counts to matrix
counts <- as.matrix(counts)

# Check dimensions
dim(metadata)
dim(counts)

# Check data types
str(metadata)


# ==========================================
# 2. PREPARE METADATA
# Based on Part 1, with additions
# ==========================================

# Convert categorical variables to factors
metadata$brain_region <- as.factor(metadata$brain_region)
metadata$diagnosis <- as.factor(metadata$diagnosis)
metadata$sex <- as.factor(metadata$sex)
metadata$ethnicity <- as.factor(metadata$ethnicity)
metadata$donor_id <- as.factor(metadata$donor_id)

# Assign sample names as row names
rownames(metadata) <- metadata$description

# Check diagnosis levels
levels(metadata$diagnosis)

# Check sample name matching
stopifnot(
  identical(rownames(metadata), colnames(counts))
)


# ==========================================
# 3. SELECT SAMPLES FOR ANALYSIS
# New for Part 3
# ==========================================

# Select AnCg samples from Schizophrenia and Control groups
selected_samples <- metadata$brain_region == "AnCg" &
  metadata$diagnosis %in% c("Schizophrenia", "Control")

# Subset metadata
metadata_sub <- metadata[selected_samples, ]

# Subset raw counts
counts_sub <- counts[, selected_samples, drop = FALSE]

# Check number of samples per diagnosis
table(metadata_sub$diagnosis)

# Check number of samples per brain region
table(metadata_sub$brain_region)

# Check dimensions
dim(metadata_sub)
dim(counts_sub)


# ==========================================
# 4. CHECK DONOR INDEPENDENCE
# New for Part 3
# ==========================================

# Count unique donors
length(unique(metadata_sub$donor_id))

# Check number of samples per donor
table(metadata_sub$donor_id)


# ==========================================
# 5. FILTER LOW-EXPRESSED GENES
# Based on Part 1
# ==========================================

# Keep genes with at least 10 counts
# in at least 10 samples
keep <- rowSums(counts_sub >= 10) >= 10

# Create filtered count matrix
counts_filtered <- counts_sub[keep, , drop = FALSE]

# Check number of genes before and after filtering
nrow(counts_sub)
nrow(counts_filtered)

# Calculate number of removed genes
sum(!keep)

# Calculate percentage of removed genes
round(sum(!keep) / nrow(counts_sub) * 100, 2)
metadata_sub[is.na(metadata_sub$brain_pH),
             c("description", "diagnosis", "brain_region", "donor_id")]
# ==========================================
# 5. HANDLE MISSING VALUES FOR DE ANALYSIS
# ==========================================

complete_samples <- complete.cases(
  metadata_sub[, c("age", "PMI", "brain_pH")]
)

metadata_model <- droplevels(
  metadata_sub[complete_samples, ]
)

counts_model <- counts_filtered[
  , complete_samples, drop = FALSE
]

# Check number of samples and diagnoses
dim(metadata_model)
table(metadata_model$diagnosis)
dim(counts_model)
# ==========================================
# 6. SET REFERENCE GROUP
# ==========================================

metadata_model$diagnosis <- relevel(
  metadata_model$diagnosis,
  ref = "Control"
)

levels(metadata_model$diagnosis)
stopifnot(
  identical(rownames(metadata_model), colnames(counts_model))
)
# ==========================================
# 7. CREATE DESEQ2 OBJECT
# ==========================================

dds <- DESeqDataSetFromMatrix(
  countData = counts_model,
  colData = metadata_model,
  design = ~ age + PMI + brain_pH + diagnosis
  dds <- DESeq(dds)
  res <- results(
    dds,
    contrast = c("diagnosis", "Schizophrenia", "Control"),
    alpha = 0.05,
    pAdjustMethod = "BH"
  )
  res_ordered <- res[order(res$padj), ]
  sum(res$padj < 0.05, na.rm = TRUE)
  res_ordered <- res[order(res$padj), ]
  
  head(res_ordered, 10)
  write.csv(
    as.data.frame(res_ordered),
    "results/Part3_DESeq2_results.csv",
    row.names = TRUE
  )
  # ==========================================
  # 8. MA-PLOT
  # ==========================================
  
  plotMA(
    res,
    alpha = 0.05,
    main = "Schizophrenia vs Control - AnCg"
  )
  # Aantal significante genen
  sum(res$padj < 0.05, na.rm = TRUE)
  
  # Genen met hogere expressie bij schizofrenie
  sum(res$padj < 0.05 & res$log2FoldChange > 0, na.rm = TRUE)
  
  # Genen met lagere expressie bij schizofrenie
  sum(res$padj < 0.05 & res$log2FoldChange < 0, na.rm = TRUE)
  # Resultatenoverzicht
  
  total_significant <- sum(res$padj < 0.05, na.rm = TRUE)
  
  upregulated <- sum(
    res$padj < 0.05 & res$log2FoldChange > 0,
    na.rm = TRUE
  )
  
  # ==========================================
  # PART 3 - FINAL RESULTS AND VISUALIZATION
  # ==========================================
  
  # 1. MA-plot opslaan
  png("results/Part3_MA_plot.png",
      width = 1200, height = 900)
  
  plotMA(
    res,
    alpha = 0.05,
    main = "Schizophrenia vs Control - AnCg"
  )
  
  dev.off()
  
  
  # 2. Aantal significante genen berekenen
  total_significant <- sum(
    res$padj < 0.05,
    na.rm = TRUE
  )
  
  # 3. Genen met hogere expressie bij schizofrenie
  upregulated <- sum(
    res$padj < 0.05 & res$log2FoldChange > 0,
    na.rm = TRUE
  )
  
  # 4. Genen met lagere expressie bij schizofrenie
  downregulated <- sum(
    res$padj < 0.05 & res$log2FoldChange < 0,
    na.rm = TRUE
  )
  
  
  # 5. Resultatenoverzicht maken
  results_summary <- data.frame(
    Comparison = "Schizophrenia vs Control",
    Brain_region = "AnCg",
    Total_samples = ncol(counts_model),
    Schizophrenia_samples = sum(
      metadata_model$diagnosis == "Schizophrenia"
    ),
    Control_samples = sum(
      metadata_model$diagnosis == "Control"
    ),
    Significant_genes = total_significant,
    Higher_expression = upregulated,
    Lower_expression = downregulated
  )
  
  # 6. Resultatenoverzicht opslaan
  write.csv(
    results_summary,
    "results/Part3_summary.csv",
    row.names = FALSE
  )
  
  
  # 7. Resultaten tonen in de console
  print(results_summary)
  
  
  # 8. Controleren of bestanden opgeslagen zijn
  file.exists("results/Part3_DESeq2_results.csv")
  file.exists("results/Part3_MA_plot.png")
  file.exists("results/Part3_summary.csv")
  
  