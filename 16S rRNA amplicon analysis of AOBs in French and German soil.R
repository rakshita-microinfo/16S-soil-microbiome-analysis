# =============================================================================
# Project : 16S rRNA amplicon analysis - French and German agricultural soils
# Author  : Richa [Your Last Name]
# Date    : April 2026
# Purpose : DADA2 pipeline for ASV generation, taxonomic classification,
#           and export of abundance tables for downstream microbiome analysis
# Input   : Paired-end FASTQ files (R1/R2)
# Output  : ASV table, taxonomy table, read tracking summary, merged CSV files
# =============================================================================


# -----------------------------------------------------------------------------
# SECTION 1: Install and load required packages
# -----------------------------------------------------------------------------
# Run the install lines only once, then comment them out

# install.packages(c("BiocManager", "tidyverse"))
# BiocManager::install(c("dada2", "phyloseq", "DECIPHER", "phangorn"))

library(dada2)
library(phyloseq)
library(DECIPHER)
library(phangorn)


# -----------------------------------------------------------------------------
# SECTION 2: Set paths
# -----------------------------------------------------------------------------
# Set working directory to project root
# Update this path to match your local system before running
setwd('/Users/rakshitagovind/Desktop/CNRS - 16s')

# Path to raw FASTQ files
path <- "Raw data"
list.files(path)

# Identify forward (R1) and reverse (R2) reads
fnFs <- sort(list.files(path, pattern = "_R1.fastq$", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_R2.fastq$", full.names = TRUE))

# Verify file detection
basename(fnFs)
basename(fnRs)

# Extract sample names by removing the _R1.fastq suffix
sample.names <- sapply(strsplit(basename(fnFs), "_R"), `[`, 1)
sample.names


# -----------------------------------------------------------------------------
# SECTION 3: Quality profile visualization
# -----------------------------------------------------------------------------
# Inspect quality profiles of first 3 samples before trimming
# Use these plots to decide truncLen values below

plotQualityProfile(fnFs[1:3])
plotQualityProfile(fnRs[1:3])


# -----------------------------------------------------------------------------
# SECTION 4: Filter and trim reads
# -----------------------------------------------------------------------------
# Create output folder for filtered reads
filt_path <- file.path(path, "filtered")
if (!dir.exists(filt_path)) dir.create(filt_path)

filtFs <- file.path(filt_path, paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(filt_path, paste0(sample.names, "_R_filt.fastq.gz"))

# Filter parameters:
# truncLen = c(240, 200) based on quality profile inspection
# maxEE = c(2, 2) maximum expected errors allowed per read
out <- filterAndTrim(
  fnFs, filtFs,
  fnRs, filtRs,
  truncLen  = c(240, 200),
  maxN      = 0,
  maxEE     = c(2, 2),
  truncQ    = 2,
  rm.phix   = TRUE,
  compress  = TRUE,
  multithread = TRUE
)
head(out)


# -----------------------------------------------------------------------------
# SECTION 5: Learn error rates
# -----------------------------------------------------------------------------
# DADA2 learns sequencing error rates from the data
# These models are used in the ASV calling step below

errF <- learnErrors(filtFs, multithread = TRUE)
errR <- learnErrors(filtRs, multithread = TRUE)

# Visualize error rates — points should follow the black line closely
plotErrors(errF, nominalQ = TRUE)
plotErrors(errR, nominalQ = TRUE)


# -----------------------------------------------------------------------------
# SECTION 6: Dereplication
# -----------------------------------------------------------------------------
# Collapse identical reads to reduce computation
derepFs <- derepFastq(filtFs)
derepRs <- derepFastq(filtRs)

names(derepFs) <- sample.names
names(derepRs) <- sample.names


# -----------------------------------------------------------------------------
# SECTION 7: ASV calling (sample inference)
# -----------------------------------------------------------------------------
# Core DADA2 step — infers true biological sequences (ASVs)
dadaFs <- dada(derepFs, err = errF, multithread = TRUE)
dadaRs <- dada(derepRs, err = errR, multithread = TRUE)


# -----------------------------------------------------------------------------
# SECTION 8: Merge paired reads
# -----------------------------------------------------------------------------
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs)
head(mergers[[1]])


# -----------------------------------------------------------------------------
# SECTION 9: Construct ASV table and remove chimeras
# -----------------------------------------------------------------------------
seqtab <- makeSequenceTable(mergers)
dim(seqtab)

# Remove chimeric sequences
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = TRUE)

# Check proportion of reads retained after chimera removal (should be > 0.75)
sum(seqtab.nochim) / sum(seqtab)


# -----------------------------------------------------------------------------
# SECTION 10: Track reads through the pipeline
# -----------------------------------------------------------------------------
# Summary table showing read counts at each step — useful for QC reporting

getN <- function(x) sum(getUniques(x))

track <- cbind(
  input      = out[, 1],
  filtered   = out[, 2],
  denoisedF  = sapply(dadaFs, getN),
  denoisedR  = sapply(dadaRs, getN),
  merged     = sapply(mergers, getN),
  nonchim    = rowSums(seqtab.nochim)
)
rownames(track) <- sample.names
head(track)

# Export read tracking summary
write.csv(track, "read_tracking.csv", row.names = TRUE)


# -----------------------------------------------------------------------------
# SECTION 11: Assign taxonomy using SILVA database
# -----------------------------------------------------------------------------
# Requires SILVA reference file in working directory
# Download from: https://zenodo.org/record/4587955

taxa <- assignTaxonomy(
  seqtab.nochim,
  "silva_nr99_v138.1_train_set.fa.gz",
  multithread = TRUE
)


# -----------------------------------------------------------------------------
# SECTION 12: Export results
# -----------------------------------------------------------------------------

# --- 12a: Raw ASV and taxonomy tables ---
write.csv(seqtab.nochim, "ASV_table.csv")
write.csv(taxa, "taxonomy_table.csv")

# --- 12b: Full taxonomy + sample counts merged table ---
taxa_df   <- as.data.frame(taxa)
taxa_df$ASV <- rownames(taxa_df)
rownames(taxa_df) <- NULL

asv_counts <- as.data.frame(t(seqtab.nochim))
asv_counts$ASV <- rownames(asv_counts)
rownames(asv_counts) <- NULL

# Reorder so ASV column is first
taxa_df   <- taxa_df[, c("ASV", colnames(taxa_df)[colnames(taxa_df) != "ASV"])]
asv_counts <- asv_counts[, c("ASV", setdiff(colnames(asv_counts), "ASV"))]

final_table <- merge(taxa_df, asv_counts, by = "ASV")
dim(final_table)
head(final_table)

write.csv(final_table, "ASV_taxonomy_with_samples.csv", row.names = FALSE)

# --- 12c: Simplified table with Genus + sample counts only ---
taxa_genus <- taxa_df[, c("ASV", "Genus")]

final_asv_genus <- merge(taxa_genus, asv_counts, by = "ASV")
head(final_asv_genus)

write.csv(final_asv_genus, "ASV_Genus_SampleCounts.csv", row.names = FALSE)
