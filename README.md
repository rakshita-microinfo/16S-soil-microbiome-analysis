# 16S rRNA Amplicon Analysis — French and German Agricultural Soils

## Overview
This project analyzes soil microbial communities using 16S rRNA amplicon sequencing,
with a focus on ammonia-oxidizing bacteria (AOB) in French and German agricultural soils.
The pipeline was developed as part of postdoctoral research at CNRS, Lyon, France.

## Biological Context
Ammonia-oxidizing bacteria play a critical role in the nitrogen cycle by converting
ammonia to nitrite. Understanding their community structure in agricultural soils
has direct implications for reducing nitrogen emissions and improving soil health.

## Pipeline Summary
Raw paired-end FASTQ reads → Quality filtering → ASV generation → 
Taxonomy assignment → Abundance table export

## Tools and Packages
- **DADA2** — ASV calling and chimera removal
- **phyloseq** — microbiome data handling
- **DECIPHER** — taxonomic classification
- **SILVA v138.1** — reference database for taxonomy assignment

## Input
- Paired-end FASTQ files (R1/R2)
- 30 soil samples + 2 negative controls
- SILVA reference database (v138.1)

## Output Files
| File | Description |
|------|-------------|
| `ASV_table.csv` | Raw ASV abundance per sample |
| `taxonomy_table.csv` | Full taxonomy for each ASV |
| `ASV_taxonomy_with_samples.csv` | Merged taxonomy + abundance table |
| `ASV_Genus_SampleCounts.csv` | Simplified genus-level abundance table |
| `read_tracking.csv` | Read counts at each pipeline step |

## How to Run
1. Clone this repository
2. Place raw FASTQ files in the `Raw data/` folder
3. Download SILVA v138.1 reference file into the working directory
4. Open `DADA2_16S_pipeline.R` in RStudio
5. Update the `setwd()` path to match your system
6. Run the script section by section

## Author
**Rakshita Govind**  
Postdoctoral Researcher — Environmental Microbiology  
CNRS, Lyon, France  
email: rakshita.govind777@gmail.com
LinkdIn : linkedin.com/in/rakshita-govind
