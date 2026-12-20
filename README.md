# Cross-Kingdom RNAi Screening Pipeline: *Bacillus velezensis* EU07 vs. *Phytophthora infestans*

An automated, reproducible R/Bioconductor pipeline for identifying host-safe, bacterial-derived 21-nucleotide (21-nt) small interfering RNA (siRNA) candidates capable of targeting the oomycete pathogen *Phytophthora infestans*.

This workflow specifically enforces **strict, ungapped, zero-mismatch sequence complementarity** across both strands to eliminate alignment gaps/indels and flanking-region artifacts, followed by host off-target counter-screening and publication-ready visualization (300 DPI).

---

## Key Features

* **Strict Ungapped 21-nt Matching:** Uses `Biostrings::vmatchPattern()` with `max.mismatch = 0`, `with.indels = FALSE`, and `fixed = TRUE` on both forward (`+`) and reverse-complement (`-`) strands.
* **Host Off-Target Counter-Screening:** Filters candidates against the host reference genome (*Solanum tuberosum*) allowing up to 2 mismatches (`max.mismatch = 2`).
* **Thermodynamic Profiling:** Calculates GC content percentage (`GC%`) evaluated against the optimal RISC-loading window (30%–52%).
* **Gap-Free Alignment Export:** Generates plain-text, gap-free pairwise alignments (`|`) with exact genomic and transcriptomic coordinates for direct inspection and reviewer verification.
* **Publication-Ready Graphics:** Exports a 300 DPI multi-panel figure (`.tiff` with LZW compression and `.png`) mapping spatial binding coordinates and GC suitability.

---

## Repository Structure

```text
.
├── RNAi_Pinfestans_EU07_Pipeline.R       # Main consolidated R script
├── data/                                 # Input FASTA datasets (place files here)
│   ├── EU07.fsa_nt                       # Bacterial genome (Bacillus velezensis EU07)
│   ├── Pinfestans_transcripts.fasta      # Pathogen transcriptome (P. infestans)
│   └── Solanum_tuberosum_genome.fasta    # Host reference genome (optional)
├── results/                              # Automatically generated outputs
│   ├── Verified_Ungapped_21nt_Hits.csv   # Table of exact, host-safe siRNA hits
│   ├── Verified_Safe_siRNAs.fasta        # FASTA of verified 21-nt lead siRNAs
│   ├── Verified_Ungapped_Alignments.txt  # Gap-free pairwise alignment proofs
│   ├── Figure1_Advanced_Scientific_Panel.tiff
│   └── Figure1_Advanced_Scientific_Panel.png
└── README.md

Requirements & Installation
The pipeline runs in R (v4.0+) and automatically installs missing dependencies on first execution:

Bioconductor: Biostrings

CRAN: ggplot2, patchwork

To install manually:

R
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("Biostrings")
install.packages(c("ggplot2", "patchwork"))

UsagePlace your input FASTA files in the working directory (or update the filenames in the # --- USER CONFIGURATION --- block of RNAi_Pinfestans_EU07_Pipeline.R):Reu07_file  <- "EU07.fsa_nt"
pinf_file  <- "Pinfestans_transcripts.fasta"
host_file  <- "Solanum_tuberosum_genome.fasta" # Set to NULL to skip host filtering
target_ids <- c("PITG_06722", "PITG_14371")
siRNA_len  <- 21
Run the script from RStudio or the command line:BashRscript RNAi_Pinfestans_EU07_Pipeline.R
Output DescriptionOutput FileDescriptionresults/Verified_Ungapped_21nt_Hits.csvComplete summary table containing siRNA_ID, target locus (PITG_06722, PITG_14371), exact transcript and bacterial coordinates, strand (+/-), Mismatches = 0, Gaps = 0, Identity_Pct = 100.0, GC_Pct, and Host_Hits_MM2.results/Verified_Safe_siRNAs.fastaFASTA file containing the verified 21-nt lead siRNA sequences.results/Verified_Ungapped_Alignments.txtHuman-readable, ungapped pairwise alignments confirming exact 21/21 nucleotide matches without indels.results/Figure1_Advanced_Scientific_Panel.tiff300 DPI LZW-compressed multi-panel figure showing spatial binding sites (Panel A) and GC content vs. RISC thresholds (Panel B).Target Loci InvestigatedPITG_06722: RxLR effector family protein (Phytophthora infestans) associated with host immune suppression and virulence.PITG_14371: Conserved metabolic/transport locus (Phytophthora infestans).CitationIf you use this pipeline in your research, please cite the repository and/or its archived Z
RNAi Screening Pipeline: Bacillus velezensis EU07 vs. Phytophthora infestans. GitHub. [https://github.com/baysalo]
LicenseThis project is licensed under the MIT License.
