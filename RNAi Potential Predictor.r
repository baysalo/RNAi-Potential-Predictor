# ==============================================================================
# Cross-Kingdom RNAi Screening Pipeline: EU07 vs. Phytophthora infestans
# Strict Ungapped 21-nt Matching, Host Filtering, & 300 DPI Visualization
# ==============================================================================

# 0. Setup & Package Loading
suppressPackageStartupMessages({
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  if (!requireNamespace("Biostrings", quietly = TRUE)) BiocManager::install("Biostrings")
  if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
  if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork")
  
  library(Biostrings)
  library(ggplot2)
  library(patchwork)
})

# Create output directory
dir.create("results", showWarnings = FALSE)

# --- USER CONFIGURATION (Update paths to match your local filenames) ---
eu07_file  <- "EU07.fsa_nt"                     # Bacterial genome FASTA
pinf_file  <- "Pinfestans_transcripts.fasta"    # P. infestans transcriptome FASTA
host_file  <- "Solanum_tuberosum_genome.fasta"  # Host genome FASTA (set NULL to skip)
target_ids <- c("PITG_06722", "PITG_14371")     # Target oomycete loci
siRNA_len  <- 21                                # Canonical siRNA length (nt)
# ------------------------------------------------------------------------

# 1. Load Genomic & Transcriptomic Datasets
message("1. Loading FASTA files...")
eu07_genome <- readDNAStringSet(eu07_file)
pinf_trans  <- readDNAStringSet(pinf_file)

# Filter for target P. infestans loci
targets <- pinf_trans[grepl(paste(target_ids, collapse = "|"), names(pinf_trans))]
if (length(targets) == 0) {
  stop("None of the specified target_ids were found in ", pinf_file)
}
message("   Loaded ", length(targets), " target transcript(s) matching: ", paste(target_ids, collapse = ", "))

# Helper function to extract clean locus tags from long NCBI headers
clean_locus_id <- function(header) {
  if (grepl("PITG_[0-9]+", header)) {
    return(regmatches(header, regexpr("PITG_[0-9]+", header)))
  } else if (grepl("protein_id=", header)) {
    return(gsub(".*protein_id=([^ ]+).*", "\\1", header))
  } else {
    return(substr(header, 1, 20))
  }
}

# 2. Strict Ungapped 21-nt Matching (0 Mismatches, 0 Indels/Gaps, Both Strands)
message("2. Running strict ungapped 21-nt matching (with.indels = FALSE, max.mismatch = 0)...")
results_list <- list()

for (i in seq_along(targets)) {
  tx_name  <- names(targets)[i]
  clean_id <- clean_locus_id(tx_name)
  tx_seq   <- targets[[i]]
  tx_len   <- length(tx_seq)
  
  if (tx_len < siRNA_len) next
  
  # Slice target into sliding 21-nt windows
  win_starts <- seq_len(tx_len - siRNA_len + 1)
  win_seqs   <- DNAStringSet(Views(tx_seq, start = win_starts, width = siRNA_len))
  
  for (j in seq_along(eu07_genome)) {
    bac_name <- names(eu07_genome)[j]
    bac_seq  <- eu07_genome[[j]]
    
    # Forward (+) strand match
    fwd_hits <- vmatchPattern(
      pattern      = win_seqs,
      subject      = bac_seq,
      max.mismatch = 0,
      with.indels  = FALSE,
      fixed        = TRUE
    )
    
    # Reverse-complement (-) strand match
    rev_hits <- vmatchPattern(
      pattern      = reverseComplement(win_seqs),
      subject      = bac_seq,
      max.mismatch = 0,
      with.indels  = FALSE,
      fixed        = TRUE
    )
    
    collect_hits <- function(hits_obj, strand_label) {
      matched_idx <- which(lengths(hits_obj) > 0)
      if (length(matched_idx) == 0) return(NULL)
      
      rows <- lapply(matched_idx, function(k) {
        ir      <- hits_obj[[k]]
        seq_str <- as.character(win_seqs[[k]])
        gc_pct  <- round(as.numeric(letterFrequency(win_seqs[[k]], "GC", as.prob = TRUE)) * 100, 1)
        data.frame(
          Target_Locus   = clean_id,
          Full_Header    = tx_name,
          Target_Length  = tx_len,
          Target_Start   = win_starts[k],
          Target_End     = win_starts[k] + siRNA_len - 1,
          EU07_Contig    = bac_name,
          EU07_Start     = start(ir),
          EU07_End       = end(ir),
          Strand         = strand_label,
          Length_nt      = siRNA_len,
          Mismatches     = 0,
          Gaps           = 0,
          Identity_Pct   = 100.0,
          GC_Pct         = gc_pct,
          Exact_21nt_Seq = seq_str,
          stringsAsFactors = FALSE
        )
      })
      do.call(rbind, rows)
    }
    
    h_fwd <- collect_hits(fwd_hits, "+")
    h_rev <- collect_hits(rev_hits, "-")
    if (!is.null(h_fwd)) results_list[[length(results_list) + 1]] <- h_fwd
    if (!is.null(h_rev)) results_list[[length(results_list) + 1]] <- h_rev
  }
}

if (length(results_list) == 0) {
  stop("No exact ungapped 21-nt (0 mismatch, 0 gap) matches found between EU07 and targets.")
}

exact_hits <- do.call(rbind, results_list)
exact_hits$siRNA_ID <- paste0("siRNA_", seq_len(nrow(exact_hits)))
message("   Found ", nrow(exact_hits), " exact ungapped 21-nt match(es).")

# 3. Host Off-Target Counter-Screening (<= 2 Mismatches)
if (!is.null(host_file) && file.exists(host_file)) {
  message("3. Counter-screening candidates against host genome (max.mismatch = 2)...")
  host_gen    <- readDNAStringSet(host_file)
  cand_seqs   <- DNAStringSet(exact_hits$Exact_21nt_Seq)
  host_counts <- rowSums(vcountPDict(cand_seqs, host_gen, max.mismatch = 2)) +
                 rowSums(vcountPDict(reverseComplement(cand_seqs), host_gen, max.mismatch = 2))
  exact_hits$Host_Hits_MM2 <- host_counts
  safe_hits <- exact_hits[exact_hits$Host_Hits_MM2 == 0, ]
  message("   Retained ", nrow(safe_hits), " host-safe candidate(s) with 0 host hits (<= 2 MM).")
} else {
  message("3. Host file not found/skipped. Proceeding without host filtering.")
  exact_hits$Host_Hits_MM2 <- NA
  safe_hits <- exact_hits
}

if (nrow(safe_hits) == 0) {
  stop("All exact hits were eliminated by the host off-target filter (<= 2 mismatches).")
}

# Save verified results table (Table 1 data)
write.csv(safe_hits, "results/Verified_Ungapped_21nt_Hits.csv", row.names = FALSE)
writeXStringSet(
  setNames(DNAStringSet(safe_hits$Exact_21nt_Seq), safe_hits$siRNA_ID),
  "results/Verified_Safe_siRNAs.fasta"
)

# 4. Export Clean, Gap-Free Pairwise Alignments (for Reviewer Response)
align_file <- "results/Verified_Ungapped_Alignments.txt"
sink(align_file)
cat("=== VERIFIED UNGAPPED 21-nt ALIGNMENTS (0 Mismatches, 0 Gaps) ===\n\n")
for (r in seq_len(nrow(safe_hits))) {
  s    <- safe_hits$Exact_21nt_Seq[r]
  bars <- paste(rep("|", nchar(s)), collapse = "")
  lbl_t <- sprintf("%s (%d-%d)", safe_hits$Target_Locus[r], safe_hits$Target_Start[r], safe_hits$Target_End[r])
  lbl_b <- sprintf("EU07 (%d-%d, %s)", safe_hits$EU07_Start[r], safe_hits$EU07_End[r], safe_hits$Strand[r])
  pad   <- max(nchar(lbl_t), nchar(lbl_b)) + 2
  
  cat(sprintf("%s\n", safe_hits$siRNA_ID[r]))
  cat(sprintf("%-*s %s\n", pad, lbl_t, s))
  cat(sprintf("%-*s %s\n", pad, "", bars))
  cat(sprintf("%-*s %s\n\n", pad, lbl_b, s))
}
sink()
message("4. Saved CSV, FASTA, and gap-free alignments to 'results/'.")

# 5. Generate Publication-Ready 300 DPI Multi-Panel Figure
message("5. Generating 300 DPI multi-panel figure...")

# Panel A: Spatial Mapping on Target Transcripts
tx_summary <- unique(safe_hits[, c("Target_Locus", "Target_Length")])

panel_a <- ggplot() +
  geom_segment(
    data = tx_summary,
    aes(x = 1, xend = Target_Length, y = Target_Locus, yend = Target_Locus),
    color = "grey65", linewidth = 2.5
  ) +
  geom_segment(
    data = safe_hits,
    aes(x = Target_Start, xend = Target_End, y = Target_Locus, yend = Target_Locus, color = siRNA_ID),
    linewidth = 5
  ) +
  theme_minimal(base_size = 12) +
  labs(
    title = expression(paste("A   Spatial Ungapped 21-nt siRNA Binding Sites (", italic("P. infestans"), ")")),
    x = "Transcript Position (bp)",
    y = "",
    color = "Lead siRNA"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12, margin = margin(b = 10)),
    axis.text.y = element_text(face = "bold", size = 11),
    legend.position = "top",
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 10, r = 20, b = 10, l = 10)
  )

# Panel B: GC Content Suitability (30%-52% RISC Window)
panel_b <- ggplot(safe_hits, aes(x = siRNA_ID, y = GC_Pct, fill = siRNA_ID)) +
  geom_col(width = 0.45, show.legend = FALSE) +
  geom_hline(yintercept = c(30, 52), linetype = "dashed", color = "red", linewidth = 0.8) +
  annotate("text", x = Inf, y = 55, label = "Upper RISC Threshold (52%)", color = "red", hjust = 1.05, size = 3.2) +
  annotate("text", x = Inf, y = 26, label = "Lower RISC Threshold (30%)", color = "red", hjust = 1.05, size = 3.2) +
  scale_y_continuous(limits = c(0, 100)) +
  theme_classic(base_size = 12) +
  labs(
    title = "B   GC Content & Thermodynamic Suitability",
    x = "Candidate siRNA ID",
    y = "GC Content (%)"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12, margin = margin(b = 10)),
    plot.margin = margin(t = 10, r = 20, b = 10, l = 10)
  )

# Combine Panels & Export at 300 DPI (TIFF + PNG)
combined_fig <- panel_a / panel_b + plot_layout(heights = c(1, 1.1))

ggsave(
  filename    = "results/Figure1_Advanced_Scientific_Panel.tiff",
  plot        = combined_fig,
  width       = 8.5,
  height      = 6.5,
  dpi         = 300,
  compression = "lzw"
)
ggsave(
  filename = "results/Figure1_Advanced_Scientific_Panel.png",
  plot     = combined_fig,
  width    = 8.5,
  height   = 6.5,
  dpi      = 300
)

message("Done! All outputs saved cleanly inside the 'results/' folder.")
