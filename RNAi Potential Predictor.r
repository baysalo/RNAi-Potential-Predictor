# ==============================================================================
# Cross-Kingdom RNAi Screening Pipeline: EU07 vs. Phytophthora infestans
# Strict Ungapped 21-nt Matching (0-3 MM, 0 Gaps), Host Filtering &  Plots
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

dir.create("results", showWarnings = FALSE)

# --- USER CONFIGURATION (Update paths to match your local filenames) ---
eu07_file  <- "EU07.fsa_nt"                     # Bacterial genome FASTA
pinf_file  <- "Pinfestans_transcripts.fasta"    # P. infestans transcriptome FASTA
host_file  <- "Solanum_tuberosum_genome.fasta"  # Host genome FASTA (set NULL to skip)
target_ids <- c("PITG_06722", "PITG_14371")     # Target oomycete loci
siRNA_len  <- 21                                # Canonical siRNA length (nt)
max_mm     <- 3                                 # Max mismatches allowed (strictly ungapped)
# ------------------------------------------------------------------------

# 1. Load Genomic & Transcriptomic Datasets
message("1. Loading FASTA files...")
eu07_genome <- readDNAStringSet(eu07_file)
pinf_trans  <- readDNAStringSet(pinf_file)

targets <- pinf_trans[grepl(paste(target_ids, collapse = "|"), names(pinf_trans))]
if (length(targets) == 0) {
  stop("None of the specified target_ids were found in ", pinf_file)
}
message("   Loaded ", length(targets), " target transcript(s) matching: ", paste(target_ids, collapse = ", "))

clean_locus_id <- function(header) {
  if (grepl("PITG_[0-9]+", header)) {
    return(regmatches(header, regexpr("PITG_[0-9]+", header)))
  } else if (grepl("protein_id=", header)) {
    return(gsub(".*protein_id=([^ ]+).*", "\\1", header))
  } else {
    return(substr(header, 1, 20))
  }
}

# 2. Strict Ungapped 21-nt Matching (0 to max_mm Mismatches, 0 Gaps, Both Strands)
message("2. Running ungapped 21-nt matching (with.indels = FALSE, max.mismatch = ", max_mm, ")...")
results_list <- list()

for (i in seq_along(targets)) {
  tx_name  <- names(targets)[i]
  clean_id <- clean_locus_id(tx_name)
  tx_seq   <- targets[[i]]
  tx_len   <- length(tx_seq)

  if (tx_len < siRNA_len) next

  # Slice target into sliding 21-nt windows and drop windows containing 'N'
  win_starts <- seq_len(tx_len - siRNA_len + 1)
  win_seqs   <- DNAStringSet(Views(tx_seq, start = win_starts, width = siRNA_len))
  valid      <- letterFrequency(win_seqs, "N")[, 1] == 0
  win_seqs   <- win_seqs[valid]
  win_starts <- win_starts[valid]
  if (length(win_seqs) == 0) next

  # Build PDict objects for fast ungapped matching
  pdict_fwd <- PDict(win_seqs, max.mismatch = max_mm)
  pdict_rev <- PDict(reverseComplement(win_seqs), max.mismatch = max_mm)

  for (j in seq_along(eu07_genome)) {
    bac_name <- names(eu07_genome)[j]
    bac_seq  <- eu07_genome[[j]]

    fwd_hits <- matchPDict(pdict_fwd, bac_seq, max.mismatch = max_mm, with.indels = FALSE, fixed = TRUE)
    rev_hits <- matchPDict(pdict_rev, bac_seq, max.mismatch = max_mm, with.indels = FALSE, fixed = TRUE)

    collect_hits <- function(hits_obj, strand_label) {
      hit_counts  <- elementNROWS(hits_obj)
      matched_idx <- which(hit_counts > 0)
      if (length(matched_idx) == 0) return(NULL)

      rows <- lapply(matched_idx, function(k) {
        ir    <- hits_obj[[k]]
        q_seq <- if (strand_label == "+") win_seqs[[k]] else reverseComplement(win_seqs[[k]])
        q_vec <- strsplit(as.character(q_seq), "")[[1]]
        gc_p  <- round(as.numeric(letterFrequency(win_seqs[[k]], "GC", as.prob = TRUE)) * 100, 1)

        do.call(rbind, lapply(seq_along(ir), function(h) {
          s_seq <- subseq(bac_seq, start = start(ir)[h], end = end(ir)[h])
          s_vec <- strsplit(as.character(s_seq), "")[[1]]
          mm    <- sum(q_vec != s_vec)
          bars  <- paste(ifelse(q_vec == s_vec, "|", "."), collapse = "")

          data.frame(
            Target_Locus     = clean_id,
            Full_Header      = tx_name,
            Target_Length    = tx_len,
            Target_Start     = win_starts[k],
            Target_End       = win_starts[k] + siRNA_len - 1,
            EU07_Contig      = bac_name,
            EU07_Start       = start(ir)[h],
            EU07_End         = end(ir)[h],
            Strand           = strand_label,
            Length_nt        = siRNA_len,
            Mismatches       = mm,
            Gaps             = 0,
            Identity_Pct     = round(((siRNA_len - mm) / siRNA_len) * 100, 1),
            GC_Pct           = gc_p,
            Target_Seq       = as.character(q_seq),
            Match_Line       = bars,
            EU07_Seq         = as.character(s_seq),
            stringsAsFactors = FALSE
          )
        }))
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
  stop("No ungapped 21-nt hits found with up to ", max_mm, " mismatches. Increase max_mm to inspect weaker similarity.")
}

all_hits <- do.call(rbind, results_list)
all_hits <- all_hits[order(all_hits$Mismatches, -all_hits$Identity_Pct, all_hits$Target_Locus), ]
all_hits$siRNA_ID <- paste0("siRNA_", seq_len(nrow(all_hits)))
message("   Found ", nrow(all_hits), " ungapped 21-nt hit(s) (best: ", min(all_hits$Mismatches), " mismatch(es)).")

# 3. Host Off-Target Counter-Screening (<= 2 Mismatches)
if (!is.null(host_file) && file.exists(host_file)) {
  message("3. Counter-screening candidates against host genome (max.mismatch = 2)...")
  host_gen    <- readDNAStringSet(host_file)
  cand_seqs   <- DNAStringSet(all_hits$EU07_Seq)
  host_counts <- rowSums(vcountPDict(cand_seqs, host_gen, max.mismatch = 2)) +
                 rowSums(vcountPDict(reverseComplement(cand_seqs), host_gen, max.mismatch = 2))
  all_hits$Host_Hits_MM2 <- host_counts
  safe_hits <- all_hits[all_hits$Host_Hits_MM2 == 0, ]
  message("   Retained ", nrow(safe_hits), " host-safe candidate(s) with 0 host hits (<= 2 MM).")
} else {
  message("3. Host file not found/skipped. Proceeding without host filtering.")
  all_hits$Host_Hits_MM2 <- NA
  safe_hits <- all_hits
}

if (nrow(safe_hits) == 0) {
  stop("All hits were eliminated by the host off-target filter (<= 2 mismatches).")
}

# Save verified results table & FASTA
write.csv(safe_hits, "results/Verified_Ungapped_21nt_Hits.csv", row.names = FALSE)
writeXStringSet(
  setNames(DNAStringSet(safe_hits$EU07_Seq), safe_hits$siRNA_ID),
  "results/Verified_Safe_siRNAs.fasta"
)

# 4. Export Clean, Gap-Free Pairwise Alignments (for Reviewer Response)
align_file <- "results/Verified_Ungapped_Alignments.txt"
sink(align_file)
cat("=== VERIFIED UNGAPPED 21-nt ALIGNMENTS (0 Gaps) ===\n\n")
for (r in seq_len(nrow(safe_hits))) {
  lbl_t <- sprintf("%s (%d-%d)", safe_hits$Target_Locus[r], safe_hits$Target_Start[r], safe_hits$Target_End[r])
  lbl_b <- sprintf("EU07 (%d-%d, %s)", safe_hits$EU07_Start[r], safe_hits$EU07_End[r], safe_hits$Strand[r])
  pad   <- max(nchar(lbl_t), nchar(lbl_b)) + 2

  cat(sprintf("%s | %d MM | %.1f%% identity | 0 Gaps\n",
              safe_hits$siRNA_ID[r], safe_hits$Mismatches[r], safe_hits$Identity_Pct[r]))
  cat(sprintf("%-*s %s\n", pad, lbl_t, safe_hits$Target_Seq[r]))
  cat(sprintf("%-*s %s\n", pad, "", safe_hits$Match_Line[r]))
  cat(sprintf("%-*s %s\n\n", pad, lbl_b, safe_hits$EU07_Seq[r]))
}
sink()
message("4. Saved CSV, FASTA, and gap-free alignments to 'results/'.")

# 5. Generate Publication-Ready 300 DPI Multi-Panel Figure (Top 10 hits max for readability)
message("5. Generating 300 DPI multi-panel figure...")
plot_hits  <- head(safe_hits, 10)
tx_summary <- unique(plot_hits[, c("Target_Locus", "Target_Length")])

panel_a <- ggplot() +
  geom_segment(
    data = tx_summary,
    aes(x = 1, xend = Target_Length, y = Target_Locus, yend = Target_Locus),
    color = "grey65", linewidth = 2.5
  ) +
  geom_segment(
    data = plot_hits,
    aes(x = Target_Start, xend = Target_End, y = Target_Locus, yend = Target_Locus, color = siRNA_ID),
    linewidth = 5
  ) +
  theme_minimal(base_size = 12) +
  labs(
    title = expression(paste("A   Spatial Ungapped 21-nt siRNA Binding Sites (", italic("P. infestans"), ")")),
    x = "Transcript Position (bp)",
    y = "",
    color = "Candidate"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12, margin = margin(b = 10)),
    axis.text.y = element_text(face = "bold", size = 11),
    legend.position = "top",
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 10, r = 20, b = 10, l = 10)
  )

panel_b <- ggplot(plot_hits, aes(x = siRNA_ID, y = GC_Pct, fill = factor(Mismatches))) +
  geom_col(width = 0.55) +
  geom_hline(yintercept = c(30, 52), linetype = "dashed", color = "red", linewidth = 0.8) +
  annotate("text", x = Inf, y = 55, label = "Upper RISC Threshold (52%)", color = "red", hjust = 1.05, size = 3.2) +
  annotate("text", x = Inf, y = 26, label = "Lower RISC Threshold (30%)", color = "red", hjust = 1.05, size = 3.2) +
  scale_y_continuous(limits = c(0, 100)) +
  theme_classic(base_size = 12) +
  labs(
    title = "B   GC Content & Mismatch Profile (0 Gaps)",
    x = "Candidate siRNA ID",
    y = "GC Content (%)",
    fill = "Mismatches"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12, margin = margin(b = 10)),
    axis.text.x = element_text(angle = 30, hjust = 1),
    plot.margin = margin(t = 10, r = 20, b = 10, l = 10)
  )

combined_fig <- panel_a / panel_b + plot_layout(heights = c(1, 1.15))

ggsave("results/Figure1_Advanced_Scientific_Panel.tiff", combined_fig,
       width = 8.5, height = 6.5, dpi = 300, compression = "lzw")
ggsave("results/Figure1_Advanced_Scientific_Panel.png", combined_fig,
       width = 8.5, height = 6.5, dpi = 300)

message("Done! All outputs saved cleanly inside the 'results/' folder.")
