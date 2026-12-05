# =============================================================================
# INPHARED-guided phage-host co-occurrence
# Bacterial × Viral PathSeq  (paired tumour / normal)
#
# Instead of testing all possible phage-bacteria pairs statistically,
# this script only tests pairs where INPHARED records a known host
# relationship. This reduces thousands of spurious correlations to a
# small, biologically interpretable set.
#
# INPHARED columns used:
#   Family  — phage family  (matches PathSeq type == "family")
#   Genus   — phage genus   (matches PathSeq type == "genus")
#   Host    — predicted host genus (already at genus level in this version)
#
# Output: dot plot with phage families on x, host bacterial genera on y.
#   Dot size = |ρ|, colour = direction, filled = q<0.20
# =============================================================================

library(data.table)
library(ggplot2)

# ── Config ────────────────────────────────────────────────────────────────────
BASE    <- "C:/Users/kdcla/crc_virome"
INPH_F  <- file.path(BASE, "7Apr2026_millardlab_website_table.txt.gz")

BACT_DIRS  <- file.path(BASE, "pathseq_outputs", c("bacterial_N", "bacterial_T"))
VIRAL_DIRS <- file.path(BASE, "pathseq_outputs", c("viral_N",    "viral_T"))

OUT <- file.path(BASE, "analysis")
FIG <- file.path(OUT, "figures", "inphared_network")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

COUNT_COL  <- "unambiguous"
MIN_READS  <- 2       # reads below this = absent
PSEUDO     <- 0.5     # CLR pseudo-count
PREV_FRAC  <- 0.20    # taxon must appear in ≥20% of samples
MIN_RHO    <- 0.25    # slightly relaxed vs blind network (pairs are biologically constrained)
FDR_THRESH <- 0.20

PAL_SIGN   <- c("positive (co-occur)" = "#0D9488",
                "negative (exclusion)" = "#F59E0B")
theme_set(theme_minimal(base_size = 11))

# =============================================================================
# 1 · Load INPHARED
# =============================================================================
message("Loading INPHARED (Apr 2026)...")
inph <- fread(INPH_F, sep = "\t", quote = "")
message(sprintf("  %d phage entries, %d columns", nrow(inph), ncol(inph)))

# Accession column contains HTML anchor tags in the website table — strip them
inph[, Accession := gsub("<[^>]+>", "", Accession)]

# Host column is already at genus level (e.g. "Salmonella", "Clostridioides")
# but some entries have species ("Escherichia coli") — take first word to be safe
inph[, host_genus := sub(" .*", "", trimws(Host))]

# Keep only rows with a real host annotation
inph_clean <- inph[
  !is.na(host_genus) &
  nzchar(host_genus) &
  !host_genus %in% c("NA", "Unknown", "unclassified", "Unclassified"),
  .(phage_family = Family, phage_genus = Genus, host_genus)
]

message(sprintf("  %d entries with host annotation", nrow(inph_clean)))
message(sprintf("  %d unique phage families | %d unique phage genera | %d unique host genera",
                uniqueN(inph_clean$phage_family),
                uniqueN(inph_clean$phage_genus),
                uniqueN(inph_clean$host_genus)))

# =============================================================================
# 2 · Load PathSeq data
# =============================================================================
read_bact <- function(f) {
  d <- fread(f, sep = "\t", quote = "")
  d[, sample_id := sub("_bacteria\\.pathseq\\.txt$", "", basename(f))]
  d[grepl("|Bacteria|", taxonomy, fixed = TRUE)]
}

read_viral <- function(f) {
  d <- fread(f, sep = "\t", quote = "")
  d[, sample_id := sub("\\.virus\\.pathseq\\.txt$", "", basename(f))]
  d[grepl("Viruses", taxonomy, fixed = TRUE)]
}

message("\nLoading PathSeq files...")
bact_raw <- rbindlist(lapply(
  list.files(BACT_DIRS, pattern = "_bacteria\\.pathseq\\.txt$", full.names = TRUE),
  read_bact), fill = TRUE)
viral_raw <- rbindlist(lapply(
  list.files(VIRAL_DIRS, pattern = "\\.virus\\.pathseq\\.txt$", full.names = TRUE),
  read_viral), fill = TRUE)

message(sprintf("  Bacterial: %d rows / %d samples",
                nrow(bact_raw), uniqueN(bact_raw$sample_id)))
message(sprintf("  Viral:     %d rows / %d samples",
                nrow(viral_raw), uniqueN(viral_raw$sample_id)))

# =============================================================================
# 3 · Build count matrices
# =============================================================================
make_matrix <- function(d, level) {
  d_lv <- d[type == level,
             .(count = sum(get(COUNT_COL), na.rm = TRUE)),
             by = .(name, sample_id)]
  w <- dcast(d_lv, name ~ sample_id, value.var = "count",
             fun.aggregate = sum, fill = 0L)
  mat <- as.matrix(w[, -1, drop = FALSE])
  rownames(mat) <- w$name
  mat
}

bact_mat  <- make_matrix(bact_raw,  "genus")
viral_fam <- make_matrix(viral_raw, "family")
viral_gen <- make_matrix(viral_raw, "genus")

# Restrict to shared samples
overlap_ids <- Reduce(intersect,
                      list(colnames(bact_mat), colnames(viral_fam), colnames(viral_gen)))
message(sprintf("\n%d samples with both bacterial and viral data", length(overlap_ids)))

bact_mat  <- bact_mat[,  overlap_ids, drop = FALSE]
viral_fam <- viral_fam[, overlap_ids, drop = FALSE]
viral_gen <- viral_gen[, overlap_ids, drop = FALSE]

meta <- data.table(
  sample_id = overlap_ids,
  tissue    = fifelse(grepl("_T$", overlap_ids), "tumour", "normal"),
  patient   = sub("_[NT]$", "", overlap_ids)
)

# =============================================================================
# 4 · Prevalence filter
# =============================================================================
n_samp  <- length(overlap_ids)
min_det <- ceiling(PREV_FRAC * n_samp)

bact_mat  <- bact_mat[ rowSums(bact_mat  >= MIN_READS) >= min_det, , drop = FALSE]
viral_fam <- viral_fam[rowSums(viral_fam >= MIN_READS) >= min_det, , drop = FALSE]
viral_gen <- viral_gen[rowSums(viral_gen >= MIN_READS) >= min_det, , drop = FALSE]

message(sprintf("After prevalence filter (≥%d / %d samples):", min_det, n_samp))
message(sprintf("  Bacterial genera: %d", nrow(bact_mat)))
message(sprintf("  Viral families:   %d", nrow(viral_fam)))
message(sprintf("  Viral genera:     %d", nrow(viral_gen)))

# =============================================================================
# 5 · Match PathSeq detections to INPHARED → constrained pairs
# =============================================================================
# GTDB renames polyphyletic genera with letter suffixes (_A, _B, …).
# INPHARED uses classic NCBI names. Strip the suffix before matching
# so "Ruminococcus_B" matches INPHARED host "Ruminococcus".

bact_genera       <- rownames(bact_mat)
bact_genera_clean <- sub("_[A-Za-z]$", "", bact_genera)  # strip GTDB suffix

find_pairs <- function(viral_names, match_col) {
  rbindlist(lapply(viral_names, function(vx) {
    hosts <- unique(inph_clean[get(match_col) == vx, host_genus])
    if (!length(hosts)) return(NULL)
    matched <- bact_genera[bact_genera %in% hosts | bact_genera_clean %in% hosts]
    if (!length(matched)) return(NULL)
    data.table(viral_taxon = vx, viral_rank = match_col,
               bacterial_genus = matched)
  }), fill = TRUE)
}

pairs_fam <- find_pairs(rownames(viral_fam), "phage_family")
pairs_gen <- find_pairs(rownames(viral_gen), "phage_genus")

message(sprintf("\nINPHARED-matched pairs:"))
message(sprintf("  Family-level: %d pairs (%d phage families, %d bacterial genera)",
                nrow(pairs_fam),
                uniqueN(pairs_fam$viral_taxon),
                uniqueN(pairs_fam$bacterial_genus)))
message(sprintf("  Genus-level:  %d pairs (%d phage genera, %d bacterial genera)",
                nrow(pairs_gen),
                uniqueN(pairs_gen$viral_taxon),
                uniqueN(pairs_gen$bacterial_genus)))

# Coverage report: which of our phage families are NOT in INPHARED?
message("\n-- Viral family coverage --")
all_vfam <- rownames(viral_fam)
matched_vfam <- unique(pairs_fam$viral_taxon)
unmatched <- setdiff(all_vfam, matched_vfam)
message(sprintf("  Matched:   %s", paste(matched_vfam, collapse = ", ")))
message(sprintf("  Unmatched: %s", paste(unmatched,  collapse = ", ")))

if (!nrow(pairs_fam) && !nrow(pairs_gen)) {
  stop(
    "\nNo INPHARED-supported pairs found.\n",
    "This usually means PathSeq and INPHARED use different family names\n",
    "(ICTV renamed many phage families 2022-2024).\n\n",
    "PathSeq viral families detected:\n  ",
    paste(rownames(viral_fam), collapse="\n  "), "\n\n",
    "INPHARED family names (first 30):\n  ",
    paste(head(sort(unique(inph$Family)), 30), collapse="\n  ")
  )
}

# =============================================================================
# 6 · CLR transformation
# =============================================================================
clr_transform <- function(mat) {
  log_mat <- log(mat + PSEUDO)
  sweep(log_mat, 2, colMeans(log_mat), "-")
}

bact_clr  <- clr_transform(bact_mat)
vfam_clr  <- clr_transform(viral_fam)
vgen_clr  <- clr_transform(viral_gen)

t_ids <- meta[tissue == "tumour", sample_id]
n_ids <- meta[tissue == "normal", sample_id]

# =============================================================================
# 7 · Spearman correlations — constrained pairs only
# =============================================================================
test_constrained <- function(pairs_dt, bclr, vclr, label) {
  if (!nrow(pairs_dt)) return(data.table())
  message(sprintf("  Testing %d pairs [%s, n=%d] ...",
                  nrow(pairs_dt), label, ncol(bclr)))
  rbindlist(lapply(seq_len(nrow(pairs_dt)), function(i) {
    bx <- pairs_dt$bacterial_genus[i]
    vx <- pairs_dt$viral_taxon[i]
    if (!bx %in% rownames(bclr) || !vx %in% rownames(vclr)) return(NULL)
    ct <- cor.test(bclr[bx, ], vclr[vx, ], method = "spearman", exact = FALSE)
    data.table(viral_taxon     = vx,
               viral_rank      = pairs_dt$viral_rank[i],
               bacterial_genus = bx,
               rho  = as.numeric(ct$estimate),
               p    = ct$p.value,
               n    = ncol(bclr),
               context = label)
  }), fill = TRUE)
}

message("\nRunning constrained correlations...")
res_fam <- rbindlist(list(
  test_constrained(pairs_fam, bact_clr,               vfam_clr,               "all"),
  test_constrained(pairs_fam, bact_clr[, t_ids, drop=FALSE], vfam_clr[, t_ids, drop=FALSE], "tumour"),
  test_constrained(pairs_fam, bact_clr[, n_ids, drop=FALSE], vfam_clr[, n_ids, drop=FALSE], "normal")
), fill = TRUE)

res_gen <- rbindlist(list(
  test_constrained(pairs_gen, bact_clr,               vgen_clr,               "all"),
  test_constrained(pairs_gen, bact_clr[, t_ids, drop=FALSE], vgen_clr[, t_ids, drop=FALSE], "tumour"),
  test_constrained(pairs_gen, bact_clr[, n_ids, drop=FALSE], vgen_clr[, n_ids, drop=FALSE], "normal")
), fill = TRUE)

# BH correction within each context × rank combination
for (res in list(res_fam, res_gen)) {
  res[, q := p.adjust(p, "BH"), by = context]
}

all_results <- rbindlist(list(res_fam, res_gen), fill = TRUE)
fwrite(all_results, file.path(OUT, "inphared_cooccurrence.tsv"), sep = "\t")

message("\nResults summary:")
message(strrep("-", 60))
for (ctx in c("all", "tumour", "normal")) {
  for (rnk in c("phage_family", "phage_genus")) {
    d <- all_results[context == ctx & viral_rank == rnk &
                       abs(rho) >= MIN_RHO & q < FDR_THRESH]
    if (!nrow(d)) next
    message(sprintf("  %-7s | %-12s | %d sig pairs (%d pos, %d neg)",
                    ctx, rnk, nrow(d), sum(d$rho > 0), sum(d$rho < 0)))
  }
}
message(strrep("-", 60))

message("\nAll pairs (family level, all samples), sorted by |rho|:")
print(res_fam[context == "all"][order(-abs(rho)),
  .(viral_taxon, bacterial_genus,
    rho = round(rho, 3), p = signif(p, 3), q = signif(q, 3))])

# =============================================================================
# 8 · Dot plot  (family level — primary figure)
# =============================================================================
plot_dt <- res_fam[abs(rho) >= 0.10]   # show all pairs with any signal

if (!nrow(plot_dt)) {
  message("\nNo pairs meet |ρ| ≥ 0.10 at family level — dot plot skipped")
} else {
  plot_dt[, `:=`(
    sign        = fifelse(rho > 0, "positive (co-occur)", "negative (exclusion)"),
    significant = fifelse(q < FDR_THRESH & abs(rho) >= MIN_RHO, "q<0.20", "ns"),
    abs_rho     = abs(rho),
    context_f   = factor(context,
                          levels = c("all", "tumour", "normal"),
                          labels = c("All samples", "Tumour", "Normal"))
  )]

  # Order rows/columns by effect size in the all-samples context
  bact_order <- res_fam[context == "all"][order(-abs(rho)), unique(bacterial_genus)]
  vfam_order <- res_fam[context == "all"][order(-abs(rho)), unique(viral_taxon)]

  plot_dt[, bacterial_genus := factor(bacterial_genus, levels = rev(bact_order))]
  plot_dt[, viral_taxon     := factor(viral_taxon,     levels = vfam_order)]

  p_dot <- ggplot(plot_dt, aes(x = viral_taxon, y = bacterial_genus)) +
    # Reference grid to show all tested cells
    geom_tile(fill = "grey97", colour = "grey90", linewidth = 0.3) +
    # Dots
    geom_point(aes(size = abs_rho, colour = sign, shape = significant),
               alpha = 0.9) +
    scale_size_continuous(range  = c(2, 9),
                          name   = "|rho|",
                          breaks = c(0.2, 0.3, 0.4, 0.5, 0.6)) +
    scale_colour_manual(values = PAL_SIGN, name = "Correlation") +
    scale_shape_manual(values = c("q<0.20" = 16, "ns" = 1),
                       name = "FDR") +
    facet_wrap(~context_f, ncol = 3) +
    labs(
      x = "Phage family",
      y = "Bacterial genus (INPHARED host)",
      title    = "Phage–host co-occurrence: INPHARED-constrained pairs",
      subtitle = sprintf(
        "CLR-Spearman  |  %d samples (%d T, %d N)  |  filled circle = q<%.2f & |rho|>=%.2f  |  open circle = not significant",
        length(overlap_ids), length(t_ids), length(n_ids),
        FDR_THRESH, MIN_RHO)
    ) +
    theme(
      axis.text.x      = element_text(angle = 40, hjust = 1, size = 9),
      axis.text.y      = element_text(size = 9),
      strip.text       = element_text(size = 10, face = "bold"),
      legend.position  = "right",
      panel.grid       = element_blank(),
      panel.border     = element_rect(colour = "grey80", fill = NA),
      plot.subtitle    = element_text(size = 8, colour = "grey40")
    )

  fig_w <- max(7, uniqueN(plot_dt$viral_taxon)  * 1.3 + 4)
  fig_h <- max(5, uniqueN(plot_dt$bacterial_genus) * 0.45 + 3)
  ggsave(file.path(FIG, "inphared_dotplot_full.pdf"), p_dot,
         width = fig_w, height = fig_h)
  message(sprintf("\n  saved inphared_dotplot_full.pdf  (%.1f x %.1f in) [supplement]",
                  fig_w, fig_h))

  # ── Compact main figure: only taxa appearing in at least one significant pair ──
  # Significant = q < FDR_THRESH & |rho| >= MIN_RHO in ANY context
  sig_pairs <- res_fam[q < FDR_THRESH & abs(rho) >= MIN_RHO,
                        paste(viral_taxon, bacterial_genus, sep = "||")]
  sig_bact  <- unique(res_fam[paste(viral_taxon, bacterial_genus, sep="||") %in% sig_pairs,
                               bacterial_genus])
  sig_vfam  <- unique(res_fam[paste(viral_taxon, bacterial_genus, sep="||") %in% sig_pairs,
                               viral_taxon])

  plot_sig <- res_fam[bacterial_genus %in% sig_bact & viral_taxon %in% sig_vfam]
  plot_sig[, `:=`(
    sign        = fifelse(rho > 0, "positive (co-occur)", "negative (exclusion)"),
    significant = fifelse(q < FDR_THRESH & abs(rho) >= MIN_RHO, "q<0.20", "ns"),
    abs_rho     = abs(rho),
    context_f   = factor(context,
                          levels = c("all", "tumour", "normal"),
                          labels = c("All samples", "Tumour", "Normal"))
  )]
  plot_sig[, bacterial_genus := factor(bacterial_genus,
                                        levels = rev(res_fam[context=="all"][order(-abs(rho)),
                                                             unique(bacterial_genus)]))]
  plot_sig[, viral_taxon     := factor(viral_taxon,
                                        levels = res_fam[context=="all"][order(-abs(rho)),
                                                          unique(viral_taxon)])]

  p_main <- ggplot(plot_sig, aes(x = viral_taxon, y = bacterial_genus)) +
    geom_tile(fill = "grey97", colour = "grey88", linewidth = 0.3) +
    geom_point(aes(size = abs_rho, colour = sign, shape = significant),
               alpha = 0.9) +
    scale_size_continuous(range  = c(2, 9), name = "|rho|",
                          breaks = c(0.2, 0.3, 0.4, 0.5)) +
    scale_colour_manual(values = PAL_SIGN, name = "Correlation") +
    scale_shape_manual(values = c("q<0.20" = 16, "ns" = 1), name = "FDR") +
    facet_wrap(~context_f, ncol = 3) +
    labs(
      x        = "Phage family",
      y        = "Bacterial genus (INPHARED host)",
      title    = "Phage-host co-occurrence: INPHARED-constrained pairs",
      subtitle = sprintf(
        "CLR-Spearman  |  %d samples (%d T, %d N)  |  filled = q<%.2f & |rho|>=%.2f",
        length(overlap_ids), length(t_ids), length(n_ids), FDR_THRESH, MIN_RHO)
    ) +
    theme(
      axis.text.x   = element_text(angle = 40, hjust = 1, size = 9),
      axis.text.y   = element_text(size = 9),
      strip.text    = element_text(size = 10, face = "bold"),
      legend.position = "right",
      panel.grid    = element_blank(),
      panel.border  = element_rect(colour = "grey80", fill = NA),
      plot.subtitle = element_text(size = 8, colour = "grey40")
    )

  cw <- max(6, uniqueN(plot_sig$viral_taxon)  * 1.4 + 3)
  ch <- max(4, uniqueN(plot_sig$bacterial_genus) * 0.50 + 3)
  ggsave(file.path(FIG, "inphared_dotplot_main.pdf"), p_main,
         width = cw, height = ch)
  message(sprintf("  saved inphared_dotplot_main.pdf  (%.1f x %.1f in) [main figure]",
                  cw, ch))
}

# =============================================================================
# 9 · Rountreeviridae spotlight
# =============================================================================
rount_fam <- res_fam[grepl("ountree", viral_taxon, ignore.case = TRUE) &
                       context == "all"][order(p)]
rount_gen <- res_gen[grepl("ountree", viral_taxon, ignore.case = TRUE) &
                       context == "all"][order(p)]

if (nrow(rount_fam) + nrow(rount_gen) > 0) {
  message("\n=== ROUNTREEVIRIDAE INPHARED PAIRS ===")
  if (nrow(rount_fam)) {
    message("Family level:")
    print(rount_fam[, .(viral_taxon, bacterial_genus,
                         rho=round(rho,3), p=signif(p,3), q=signif(q,3))])
  }
  if (nrow(rount_gen)) {
    message("Genus level:")
    print(rount_gen[, .(viral_taxon, bacterial_genus,
                         rho=round(rho,3), p=signif(p,3), q=signif(q,3))])
  }
} else {
  message("\nRountreeviridae not found in INPHARED host table")
  message("(It is a recently described family — may have limited INPHARED coverage)")
  message("Checking manually for any Clostridia/Lachnospiraceae hosts of detected families...")
  clos_hosts <- inph_clean[host_genus %in% c("Clostridia", "Lachnospiraceae",
                                               "Clostridiaceae", "Lachnospira",
                                               "Butyrivibrio", "Roseburia",
                                               "Ruminococcus", "Blautia"),
                             .(phage_family, phage_genus, host_genus)]
  if (nrow(clos_hosts)) {
    message("  Phage families infecting Clostridia-related hosts:")
    print(unique(clos_hosts[phage_family %in% rownames(viral_fam)]))
  }
}

# =============================================================================
# 10 · Summary
# =============================================================================
message("\n", strrep("=", 64))
message("INPHARED NETWORK SUMMARY")
message(strrep("=", 64))
message(sprintf("  Viral families detected (prev filter): %d", nrow(viral_fam)))
message(sprintf("  With INPHARED host match:              %d  (%.0f%%)",
                uniqueN(pairs_fam$viral_taxon),
                100 * uniqueN(pairs_fam$viral_taxon) / max(1, nrow(viral_fam))))
message(sprintf("  Bacterial genera detected:             %d", nrow(bact_mat)))
message(sprintf("  Appearing as INPHARED hosts:           %d  (%.0f%%)",
                uniqueN(pairs_fam$bacterial_genus),
                100 * uniqueN(pairs_fam$bacterial_genus) / max(1, nrow(bact_mat))))
message(sprintf("  Total constrained pairs tested:        %d  (vs %d blind)",
                nrow(pairs_fam),
                nrow(bact_mat) * nrow(viral_fam)))
sig_n <- nrow(all_results[context=="all" & viral_rank=="phage_family" &
                             abs(rho)>=MIN_RHO & q<FDR_THRESH])
message(sprintf("  Significant pairs (|ρ|≥%.2f, q<%.2f): %d", MIN_RHO, FDR_THRESH, sig_n))
message(strrep("=", 64))
message(sprintf("\n  Table  → %s", file.path(OUT, "inphared_cooccurrence.tsv")))
message(sprintf("  Figure → %s\n", file.path(FIG, "inphared_dotplot.pdf")))
