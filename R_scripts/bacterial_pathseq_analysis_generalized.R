# =============================================================================
# Script 3 — Bacterial PathSeq analysis: QC, diversity, and paired enrichment
#
# Mirrors viral_pathseq_analysis.R for the bacterial fraction.
# Reads PathSeq bacterial outputs, resolves taxonomy, builds count matrices,
# and runs the full QC + diversity + paired T vs N pipeline.
#
# Figures produced (analysis/figures/bacteria/):
#   01_richness_vs_depth.pdf
#   02_bacterial_load_paired.pdf
#   03_rank_abundance.pdf
#   04_composition_phylum.pdf
#   05_diversity_sensitivity.pdf
#   06_pcoa_jaccard.pdf
#   07_forest_family.pdf
#   08_prevalence_abundance.pdf
#   09_within_pair_concordance.pdf
#
# Tables produced (analysis/):
#   bacterial_data.rds                  <- loaded by bacterial_clinical_screen.R
#   bacterial_paired_tests.tsv
#   bacterial_taxon_prevalence.tsv
#   bacterial_sample_summary.tsv
#
# Requires: data.table, ggplot2, vegan
# Run bacterial_clinical_screen.R afterwards for clinical association tests.
# =============================================================================

library(data.table)
library(ggplot2)
library(vegan)

# ── Config ────────────────────────────────────────────────────────────────────
BASE     <- "./"
DIR_N    <- "C:/users/mchlc/projects/LiGut-WGS-official/sample_downstream_analysis/group1"
DIR_T    <- "C:/users/mchlc/projects/LiGut-WGS-official/sample_downstream_analysis/group2"
OUT      <- "C:/users/mchlc/projects/LiGut-WGS-official/sample_downstream_analysis/analysis"
FIG      <- file.path(OUT,  "figures", "bacteria")
PAIRED   <- TRUE
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

COUNT_COL <- "unambiguous"
MIN_READS <- 2

theme_set(theme_minimal(base_size = 11))
PAL <- c(normal = "#94A3B8", tumour = "#0D9488")

# =============================================================================
# 1 · Read and parse all bacterial PathSeq files
# =============================================================================
message("Reading bacterial PathSeq files...")

read_one <- function(f) {
  d <- fread(f)
  d[, sample_id := sub("_bacteria\\.pathseq\\.txt$", "", basename(f))]
  d
}

files <- c(list.files(DIR_N, pattern = "\\.pathseq\\.txt$", full.names = TRUE),
           list.files(DIR_T, pattern = "\\.pathseq\\.txt$", full.names = TRUE))
print(files)
stopifnot(length(files) > 0)
raw <- rbindlist(lapply(files, read_one), fill = TRUE)
message(sprintf("  read %d files, %d rows", length(files), nrow(raw)))

# =============================================================================
# 2 · Resolve taxonomic lineage
# =============================================================================
rank_of <- unique(raw[, .(name, type)])
rank_of <- rank_of[!duplicated(name)]
RANKMAP <- setNames(rank_of$type, rank_of$name)

# Fast: split each UNIQUE taxonomy string once, then map back to all rows
resolve_rank_fast <- function(lineage_vec, want) {
  uniq      <- unique(lineage_vec)
  parts_lst <- strsplit(uniq, "|", fixed = TRUE)
  resolved  <- vapply(parts_lst, function(p) {
    hit <- p[RANKMAP[p] == want]
    if (length(hit)) hit[length(hit)] else NA_character_
  }, character(1))
  setNames(resolved, uniq)[lineage_vec]
}

sp <- raw[type == "species"]
sp[, `:=`(
  genus  = resolve_rank_fast(taxonomy, "genus"),
  family = resolve_rank_fast(taxonomy, "family"),
  phylum = resolve_rank_fast(taxonomy, "phylum")
)]

message(sprintf("  lineage resolved: genus %.0f%%, family %.0f%%, phylum %.0f%%",
                100 * mean(!is.na(sp$genus)),
                100 * mean(!is.na(sp$family)),
                100 * mean(!is.na(sp$phylum))))

# ── Sample metadata from filenames ───────────────────────────────────────────
sp[, patient := sub("_[NT]$", "", sample_id)]
sp[, tissue  := fifelse(grepl("_T$", sample_id), "tumour", "normal")]

meta     <- unique(sp[, .(sample_id, patient, tissue)])
bact_dom <- raw[type == "domain" & name == "Bacteria",
                .(bact_reads = sum(get(COUNT_COL))), by = sample_id]
meta     <- merge(meta, bact_dom, by = "sample_id", all.x = TRUE)
meta[is.na(bact_reads), bact_reads := 0L]

meta[, richness := sp[get(COUNT_COL) >= MIN_READS, .N, by = sample_id][
       match(meta$sample_id, sample_id), N]]
meta[is.na(richness), richness := 0L]

complete <- meta[, .N, by = patient][N == 2, patient]
message(sprintf("  %d samples | %d patients | %d complete pairs",
                nrow(meta), uniqueN(meta$patient), length(complete)))

# =============================================================================
# 3 · Build count matrices
# =============================================================================
message("Building count matrices...")

make_matrix <- function(level) {
  d <- sp[!is.na(get(level))]
  w <- dcast(d, as.formula(paste0(level, " ~ sample_id")),
             value.var = COUNT_COL, fun.aggregate = sum, fill = 0L)
  m <- as.matrix(w[, -1]); rownames(m) <- w[[1]]
  m[, meta$sample_id, drop = FALSE]
}

MAT <- lapply(c(species = "name", genus = "genus", family = "family"), make_matrix)
CPM <- lapply(MAT, function(m) sweep(m, 2, pmax(1L, colSums(m)), "/") * 1e6)

for (lv in names(MAT))
  message(sprintf("  %-8s matrix: %4d taxa x %d samples",
                  lv, nrow(MAT[[lv]]), ncol(MAT[[lv]])))

saveRDS(list(MAT = MAT, CPM = CPM, meta = meta, sp = sp),
        file.path(OUT, "bacterial_data.rds"))
message("Saved: bacterial_data.rds")

# =============================================================================
# 4 · QC — richness vs depth
# =============================================================================
message("Generating QC figures...")

p_qc <- ggplot(meta, aes(bact_reads, richness, colour = tissue)) +
  geom_point(alpha = .7) +
  geom_smooth(method = "lm", se = TRUE) +
  scale_x_log10() + scale_colour_manual(values = PAL) +
  labs(x = "Bacterial reads per sample (log10)", y = "Species detected",
       title = "Richness vs sequencing depth",
       subtitle = "A steep slope means richness is tracking depth, not biology")
ggsave(file.path(FIG, "01_richness_vs_depth.pdf"), p_qc, width = 7, height = 5)

# Bacterial load by tissue, paired
p_load <- ggplot(meta[patient %in% complete], aes(tissue, bact_reads)) +
  geom_line(aes(group = patient), colour = "grey80") +
  geom_point(aes(colour = tissue), size = 2, alpha = .8) +
  scale_y_log10() + scale_colour_manual(values = PAL) +
  labs(x = NULL, y = "Bacterial reads (log10)",
       title = "Bacterial load, paired within patient")
ggsave(file.path(FIG, "02_bacterial_load_paired.pdf"), p_load, width = 5, height = 5)

w <- dcast(meta[patient %in% complete], patient ~ tissue, value.var = "bact_reads")
message("\nbacterial load, tumour vs normal (paired Wilcoxon):")
print(wilcox.test(w$tumour, w$normal, paired = TRUE))

# =============================================================================
# 5 · Rank-abundance
# =============================================================================
ra <- data.table(taxon = rownames(MAT$species),
                 total = rowSums(MAT$species))[order(-total)][total > 0]
ra[, rank := .I][, cum_frac := cumsum(total) / sum(total)]

p_ra <- ggplot(ra, aes(rank, total)) +
  geom_line(colour = "#0D9488") + geom_point(size = .6, alpha = .5) +
  scale_x_log10() + scale_y_log10() +
  labs(x = "Rank (log10)", y = "Total reads (log10)",
       title = "Rank-abundance across the cohort",
       subtitle = sprintf("Top taxon = %.0f%% of all bacterial reads; top 10 = %.0f%%",
                          100 * ra$cum_frac[1], 100 * ra$cum_frac[min(10, nrow(ra))]))
ggsave(file.path(FIG, "03_rank_abundance.pdf"), p_ra, width = 7, height = 5)

# =============================================================================
# 6 · Composition — top 12 phyla, stacked bar
# =============================================================================
comp <- melt(as.data.table(CPM$family, keep.rownames = "family"),
             id.vars = "family", variable.name = "sample_id", value.name = "cpm")
comp <- merge(comp, meta, by = "sample_id")
comp <- merge(comp, unique(sp[, .(family, phylum)]), by = "family", all.x = TRUE)

top_phyla <- comp[, .(m = mean(cpm)), by = phylum][order(-m)][1:12, phylum]
comp[, phylum_plot := fifelse(!is.na(phylum) & phylum %in% top_phyla, phylum, "other")]

p_comp <- ggplot(comp[, .(cpm = sum(cpm)), by = .(sample_id, tissue, phylum_plot)],
                 aes(reorder(sample_id, -cpm), cpm, fill = phylum_plot)) +
  geom_col(position = "fill", width = 1) +
  facet_wrap(~tissue, scales = "free_x") +
  labs(x = "Sample", y = "Relative abundance", fill = "Phylum",
       title = "Bacterial phylum composition") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
ggsave(file.path(FIG, "04_composition_phylum.pdf"), p_comp, width = 12, height = 6)

# =============================================================================
# 7 · Alpha diversity sensitivity
# =============================================================================
shannon_v <- function(x) {
  x <- x[x > 0]; if (!length(x)) return(0)
  p <- x / sum(x); -sum(p * log(p))
}

div <- rbindlist(lapply(c(1, 2, 3, 5, 10, 20), function(t) {
  m <- MAT$species; m[m < t] <- 0
  data.table(threshold = t, sample_id = colnames(m),
             richness  = colSums(m > 0),
             shannon   = apply(m, 2, shannon_v),
             chao1     = apply(m, 2, function(x) {
               if (sum(x) == 0) return(NA_real_)
               estimateR(round(x))["S.chao1"]
             }),
             dominance = apply(m, 2, function(x) if (sum(x)) max(x)/sum(x) else NA))
}))
div <- merge(div, meta, by = "sample_id")
fwrite(div, file.path(OUT, "bacterial_diversity_by_threshold.tsv"), sep = "\t")

p_div <- ggplot(div, aes(factor(threshold), shannon, fill = tissue)) +
  geom_boxplot(outlier.size = .5) +
  scale_fill_manual(values = PAL) +
  labs(x = "Detection threshold (reads)", y = "Shannon",
       title = "Alpha diversity across detection thresholds",
       subtitle = "If the tumour/normal gap flips or vanishes across panels, it is not real")
ggsave(file.path(FIG, "05_diversity_sensitivity.pdf"), p_div, width = 8, height = 5)

message("\nShannon, tumour vs normal (paired Wilcoxon) by threshold:")
for (t in unique(div$threshold)) {
  d  <- dcast(div[threshold == t & patient %in% complete], patient ~ tissue,
              value.var = "shannon")
  tt <- wilcox.test(d$tumour, d$normal, paired = TRUE)
  message(sprintf("  threshold %2d reads : p = %.3f  (median diff %+.3f)",
                  t, tt$p.value, median(d$tumour - d$normal, na.rm = TRUE)))
}

# =============================================================================
# 8 · Beta diversity — PCoA on Jaccard
# =============================================================================
m_b  <- t(MAT$species); m_b <- m_b[, colSums(m_b) > 0, drop = FALSE]
pa   <- (m_b >= MIN_READS) * 1
keep <- rowSums(pa) > 0
pa   <- pa[keep, ]; md <- meta[match(rownames(pa), sample_id)]

dj   <- vegdist(pa, method = "jaccard", binary = TRUE)
pco  <- cmdscale(dj, k = 2, eig = TRUE)
ve   <- round(100 * pco$eig[1:2] / sum(pco$eig[pco$eig > 0]), 1)

p_pcoa <- ggplot(data.table(md, PC1 = pco$points[,1], PC2 = pco$points[,2]),
                 aes(PC1, PC2, colour = tissue)) +
  geom_point(size = 2.5, alpha = .8) +
  stat_ellipse(level = .68) +
  scale_colour_manual(values = PAL) +
  labs(x = sprintf("PCo1 (%.1f%%)", ve[1]), y = sprintf("PCo2 (%.1f%%)", ve[2]),
       title = "PCoA, Jaccard distance (bacteria)")
ggsave(file.path(FIG, "06_pcoa_jaccard.pdf"), p_pcoa, width = 7, height = 5.5)

md_c <- md[patient %in% complete]
pa_c <- pa[md$patient %in% complete, ]
message("\nPERMANOVA (stratified by patient):")
print(adonis2(vegdist(pa_c, "jaccard", binary = TRUE) ~ tissue,
              data = md_c, permutations = 999, strata = md_c$patient))

# =============================================================================
# 9 · Per-taxon paired comparison (tumour vs normal)
# =============================================================================
paired_test <- function(mat, level) {
  pres <- mat >= MIN_READS
  res  <- rbindlist(lapply(rownames(pres), function(tx) {
    d <- data.table(sample_id = colnames(pres), v = pres[tx, ])
    d <- merge(d, meta[patient %in% complete], by = "sample_id")
    w <- dcast(d, patient ~ tissue, value.var = "v")
    w <- w[!is.na(tumour) & !is.na(normal)]
    b  <- sum(w$tumour & !w$normal)
    c_ <- sum(!w$tumour & w$normal)
    if (b + c_ == 0) return(NULL)
    bt <- binom.test(b, b + c_, 0.5)
    data.table(level = level, taxon = tx,
               n_tumour_only = b, n_normal_only = c_,
               prev_tumour = mean(w$tumour), prev_normal = mean(w$normal),
               odds_ratio  = if (c_ == 0) Inf else b / c_,
               p = bt$p.value)
  }))
  if (nrow(res)) res[, q := p.adjust(p, "BH")][order(p)] else res
}

results_paired <- rbindlist(
  lapply(names(MAT), function(lv) paired_test(MAT[[lv]], lv)), fill = TRUE)
fwrite(results_paired, file.path(OUT, "bacterial_paired_tests.tsv"), sep = "\t")
message("\ntop paired results:")
print(head(results_paired[order(p), .(level, taxon, n_tumour_only, n_normal_only, p, q)], 12))

# Forest plot — family-level paired enrichment
fr <- results_paired[level == "family" & is.finite(odds_ratio) & odds_ratio > 0]
if (nrow(fr)) {
  fr[, `:=`(lo = exp(log(odds_ratio) - 1.96 * sqrt(1/n_tumour_only + 1/n_normal_only)),
            hi = exp(log(odds_ratio) + 1.96 * sqrt(1/n_tumour_only + 1/n_normal_only)))]
  p_forest <- ggplot(fr, aes(odds_ratio, reorder(taxon, odds_ratio))) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey60") +
    geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#0D9488") +
    scale_x_log10() +
    labs(x = "Odds ratio, tumour vs normal (log scale)", y = NULL,
         title = "Paired enrichment by bacterial family",
         subtitle = "Right of the line = more often present in tumour") +
    theme(axis.text.y  = element_text(size = 7),
          plot.margin  = margin(t=10, r=20, b=10, l=10, unit="pt"))
  forest_h <- max(6, nrow(fr) * 0.18 + 2)
  ggsave(file.path(FIG, "07_forest_family.pdf"), p_forest, width = 10, height = forest_h)
}

# =============================================================================
# 10 · Contamination diagnostic — prevalence vs abundance
# =============================================================================
prev_tab <- data.table(
  taxon        = rownames(MAT$species),
  prevalence   = rowMeans(MAT$species >= MIN_READS),
  mean_cpm_pos = apply(CPM$species, 1, function(x) if (any(x>0)) mean(x[x>0]) else 0),
  max_reads    = apply(MAT$species, 1, max))
prev_tab <- merge(prev_tab, unique(sp[, .(taxon = name, family, phylum)]),
                  by = "taxon", all.x = TRUE)
fwrite(prev_tab, file.path(OUT, "bacterial_taxon_prevalence.tsv"), sep = "\t")

p_prev <- ggplot(prev_tab[mean_cpm_pos > 0],
                 aes(prevalence, mean_cpm_pos, colour = phylum)) +
  geom_point(alpha = .6) + scale_y_log10() +
  labs(x = "Prevalence across cohort", y = "Mean CPM among positives",
       title = "Prevalence vs abundance (contamination diagnostic)",
       subtitle = "Top-left corner — everywhere but always faint — is the reagent signature") +
  theme(legend.position = "none")
ggsave(file.path(FIG, "08_prevalence_abundance.pdf"), p_prev, width = 7.5, height = 5.5)

# =============================================================================
# 11 · Within-pair concordance
# =============================================================================
cc <- melt(as.data.table(CPM$species, keep.rownames = "taxon"),
           id.vars = "taxon", variable.name = "sample_id", value.name = "cpm")
cc <- merge(cc, meta, by = "sample_id")
cw <- dcast(cc[patient %in% complete], taxon + patient ~ tissue, value.var = "cpm")

p_conc <- ggplot(cw[tumour > 0 | normal > 0], aes(normal + 1, tumour + 1)) +
  geom_point(alpha = .2, size = .8, colour = "#0D9488") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
  scale_x_log10() + scale_y_log10() +
  labs(x = "Normal CPM + 1 (log10)", y = "Tumour CPM + 1 (log10)",
       title = "Within-patient concordance",
       subtitle = "Points on the diagonal are present in both; off-diagonal is where signal lives")
ggsave(file.path(FIG, "09_within_pair_concordance.pdf"), p_conc, width = 6.5, height = 6)

fwrite(meta, file.path(OUT, "bacterial_sample_summary.tsv"), sep = "\t")

# =============================================================================
# Summary
# =============================================================================
message("\n", strrep("=", 64))
message("BACTERIAL PATHSEQ ANALYSIS COMPLETE")
message(strrep("=", 64))
message(sprintf("  samples                      %6d", nrow(meta)))
message(sprintf("  complete tumour/normal pairs %6d", length(complete)))
message(sprintf("  species / genera / families  %4d / %4d / %4d",
                nrow(MAT$species), nrow(MAT$genus), nrow(MAT$family)))
message(sprintf("  median bact reads/sample     %6.0f", median(meta$bact_reads, na.rm=TRUE)))
message(sprintf("  median richness/sample       %6.0f", median(meta$richness)))
message(sprintf("  top taxon share of reads     %5.1f%%", 100 * ra$cum_frac[1]))
message(strrep("=", 64))
message("  tables  -> ", OUT)
message("  figures -> ", FIG)
message("  next    -> run bacterial_clinical_screen.R for clinical associations\n")
