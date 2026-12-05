# =============================================================================
# Viral PathSeq outputs -> interpretation and figures
#
# Everything here runs on the PathSeq score tables alone. No external database,
# no assembly, no host prediction. Paired tumour/normal design assumed.
#
# Requires: data.table, ggplot2, vegan
# =============================================================================

library(data.table)
library(ggplot2)
library(vegan)

# ---- config ----------------------------------------------------------------
BASE <- "C:/Users/kdcla/crc_virome"
DIR_N <- file.path(BASE, "pathseq_outputs/viral_N")
DIR_T <- file.path(BASE, "pathseq_outputs/viral_T")
OUT   <- file.path(BASE, "analysis"); dir.create(OUT, showWarnings = FALSE)
FIG   <- file.path(OUT, "figures");   dir.create(FIG, showWarnings = FALSE)

COUNT_COL <- "unambiguous"   # never `score`: it is a float that redistributes
                             # ambiguous reads, so it cannot go in a count model
MIN_READS <- 2               # detection floor; varied in the sensitivity block

theme_set(theme_minimal(base_size = 11))
PAL <- c(normal = "#94A3B8", tumour = "#0D9488")

# =============================================================================
# 1 · Read everything
# =============================================================================
# PathSeq stacks EVERY taxonomic rank in one file, with counts rolled up the
# tree. If you don't filter on `type` you count each read once per rank.
#
# `score_normalized` sums to 100 within each kingdom, so it is a within-kingdom
# percentage, not a cross-taxon abundance. Never used below.

read_one <- function(f) {
  d <- fread(f)
  # FIX: files are named *.virus.pathseq.txt (dot, not underscore, before virus)
  d[, sample_id := sub("\\.virus\\.pathseq\\.txt$", "", basename(f))]
  d
}

files <- c(list.files(DIR_N, pattern = "\\.pathseq\\.txt$", full.names = TRUE),
           list.files(DIR_T, pattern = "\\.pathseq\\.txt$", full.names = TRUE))
stopifnot(length(files) > 0)
raw <- rbindlist(lapply(files, read_one), fill = TRUE)
message(sprintf("read %d files, %d rows", length(files), nrow(raw)))

# =============================================================================
# 2 · Resolve the taxonomic lineage
# =============================================================================
# The `taxonomy` column is a pipe-delimited lineage of NAMES, and the `type`
# column gives the rank of each row. Because ancestor rows are present in the
# same file, you can build a name -> rank lookup and then resolve any species'
# genus, family, order and class from its own lineage string.
#
# This means you get taxonomic aggregation for free — no external database.

rank_of <- unique(raw[, .(name, type)])
rank_of <- rank_of[!duplicated(name)]
RANKMAP <- setNames(rank_of$type, rank_of$name)

ancestor_at <- function(lineage, want) {
  vapply(strsplit(lineage, "|", fixed = TRUE), function(parts) {
    hit <- parts[which(RANKMAP[parts] == want)]
    if (length(hit)) hit[length(hit)] else NA_character_
  }, character(1))
}

sp <- raw[type == "species"]
sp[, `:=`(genus  = ancestor_at(taxonomy, "genus"),
          family = ancestor_at(taxonomy, "family"),
          order  = ancestor_at(taxonomy, "order"),
          class  = ancestor_at(taxonomy, "class"))]

# phage vs eukaryotic virus, straight from the lineage
sp[, virus_type := fifelse(
  grepl("Caudoviricetes|Duplodnaviria|Uroviricota|Malgrandaviricetes|Faserviricetes",
        taxonomy), "phage",
  fifelse(grepl("Herpesvirales|Papillomaviridae|Polyomaviridae|Poxviridae|Adenoviridae|Anelloviridae|Retroviridae|Hepadnaviridae|Parvoviridae|Picornavirales",
                taxonomy), "eukaryotic_virus", "other"))]

message(sprintf("  lineage resolved: genus %.0f%%, family %.0f%%",
                100 * mean(!is.na(sp$genus)), 100 * mean(!is.na(sp$family))))

# ---- sample metadata off the filenames --------------------------------------
sp[, patient := sub("_[NT]$", "", sample_id)]
sp[, tissue  := fifelse(grepl("_T$", sample_id), "tumour", "normal")]

meta <- unique(sp[, .(sample_id, patient, tissue)])
root <- raw[type == "root", .(viral_reads = sum(get(COUNT_COL))), by = sample_id]
meta <- merge(meta, root, by = "sample_id", all.x = TRUE)
meta[, richness := sp[get(COUNT_COL) >= MIN_READS, .N, by = sample_id][
        match(meta$sample_id, sample_id), N]]
meta[is.na(richness), richness := 0L]

# keep only complete pairs for the paired analyses
complete <- meta[, .N, by = patient][N == 2, patient]
message(sprintf("  %d samples | %d patients | %d complete pairs",
                nrow(meta), uniqueN(meta$patient), length(complete)))

# =============================================================================
# 3 · Matrices at each rank
# =============================================================================
make_matrix <- function(level) {
  d <- sp[!is.na(get(level))]
  # FIX: get(level) does not work inside a dcast formula — build it as a string
  w <- dcast(d, as.formula(paste0(level, " ~ sample_id")),
             value.var = COUNT_COL, fun.aggregate = sum, fill = 0)
  m <- as.matrix(w[, -1]); rownames(m) <- w[[1]]
  m[, meta$sample_id, drop = FALSE]
}

MAT <- lapply(c(species = "name", genus = "genus", family = "family"), make_matrix)
CPM <- lapply(MAT, function(m) sweep(m, 2, pmax(1, colSums(m)), "/") * 1e6)

for (lv in names(MAT))
  message(sprintf("  %-8s matrix: %4d taxa x %d samples",
                  lv, nrow(MAT[[lv]]), ncol(MAT[[lv]])))

# =============================================================================
# 4 · QC — is the signal technical or biological?
# =============================================================================
# The single most important plot in this script. If richness climbs steadily
# with viral read count, then "diversity" is measuring library depth and any
# tumour/normal difference in depth will masquerade as a biological result.

p_qc <- ggplot(meta, aes(viral_reads, richness, colour = tissue)) +
  geom_point(alpha = .7) +
  geom_smooth(method = "lm", se = TRUE) +
  scale_x_log10() + scale_colour_manual(values = PAL) +
  labs(x = "Viral reads per sample (log10)", y = "Taxa detected",
       title = "Richness vs sequencing depth",
       subtitle = "A steep slope means richness is a depth metric, not a biological one")
ggsave(file.path(FIG, "01_richness_vs_depth.pdf"), p_qc, width = 7, height = 5)

# viral load by tissue, paired
p_load <- ggplot(meta[patient %in% complete], aes(tissue, viral_reads)) +
  geom_line(aes(group = patient), colour = "grey80") +
  geom_point(aes(colour = tissue), size = 2, alpha = .8) +
  scale_y_log10() + scale_colour_manual(values = PAL) +
  labs(x = NULL, y = "Viral reads (log10)", title = "Viral load, paired within patient")
ggsave(file.path(FIG, "02_viral_load_paired.pdf"), p_load, width = 5, height = 5)

w <- dcast(meta[patient %in% complete], patient ~ tissue, value.var = "viral_reads")
message("\nviral load, tumour vs normal (paired Wilcoxon):")
print(wilcox.test(w$tumour, w$normal, paired = TRUE))

# =============================================================================
# 5 · What is actually in there
# =============================================================================
# Rank-abundance: how concentrated is the signal? If one taxon carries most of
# the reads, every community-level statistic is really a statistic about it.

ra <- data.table(taxon = rownames(MAT$species),
                 total = rowSums(MAT$species))[order(-total)][total > 0]
ra[, rank := .I][, cum_frac := cumsum(total) / sum(total)]

p_ra <- ggplot(ra, aes(rank, total)) +
  geom_line(colour = "#0D9488") + geom_point(size = .8, alpha = .6) +
  scale_x_log10() + scale_y_log10() +
  labs(x = "Rank (log10)", y = "Total reads (log10)",
       title = "Rank-abundance across the cohort",
       subtitle = sprintf("Top taxon = %.0f%% of all viral reads; top 10 = %.0f%%",
                          100 * ra$cum_frac[1], 100 * ra$cum_frac[min(10, nrow(ra))]))
ggsave(file.path(FIG, "03_rank_abundance.pdf"), p_ra, width = 7, height = 5)

# composition at family level, tumour vs normal
comp <- melt(as.data.table(CPM$family, keep.rownames = "family"),
             id.vars = "family", variable.name = "sample_id", value.name = "cpm")
comp <- merge(comp, meta, by = "sample_id")
top_fam <- comp[, .(m = mean(cpm)), by = family][order(-m)][1:12, family]
comp[, fam_plot := fifelse(family %in% top_fam, family, "other")]

p_comp <- ggplot(comp[, .(cpm = sum(cpm)), by = .(sample_id, tissue, fam_plot)],
                 aes(reorder(sample_id, -cpm), cpm, fill = fam_plot)) +
  geom_col(position = "fill", width = 1) +
  facet_wrap(~tissue, scales = "free_x") +
  labs(x = "Sample", y = "Relative abundance", fill = "Family",
       title = "Viral family composition") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
ggsave(file.path(FIG, "04_composition_family.pdf"), p_comp, width = 12, height = 6)

# phage vs eukaryotic virus split
split_tab <- sp[get(COUNT_COL) >= MIN_READS,
                .(reads = sum(get(COUNT_COL)), taxa = .N),
                by = .(virus_type, tissue)]
fwrite(split_tab, file.path(OUT, "phage_vs_eukaryotic.tsv"), sep = "\t")
message("\nphage vs eukaryotic virus:"); print(split_tab)

# =============================================================================
# 6 · Alpha diversity, with the sensitivity analysis attached
# =============================================================================
# Diversity indices move a lot with the detection threshold. Reporting a single
# number invites the question "what if you'd used a different cutoff?" — so
# answer it up front.

shannon_v <- function(x) { x <- x[x > 0]; if (!length(x)) return(0); p <- x/sum(x); -sum(p*log(p)) }

div <- rbindlist(lapply(c(1, 2, 3, 5, 10, 20), function(t) {
  m <- MAT$species; m[m < t] <- 0
  data.table(threshold = t, sample_id = colnames(m),
             richness  = colSums(m > 0),
             shannon   = apply(m, 2, shannon_v),
             # FIX: estimateR crashes on all-zero columns; guard against it
             chao1     = apply(m, 2, function(x) {
               if (sum(x) == 0) return(NA_real_)
               estimateR(round(x))["S.chao1"]
             }),
             dominance = apply(m, 2, function(x) if (sum(x)) max(x)/sum(x) else NA))
}))
div <- merge(div, meta, by = "sample_id")
fwrite(div, file.path(OUT, "diversity_by_threshold.tsv"), sep = "\t")

p_div <- ggplot(div, aes(factor(threshold), shannon, fill = tissue)) +
  geom_boxplot(outlier.size = .5) +
  scale_fill_manual(values = PAL) +
  labs(x = "Detection threshold (reads)", y = "Shannon",
       title = "Alpha diversity across detection thresholds",
       subtitle = "If the tumour/normal gap flips or vanishes across panels, it is not real")
ggsave(file.path(FIG, "05_diversity_sensitivity.pdf"), p_div, width = 8, height = 5)

# paired tests at each threshold
message("\nShannon, tumour vs normal (paired Wilcoxon) by threshold:")
for (t in unique(div$threshold)) {
  d <- dcast(div[threshold == t & patient %in% complete], patient ~ tissue,
             value.var = "shannon")
  tt <- wilcox.test(d$tumour, d$normal, paired = TRUE)
  message(sprintf("  threshold %2d reads : V = %-8s p = %.3f  (median diff %+.3f)",
                  t, format(tt$statistic), tt$p.value,
                  median(d$tumour - d$normal, na.rm = TRUE)))
}

# =============================================================================
# 7 · Beta diversity
# =============================================================================
# Jaccard on presence/absence is the safer choice when most counts are small —
# Bray-Curtis lets a single abundant taxon dominate the distance.
# PERMANOVA must be stratified by patient or the pairing is ignored.

m  <- t(MAT$species); m <- m[, colSums(m) > 0, drop = FALSE]
pa <- (m >= MIN_READS) * 1
keep <- rowSums(pa) > 0
pa <- pa[keep, ]; md <- meta[match(rownames(pa), sample_id)]

dj  <- vegdist(pa, method = "jaccard", binary = TRUE)
pco <- cmdscale(dj, k = 2, eig = TRUE)
ve  <- round(100 * pco$eig[1:2] / sum(pco$eig[pco$eig > 0]), 1)

p_pcoa <- ggplot(data.table(md, PC1 = pco$points[,1], PC2 = pco$points[,2]),
                 aes(PC1, PC2, colour = tissue)) +
  geom_point(size = 2.5, alpha = .8) +
  stat_ellipse(level = .68) +
  scale_colour_manual(values = PAL) +
  labs(x = sprintf("PCo1 (%.1f%%)", ve[1]), y = sprintf("PCo2 (%.1f%%)", ve[2]),
       title = "PCoA, Jaccard distance")
ggsave(file.path(FIG, "06_pcoa_jaccard.pdf"), p_pcoa, width = 7, height = 5.5)

md_c <- md[patient %in% complete]
pa_c <- pa[md$patient %in% complete, ]
message("\nPERMANOVA (stratified by patient):")
print(adonis2(vegdist(pa_c, "jaccard", binary = TRUE) ~ tissue,
              data = md_c, permutations = 999,
              strata = md_c$patient))

# =============================================================================
# 8 · Per-taxon paired comparison
# =============================================================================
# Presence/absence with an exact test on discordant pairs. For sparse data this
# is more honest than a fold-change on counts of 2 vs 5, and it uses the paired
# design directly: only patients whose tumour and normal disagree carry
# information.

paired_test <- function(mat, level) {
  pres <- mat >= MIN_READS
  res <- rbindlist(lapply(rownames(pres), function(tx) {
    d <- data.table(sample_id = colnames(pres), v = pres[tx, ])
    d <- merge(d, meta[patient %in% complete], by = "sample_id")
    w <- dcast(d, patient ~ tissue, value.var = "v")
    w <- w[!is.na(tumour) & !is.na(normal)]
    b <- sum(w$tumour & !w$normal)      # tumour-only
    c_ <- sum(!w$tumour & w$normal)     # normal-only
    if (b + c_ == 0) return(NULL)
    bt <- binom.test(b, b + c_, 0.5)    # exact McNemar
    data.table(level = level, taxon = tx,
               n_tumour_only = b, n_normal_only = c_,
               prev_tumour = mean(w$tumour), prev_normal = mean(w$normal),
               odds_ratio = if (c_ == 0) Inf else b / c_,
               p = bt$p.value)
  }))
  if (nrow(res)) res[, q := p.adjust(p, "BH")][order(p)] else res
}

results <- rbindlist(lapply(names(MAT), function(lv) paired_test(MAT[[lv]], lv)),
                     fill = TRUE)
fwrite(results, file.path(OUT, "paired_taxon_tests.tsv"), sep = "\t")
message("\ntop paired results:")
print(head(results[order(p), .(level, taxon, n_tumour_only, n_normal_only, p, q)], 12))

# forest plot of the family-level results
fr <- results[level == "family" & is.finite(odds_ratio) & odds_ratio > 0]
if (nrow(fr)) {
  fr[, `:=`(lo = exp(log(odds_ratio) - 1.96 * sqrt(1/n_tumour_only + 1/n_normal_only)),
            hi = exp(log(odds_ratio) + 1.96 * sqrt(1/n_tumour_only + 1/n_normal_only)))]
  p_forest <- ggplot(fr, aes(odds_ratio, reorder(taxon, odds_ratio))) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey60") +
    geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#0D9488") +
    scale_x_log10() +
    labs(x = "Odds ratio, tumour vs normal (log scale)", y = NULL,
         title = "Paired enrichment by viral family",
         subtitle = "Right of the line = more often present in tumour") +
    theme(
      axis.text.y = element_text(size = 8),
      plot.margin = margin(t = 10, r = 20, b = 10, l = 10, unit = "pt")
    )
  # Height scales with number of families so labels never overlap
  forest_h <- max(6, nrow(fr) * 0.22 + 2)
  ggsave(file.path(FIG, "07_forest_family.pdf"), p_forest,
         width = 9, height = forest_h)
}

# =============================================================================
# 9 · Contamination diagnostic (no external data needed)
# =============================================================================
# Reagent contaminants show a signature shape: present in nearly every sample,
# always at low load. Real biology is patchier and, where present, more
# abundant. Salter et al. 2014, BMC Biology.

prev <- data.table(
  taxon        = rownames(MAT$species),
  prevalence   = rowMeans(MAT$species >= MIN_READS),
  mean_cpm_pos = apply(CPM$species, 1, function(x) if (any(x>0)) mean(x[x>0]) else 0),
  max_reads    = apply(MAT$species, 1, max))
prev <- merge(prev, unique(sp[, .(taxon = name, family, virus_type)]),
              by = "taxon", all.x = TRUE)
fwrite(prev, file.path(OUT, "taxon_prevalence.tsv"), sep = "\t")

p_prev <- ggplot(prev[mean_cpm_pos > 0],
                 aes(prevalence, mean_cpm_pos, colour = virus_type)) +
  geom_point(alpha = .7) + scale_y_log10() +
  labs(x = "Prevalence across cohort", y = "Mean CPM among positives",
       title = "Prevalence vs abundance",
       subtitle = "Top-left — everywhere but always faint — is the reagent signature")
ggsave(file.path(FIG, "08_prevalence_abundance.pdf"), p_prev, width = 7.5, height = 5.5)

# =============================================================================
# 10 · Within-pair concordance
# =============================================================================
# Something your design allows that most virome studies cannot do: ask how much
# a patient's tumour and their own normal resemble each other. High concordance
# for a taxon means it is present in the tissue but not tumour-associated —
# which is also how a contaminant behaves.

cc <- melt(as.data.table(CPM$species, keep.rownames = "taxon"),
           id.vars = "taxon", variable.name = "sample_id", value.name = "cpm")
cc <- merge(cc, meta, by = "sample_id")
cw <- dcast(cc[patient %in% complete], taxon + patient ~ tissue, value.var = "cpm")

p_conc <- ggplot(cw[tumour > 0 | normal > 0], aes(normal + 1, tumour + 1)) +
  geom_point(alpha = .25, size = 1, colour = "#0D9488") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
  scale_x_log10() + scale_y_log10() +
  labs(x = "Normal CPM + 1 (log10)", y = "Tumour CPM + 1 (log10)",
       title = "Within-patient concordance",
       subtitle = "Points on the diagonal are present in both; off-diagonal is where signal lives")
ggsave(file.path(FIG, "09_within_pair_concordance.pdf"), p_conc, width = 6.5, height = 6)

# =============================================================================
# 11 · Summary
# =============================================================================
fwrite(meta, file.path(OUT, "sample_summary.tsv"), sep = "\t")
saveRDS(list(MAT = MAT, CPM = CPM, meta = meta, sp = sp), file.path(OUT, "viral_data.rds"))

message("\n", strrep("=", 64))
message("SUMMARY")
message(strrep("=", 64))
message(sprintf("  samples                      %6d", nrow(meta)))
message(sprintf("  complete tumour/normal pairs %6d", length(complete)))
message(sprintf("  species / genera / families  %4d / %4d / %4d",
                nrow(MAT$species), nrow(MAT$genus), nrow(MAT$family)))
message(sprintf("  median viral reads/sample    %6.0f", median(meta$viral_reads)))
message(sprintf("  median richness/sample       %6.0f", median(meta$richness)))
message(sprintf("  top taxon share of all reads %5.1f%%", 100 * ra$cum_frac[1]))
message(strrep("=", 64))
message("\n  tables  -> ", OUT)
message("  figures -> ", FIG, "\n")

# NOTE: CRY1356, CRY1362, CRY1364 were previously in pathseq_outputs/unsorted/
# with an underscore convention (_virus.pathseq.txt). They have been renamed to
# the dot convention (.virus.pathseq.txt) and are now included in viral_N/viral_T.
