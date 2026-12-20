# 05 – Individuality: left-right similarity within participants
#
# Each participant was sampled on the left and right side at three sites:
# ocular surface (OSM), periocular skin (face) and fingertips (hand).
# Questions:
#   1. Is a participant's left sample more similar to their own right sample
#      than to the samples of other participants? (per site)
#   2. At which site is the individual signature strongest, i.e. are left-right
#      dissimilarity and individuality different between OSM, face and hand?
#   3. Does alpha diversity differ between the left and right side (hand,
#      face, OSM)?
#   4. Does alpha diversity differ between the sites (OSM, face, hand)?
# Run from the folder that contains the scripts.
# Runtime: a few minutes (repeated rarefaction).
#
# Input:   data/best_nb_tax_merged_freq_tax.tsv
#          (one row per ASV: id, Sequence, Taxon, Confidence, then one read
#          count column per sample; sample names "<participant>_<site><side>",
#          site O = OSM, F = face, H = hand, side L/R)
#
# Filtering and normalisation:
#   1. ASVs assigned to chloroplasts or mitochondria are removed.
#   2. All samples are rarefied to the same depth so that sites with very
#      different read depths (OSM vs. skin) can be compared. Samples with fewer
#      reads than this depth are excluded. Main analysis: 100 reads (the same
#      cut-off as in all other analyses); sensitivity analysis: 1,000 reads
#      (many OSM samples are lost).
#   3. Rarefaction is repeated 100 times; Bray-Curtis dissimilarities and alpha
#      diversity are the mean over the 100 repetitions (vegan::avgdist,
#      vegan::rrarefy).
#   Analyses are run at ASV level and at species level (ASVs summed per
#   species; ASVs without species assignment are kept as one group per deepest
#   available rank, e.g. "Streptococcus (unclassified)", so that all reads are
#   used).
#   Negative controls are not used.
#
# Statistics (per site, participants with both a left and a right sample):
#   Same participant   Bray-Curtis dissimilarity between the participant's
#   (left-right)       left and right sample.
#   Other participants mean Bray-Curtis dissimilarity of the participant's left
#                      and right sample to all samples of the same site from
#                      other participants.
#   Question 1         same vs. other participants: paired Wilcoxon signed-rank
#                      test across participants. Additionally a permutation
#                      test: left samples are randomly re-assigned to right
#                      samples (9,999 permutations); one-sided p = fraction of
#                      permutations with a mean left-right dissimilarity as low
#                      as the observed one.
#   Question 2         only participants with left and right samples at all
#                      three sites. Left-right dissimilarity and individuality
#                      (= other participants minus same participant; higher =
#                      stronger individual signature) compared across sites:
#                      Friedman test, then pairwise paired Wilcoxon signed-rank
#                      tests with Benjamini-Hochberg (FDR) correction.
#   Question 3         per site, ASV level: observed ASVs and Shannon index per
#                      sample, left vs. right side: paired Wilcoxon signed-rank
#                      test.
#   Question 4         ASV level: observed ASVs and Shannon index per sample,
#                      left and right sample averaged per participant;
#                      participants with all three sites. OSM vs. face vs. hand:
#                      Friedman test, then pairwise paired Wilcoxon signed-rank
#                      tests with Benjamini-Hochberg (FDR) correction.
#
# Output:  output/05_individuality/
#   left_right_<level>_<depth>.png/.tiff       figure Bray-Curtis (questions 1, 2), no titles
#                                              ASV level: Figure_4_left_right_asv_100 (Figure 4),
#                                              Figure_S3_left_right_asv_1000 (Figure S3);
#                                              species level: left_right_species_<depth>
#                                              A-C same vs. other participants per site
#                                              D left-right dissimilarity by site
#                                              E individuality by site
#                                              p-values in the panels: A-C Wilcoxon
#                                              and permutation, D-E Friedman and
#                                              pairwise Benjamini-Hochberg-adjusted
#   alpha_hand_left_right_<depth>.png/.tiff     figure alpha diversity, hand, ASV
#                                              level (question 3)
#   alpha_face_left_right_<depth>.png/.tiff     the same for the face and the OSM
#   alpha_osm_left_right_<depth>.png/.tiff
#   alpha_sites_<depth>.png/.tiff              figure alpha diversity by site, ASV
#                                              level (question 4): A observed ASVs,
#                                              B Shannon; Friedman and pairwise
#                                              Benjamini-Hochberg-adjusted p-values
#   individuality_results.xlsx                 all tests (levels and depths)
#   individuality_per_participant.xlsx         values per participant
#   console: values reported in the text (main analysis)

library(ggplot2)
library(patchwork)
library(vegan)
library(writexl)

depths     <- c(main = 100, sensitivity = 1000)   # rarefaction depths
iterations <- 100       # rarefaction repetitions
n_perm     <- 9999      # permutations
sites      <- c(OSM = "O", Face = "F", Hand = "H")
colours    <- c(OSM = "#1f78b4", Face = "#ff7f00", Hand = "#33a02c")
out_dir    <- "output/05_individuality"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(42)            # reproducible rarefaction and permutations

# 1. Load data -----------------------------------------------------------------
tab <- read.delim("data/best_nb_tax_merged_freq_tax.tsv", check.names = FALSE,
                  stringsAsFactors = FALSE)
tab <- tab[!grepl("Chloroplast|Mitochondria", tab$Taxon), ]
samples <- grep("^[0-9]+_[OFH][LR]$", names(tab), value = TRUE)   # participants only
counts  <- as.matrix(tab[, samples])

species_name <- function(taxon) {
  sapply(strsplit(taxon, ";"), function(parts) {
    values <- sub("^.*__", "", parts)
    prefix <- sub("^.:(.)__.*$", "\\1", parts)
    hit <- values[prefix == "s" & values != ""]
    if (length(hit)) return(gsub("_", " ", hit[1]))
    present <- values[values != ""]
    if (!length(present)) return("Unassigned")
    paste0(gsub("_", " ", present[length(present)]), " (unclassified)")
  })
}
levels_list <- list(ASV     = counts,
                    Species = rowsum(counts, group = species_name(tab$Taxon)))

# Samples of one site with at least `depth` reads, as samples x taxa matrix
site_matrix <- function(mat, site, depth) {
  x <- t(mat[, grep(paste0("_", sites[[site]], "[LR]$"), colnames(mat))])
  x <- x[rowSums(x) >= depth, , drop = FALSE]
  x[, colSums(x) > 0, drop = FALSE]
}
# Participants with both a left and a right sample among the given samples
paired_ids <- function(ids) names(which(table(sub("_.*", "", ids)) == 2))

# 2. Question 1: same vs. other participants (one site) ------------------------
# vegan warns that there are no singletons (DADA2 removes them); this does not
# affect rarefaction, so the warning is suppressed.
same_vs_other <- function(mat, site, depth) {
  x <- site_matrix(mat, site, depth)
  d <- as.matrix(suppressWarnings(avgdist(x, sample = depth, iterations = iterations,
                                          dmethod = "bray")))
  participant <- sub("_.*", "", rownames(d))
  ids   <- paired_ids(rownames(d))
  left  <- paste0(ids, "_", sites[[site]], "L")
  right <- paste0(ids, "_", sites[[site]], "R")

  same  <- d[cbind(left, right)]
  other <- sapply(ids, function(p) mean(d[paste0(p, "_", sites[[site]], c("L", "R")),
                                          participant != p]))
  wt <- wilcox.test(same, other, paired = TRUE, exact = FALSE)

  perm   <- replicate(n_perm, mean(d[cbind(sample(left), right)]))
  p_perm <- (sum(perm <= mean(same)) + 1) / (n_perm + 1)

  list(per_participant = data.frame(participant = ids, site = site, same = same,
                                    other = other, individuality = other - same,
                                    row.names = NULL),
       test = data.frame(site = site, n_participants = length(ids),
                         median_same = median(same), median_other = median(other),
                         p_wilcoxon = wt$p.value,
                         mean_same = mean(same), mean_random_pairs = mean(perm),
                         p_permutation = p_perm))
}

# 3. Question 2: compare sites ---------------------------------------------------
compare_sites <- function(pp, measure) {
  wide <- reshape(pp[, c("participant", "site", measure)], idvar = "participant",
                  timevar = "site", direction = "wide")
  names(wide) <- sub(paste0("^", measure, "\\."), "", names(wide))
  m <- as.matrix(na.omit(wide[, names(sites)]))      # participants with all three sites

  pairs <- combn(names(sites), 2, simplify = FALSE)
  p_raw <- sapply(pairs, function(s)
    wilcox.test(m[, s[1]], m[, s[2]], paired = TRUE, exact = FALSE)$p.value)
  rbind(
    data.frame(measure = measure, comparison = "OSM vs. Face vs. Hand",
               n_participants = nrow(m), median_1 = NA, median_2 = NA,
               test = "Friedman", p = friedman.test(m)$p.value, p_BH = NA),
    data.frame(measure = measure, comparison = sapply(pairs, paste, collapse = " vs. "),
               n_participants = nrow(m),
               median_1 = sapply(pairs, function(s) median(m[, s[1]])),
               median_2 = sapply(pairs, function(s) median(m[, s[2]])),
               test = "Wilcoxon signed-rank (paired)", p = p_raw,
               p_BH = p.adjust(p_raw, "BH")))
}

# 4. Questions 3 and 4: alpha diversity -----------------------------------------
# Observed taxa and Shannon index per sample of one site (mean of the rarefactions)
alpha_site <- function(mat, site, depth) {
  x <- site_matrix(mat, site, depth)
  a <- replicate(iterations, {
    r <- suppressWarnings(rrarefy(x, depth))
    cbind(Observed = specnumber(r), Shannon = diversity(r, "shannon"))
  })
  apply(a, c(1, 2), mean)
}

# Question 3: left vs. right (one site)
alpha_left_right <- function(mat, site, depth) {
  a <- alpha_site(mat, site, depth)
  ids   <- paired_ids(rownames(a))
  left  <- paste0(ids, "_", sites[[site]], "L")
  right <- paste0(ids, "_", sites[[site]], "R")

  list(per_participant = data.frame(participant = ids, site = site,
                                    Observed_L = a[left, "Observed"], Observed_R = a[right, "Observed"],
                                    Shannon_L  = a[left, "Shannon"],  Shannon_R  = a[right, "Shannon"],
                                    row.names = NULL),
       test = do.call(rbind, lapply(c("Observed", "Shannon"), function(m) {
         l <- a[left, m]; r <- a[right, m]
         data.frame(site = site, measure = m, n_participants = length(ids),
                    median_left = median(l), median_right = median(r),
                    median_diff_right_minus_left = median(r - l),
                    p_wilcoxon = wilcox.test(r, l, paired = TRUE, exact = FALSE)$p.value)
       })))
}

# Question 4: all sites, left and right sample averaged per participant
alpha_sites <- function(mat, depth) {
  do.call(rbind, lapply(names(sites), function(s) {
    a   <- alpha_site(mat, s, depth)
    pid <- sub("_.*", "", rownames(a))
    ids <- unique(pid)
    data.frame(participant = ids, site = s,
               n_samples = as.vector(table(pid)[ids]),
               Observed  = as.vector(tapply(a[, "Observed"], pid, mean)[ids]),
               Shannon   = as.vector(tapply(a[, "Shannon"],  pid, mean)[ids]),
               row.names = NULL)
  }))
}

# 5. Figures -------------------------------------------------------------------
p_text <- function(p) if (p < 0.001) "p < 0.001" else sprintf("p = %.2g", p)
# p-value bracket between x positions x1 and x2 at height y (no plot titles;
# p-values are shown inside the panels)
bracket <- function(x1, x2, y, label, tick)
  list(annotate("segment", x = c(x1, x1, x2), xend = c(x2, x1, x2), y = c(y, y, y), yend = c(y, y - tick, y - tick),
                linewidth = 0.4, colour = "grey20"),
       annotate("text", x = (x1 + x2) / 2, y = y + tick, label = label, size = 3.4, vjust = 0, lineheight = 0.9))
style  <- list(theme_minimal(base_size = 11),
               theme(legend.position = "none", axis.title.x = element_text(size = 12, face = "bold")))
paired_plot <- function(d, x_levels, fill) {     # boxplot + line per participant
  d$x <- factor(d$x, levels = x_levels)
  ggplot(d, aes(x, value)) +
    geom_boxplot(aes(fill = fill), alpha = 0.4, width = 0.5, outlier.shape = NA) +
    geom_line(aes(group = participant), colour = "grey60", linewidth = 0.3) +
    geom_point(size = 1.2, colour = "grey30") +
    scale_fill_manual(values = colours) + style
}

# Comparison of the three sites (participants with all sites): boxplots with
# Friedman and pairwise BH-adjusted Wilcoxon p-values
panel_compare <- function(pp, site_tests, measure, ylab) {
  complete <- names(which(table(pp$participant) == length(sites)))
  d <- pp[pp$participant %in% complete, ]
  long <- data.frame(participant = d$participant, x = d$site, fill = d$site,
                     value = d[[measure]])
  st  <- site_tests[site_tests$measure == measure, ]
  p_of <- function(cmp) st$p_BH[st$comparison == cmp]
  top <- max(long$value); r <- diff(range(long$value)); tk <- 0.02 * r
  paired_plot(long, names(sites)) +
    scale_y_continuous(breaks = pretty(range(long$value))) +   # no ticks above the data
    bracket(1, 2, top + 0.06 * r, p_text(p_of("OSM vs. Face")), tk) +
    bracket(2, 3, top + 0.06 * r, p_text(p_of("Face vs. Hand")), tk) +
    bracket(1, 3, top + 0.18 * r, p_text(p_of("OSM vs. Hand")), tk) +
    annotate("text", x = 2, y = top + 0.32 * r, size = 3.6, fontface = "bold",
             label = sprintf("Friedman %s", p_text(st$p[st$test == "Friedman"]))) +
    labs(x = NULL, y = ylab)
}

figure_beta <- function(pp, tests, site_tests, level, depth) {
  panel_site <- function(s) {
    d <- pp[pp$site == s, ]; t <- tests[tests$site == s, ]
    lab <- c("Same participant\n(left vs. right)", "Other\nparticipants")
    long <- data.frame(participant = rep(d$participant, 2), fill = s,
                       x = rep(lab, each = nrow(d)), value = c(d$same, d$other))
    paired_plot(long, lab) + coord_cartesian(ylim = c(0, 1.2)) +
      scale_y_continuous(breaks = seq(0, 1, 0.25)) +
      bracket(1, 2, 1.03, sprintf("Wilcoxon %s\npermutation %s",
                                  p_text(t$p_wilcoxon), p_text(t$p_permutation)), 0.02) +
      labs(x = s, y = "Bray-Curtis dissimilarity")   # site name on the x axis
  }
  ((panel_site("OSM") | panel_site("Face") | panel_site("Hand")) /
   (panel_compare(pp, site_tests, "same", "Bray-Curtis, left vs. right (same participant)") |
    panel_compare(pp, site_tests, "individuality", "Other participants minus same participant"))) +
    plot_annotation(tag_levels = "A")
}

figure_alpha_sites <- function(pa, ta) {
  (panel_compare(pa, ta, "Observed", "Observed ASVs") |
   panel_compare(pa, ta, "Shannon", "Shannon index")) +
    plot_annotation(tag_levels = "A")
}

figure_alpha <- function(pa, ta, depth, site = "Hand") {
  lab <- paste(c("Left", "Right"), c(OSM = "OSM", Face = "face", Hand = "hand")[[site]])
  panel <- function(m) {
    t <- ta[ta$measure == m, ]
    top <- max(c(pa[[paste0(m, "_L")]], pa[[paste0(m, "_R")]]))
    r <- diff(range(c(pa[[paste0(m, "_L")]], pa[[paste0(m, "_R")]])))
    long <- data.frame(participant = rep(pa$participant, 2), fill = site,
                       x = rep(lab, each = nrow(pa)),
                       value = c(pa[[paste0(m, "_L")]], pa[[paste0(m, "_R")]]))
    paired_plot(long, lab) +
      bracket(1, 2, top + 0.06 * r, sprintf("Wilcoxon %s", p_text(t$p_wilcoxon)), 0.02 * r) +
      labs(x = NULL, y = if (m == "Shannon") "Shannon index" else "Observed ASVs")
  }
  (panel("Observed") | panel("Shannon")) +
    plot_annotation(tag_levels = "A")
}

# 6. Run all analyses ----------------------------------------------------------
res <- list(q1 = list(), q2 = list(), q3 = list(), q4 = list(), beta_pp = list(),
            alpha_pp = list(), alpha_sites_pp = list())
add <- function(name, df, depth, level)
  res[[name]][[length(res[[name]]) + 1]] <<-
    cbind(analysis = names(depths)[depths == depth], depth = depth, level = level, df)

for (depth in depths) {
  for (level in names(levels_list)) {
    message(sprintf("Running %s level, depth %d ...", level, depth))
    mat <- levels_list[[level]]

    b  <- lapply(names(sites), function(s) same_vs_other(mat, s, depth))
    pp <- do.call(rbind, lapply(b, `[[`, "per_participant"))
    q1 <- do.call(rbind, lapply(b, `[[`, "test"))
    q2 <- rbind(compare_sites(pp, "same"), compare_sites(pp, "individuality"))

    add("q1", q1, depth, level); add("q2", q2, depth, level); add("beta_pp", pp, depth, level)

    stem <- sprintf("%s_%d", tolower(level), depth)
    g <- figure_beta(pp, q1, q2, level, depth)
    fig_name <- c(asv_100 = "Figure_4_left_right_asv_100", asv_1000 = "Figure_S3_left_right_asv_1000")[stem]
    if (is.na(fig_name)) fig_name <- paste0("left_right_", stem)
    ggsave(file.path(out_dir, paste0(fig_name, ".png")), g, width = 13, height = 9, dpi = 300, bg = "white")
    ggsave(file.path(out_dir, paste0(fig_name, ".tiff")), g, width = 13, height = 9, dpi = 1200, compression = "lzw", bg = "white")

    # Question 3: alpha diversity, hand only, ASV level
    if (level == "ASV") {
      a <- alpha_left_right(mat, "Hand", depth)
      add("q3", a$test, depth, level); add("alpha_pp", a$per_participant, depth, level)
      g <- figure_alpha(a$per_participant, a$test, depth)
      ggsave(file.path(out_dir, sprintf("alpha_hand_left_right_%d.png", depth)), g, width = 8, height = 4.5, dpi = 300, bg = "white")
      ggsave(file.path(out_dir, sprintf("alpha_hand_left_right_%d.tiff", depth)), g, width = 8, height = 4.5, dpi = 1200, compression = "lzw", bg = "white")
    }
  }
}

# Question 4: alpha diversity by site, ASV level (run after questions 1-3 so
# that their rarefactions stay unchanged)
for (depth in depths) {
  message(sprintf("Running alpha diversity by site, depth %d ...", depth))
  pa <- alpha_sites(levels_list$ASV, depth)
  q4 <- rbind(compare_sites(pa, "Observed"), compare_sites(pa, "Shannon"))
  add("q4", q4, depth, "ASV"); add("alpha_sites_pp", pa, depth, "ASV")
  g <- figure_alpha_sites(pa, q4)
  ggsave(file.path(out_dir, sprintf("alpha_sites_%d.png", depth)), g, width = 8, height = 4.5, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, sprintf("alpha_sites_%d.tiff", depth)), g, width = 8, height = 4.5, dpi = 1200, compression = "lzw", bg = "white")
}

# Question 3 for the face and the OSM (run last so that all results above stay
# unchanged)
for (depth in depths) {
  for (s in c("Face", "OSM")) {
    message(sprintf("Running alpha diversity left vs. right, %s, depth %d ...", s, depth))
    a <- alpha_left_right(levels_list$ASV, s, depth)
    add("q3", a$test, depth, "ASV"); add("alpha_pp", a$per_participant, depth, "ASV")
    g <- figure_alpha(a$per_participant, a$test, depth, s)
    stem <- sprintf("alpha_%s_left_right_%d", tolower(s), depth)
    ggsave(file.path(out_dir, paste0(stem, ".png")), g, width = 8, height = 4.5, dpi = 300, bg = "white")
    ggsave(file.path(out_dir, paste0(stem, ".tiff")), g, width = 8, height = 4.5, dpi = 1200, compression = "lzw", bg = "white")
  }
}
res <- lapply(res, function(x) do.call(rbind, x))
res$q3 <- res$q3[order(res$q3$depth, match(res$q3$site, names(sites))), ]   # sorted by depth and site

# 7. Save tables ---------------------------------------------------------------
round_df <- function(x) {
  n <- sapply(x, is.numeric)
  x[n] <- lapply(x[n], function(v) signif(v, 4))
  x
}
write_xlsx(list(q1_same_vs_other   = round_df(res$q1),
                q2_site_comparison = round_df(res$q2),
                q3_alpha_left_right = round_df(res$q3),
                q4_alpha_sites = round_df(res$q4)),
           file.path(out_dir, "individuality_results.xlsx"))
write_xlsx(list(bray_curtis = round_df(res$beta_pp), alpha = round_df(res$alpha_pp),
                alpha_sites = round_df(res$alpha_sites_pp)),
           file.path(out_dir, "individuality_per_participant.xlsx"))

# 8. Values reported in the text (main analysis, 100 reads) ---------------------
for (level in names(levels_list)) {
  cat(sprintf("\n===== %s level, rarefied to %d reads =====\n", level, depths[["main"]]))
  q1 <- res$q1[res$q1$depth == depths[["main"]] & res$q1$level == level, ]
  cat("Q1 same participant vs. other participants, median Bray-Curtis:\n")
  for (i in seq_len(nrow(q1)))
    cat(sprintf("  %-4s n = %d: %.2f vs. %.2f, Wilcoxon p = %.2g; permutation p = %.2g\n",
                q1$site[i], q1$n_participants[i], q1$median_same[i], q1$median_other[i],
                q1$p_wilcoxon[i], q1$p_permutation[i]))
  q2 <- res$q2[res$q2$depth == depths[["main"]] & res$q2$level == level, ]
  cat("Q2 comparison of sites:\n")
  for (i in seq_len(nrow(q2)))
    cat(sprintf("  %-13s %-22s n = %d  %s p = %.2g%s\n", q2$measure[i], q2$comparison[i],
                q2$n_participants[i],
                if (is.na(q2$median_1[i])) "" else sprintf("medians %.2f vs. %.2f,", q2$median_1[i], q2$median_2[i]),
                q2$p[i], if (is.na(q2$p_BH[i])) "" else sprintf(", BH-adjusted p = %.2g", q2$p_BH[i])))
}
q3 <- res$q3[res$q3$depth == depths[["main"]], ]
cat("\nQ3 alpha diversity, left vs. right (ASV level, median left vs. right):\n")
for (i in seq_len(nrow(q3)))
  cat(sprintf("  %-4s %-8s n = %d: %.2f vs. %.2f, Wilcoxon p = %.2g\n", q3$site[i], q3$measure[i],
              q3$n_participants[i], q3$median_left[i], q3$median_right[i], q3$p_wilcoxon[i]))
q4 <- res$q4[res$q4$depth == depths[["main"]], ]
pa <- res$alpha_sites_pp[res$alpha_sites_pp$depth == depths[["main"]], ]
pa <- pa[pa$participant %in% names(which(table(pa$participant) == length(sites))), ]
cat("\nQ4 alpha diversity by site (ASV level, left/right averaged), mean (SD) per site:\n")
for (m in c("Observed", "Shannon"))
  cat(sprintf("  %-8s %s\n", m, paste(sapply(names(sites), function(s) {
    v <- pa[pa$site == s, m]; sprintf("%s %.2f (%.2f)", s, mean(v), sd(v))
  }), collapse = ", ")))
for (i in seq_len(nrow(q4)))
  cat(sprintf("  %-8s %-22s n = %d  %s p = %.2g%s\n", q4$measure[i], q4$comparison[i],
              q4$n_participants[i],
              if (is.na(q4$median_1[i])) "" else sprintf("medians %.2f vs. %.2f,", q4$median_1[i], q4$median_2[i]),
              q4$p[i], if (is.na(q4$p_BH[i])) "" else sprintf(", BH-adjusted p = %.2g", q4$p_BH[i])))
message("Done. Results saved to ", out_dir)
