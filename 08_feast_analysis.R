# 08 – FEAST source tracking: where does the ocular surface microbiome come from?
#
# Questions:
#   1. Which fraction of each participant's ocular surface microbiome (OSM) can
#      be attributed to the own hand, own face, other participants' hands and
#      faces, and the negative controls, and which fraction remains unknown?
#   2. Do the own hand and own face contribute more than the hands and faces
#      of other participants (person-specific contribution)?
#   3. Is the contribution of the own hand associated with eye rubbing? And,
#      as a specificity check, is the contribution of the own face (which is
#      close to the eye irrespective of rubbing) not associated with it?
# Run from the folder that contains the scripts.
# Runtime: about 6 minutes per FEAST run (10 runs); finished runs are stored in
# output/08_feast_analysis/feast_runs/ and re-used. Delete that folder after
# any change to the data or settings.
# Requires FEAST from GitHub (remotes::install_github("cozygene/FEAST"), needs Rtools).
#
# Input:   data/best_nb_tax_merged_freq_tax.tsv
#          (one row per ASV: id, Sequence, Taxon, Confidence, then one read
#          count column per sample)
#          data/Finger_Eye_analysis_metadata.xlsx, sheet "Analysis"
#          (Frequency of eye rubbing/touch, Force of eye rubbing, CASE/CONTROL)
#
# Data preparation (ASV level):
#   ASVs assigned to chloroplasts or mitochondria are removed; samples with
#   < 100 reads are excluded; left and right samples are summed per site and
#   participant. Participants with OSM, face and hand samples are included.
#
# FEAST (Shenhav et al., Nat Methods 2019):
#   For each participant the OSM is the sink, with five sources:
#     own hand, own face        the participant's own samples
#     other hands, other faces  mean relative abundance profile of the hands /
#                               faces of all other participants
#     controls                  oxybuprocaine negative controls (pooled mean
#                               profile). Only the oxybuprocaine controls are
#                               used: the ocular samples were taken with
#                               oxybuprocaine, the water controls belong to the
#                               skin swabs.
#   The fraction not attributable to any source is "Unknown".
#   Settings: source-specific estimates per sink (different_sources_flag = 1),
#   1,000 EM iterations. FEAST rarefies sink and sources to the lowest depth,
#   which is random; FEAST is therefore run with 10 seeds (1-10) and the
#   contributions are averaged per participant before all tests.
#
# Statistics:
#   Own vs. other skin   paired Wilcoxon signed-rank test (own hand vs. other
#                        hands, own face vs. other faces, own hand vs. own face)
#   Eye rubbing          score = self-reported frequency + force of eye rubbing
#                        Spearman correlation of the contribution with the score;
#                        Mann-Whitney U test rubbers (score > 10) vs.
#                        non-rubbers (score <= 10).
#                        Tested for the own hand and, as specificity check, for
#                        the own face (no multiple-testing correction).
#                        Score components: Spearman correlation of the
#                        contribution with frequency and with force separately,
#                        and both together in a linear model on ranks
#                        (rank(contribution) ~ rank(frequency) + rank(force)),
#                        as frequency and force are correlated.
#   Allergy status       cases rub their eyes more than controls, so allergy
#                        status could explain the rubbing association. Own-hand
#                        contribution case vs. control: Mann-Whitney U test.
#                        Rubbing adjusted for case/control: linear model on
#                        ranks (rank-based ANCOVA, as the contributions are
#                        skewed), rank(own hand) ~ rubber + case/control and
#                        rank(own hand) ~ score + case/control.
#   Read depth           Spearman correlation of the contributions with log10
#                        OSM read depth (are contributions driven by shallow
#                        samples?).
#
# Output:  output/08_feast_analysis/
#   feast_runs/                       FEAST raw output per seed
#   feast.png/.tiff                    A contributions per participant, B own vs.
#                                     other skin, C own hand vs. eye rubbing
#                                     (own face vs. eye rubbing: tables and
#                                     console only, reported in the text)
#   Figure_6_feast.png/.tiff           same without titles (Figure 6 of the paper)
#   feast_results.xlsx                contributions per participant, summaries, tests
#   console: values reported in the text

suppressMessages(library(FEAST))
library(readxl)
library(writexl)
library(ggplot2)
library(patchwork)

min_reads  <- 100
em_iter    <- 1000
n_seeds    <- 10
scale_mean <- 1e6    # pooled sources: mean relative abundance x 1e6 as counts
rub_cut    <- 10     # rubber: score > 10
out_dir    <- "output/08_feast_analysis"
runs_dir   <- file.path(out_dir, "feast_runs")
dir.create(runs_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Load data -----------------------------------------------------------------
tab <- read.delim("data/best_nb_tax_merged_freq_tax.tsv", check.names = FALSE,
                  stringsAsFactors = FALSE)
tab <- tab[!grepl("Chloroplast|Mitochondria", tab$Taxon), ]
all_cols <- setdiff(names(tab), c("id", "Sequence", "Taxon", "Confidence"))
counts <- as.matrix(tab[, all_cols])
rownames(counts) <- tab$id

controls <- grep("^(Control_Oxy_|CO_)", all_cols, value = TRUE)     # oxybuprocaine only
samples  <- grep("^[0-9]+_[OFH][LR]$", all_cols, value = TRUE)
samples  <- samples[colSums(counts[, samples]) >= min_reads]

pid  <- sub("_.*", "", samples)
site <- c(O = "OSM", F = "Face", H = "Hand")[substr(sub("^[0-9]+_", "", samples), 1, 1)]
pooled <- t(rowsum(t(counts[, samples]), paste(pid, site, sep = "|")))
ps <- do.call(rbind, strsplit(colnames(pooled), "|", fixed = TRUE))
participants <- names(which(table(ps[, 1]) == 3))
col_of <- function(p, s) paste(p, s, sep = "|")

rel <- function(m) sweep(m, 2, pmax(colSums(m), 1), "/")
mean_profile    <- function(cols) round(rowMeans(rel(pooled[, cols, drop = FALSE])) * scale_mean)
control_profile <- round(rowMeans(rel(counts[, controls])) * scale_mean)
sources <- c("own hand", "own face", "other hands", "other faces", "controls")

# 2. FEAST input: every participant gets own copies of the sources -------------
build_input <- function() {
  rows <- list(); meta <- list()
  for (p in participants) {
    others <- setdiff(participants, p)
    q <- list(sink          = pooled[, col_of(p, "OSM")],
              `own hand`    = pooled[, col_of(p, "Hand")],
              `own face`    = pooled[, col_of(p, "Face")],
              `other hands` = mean_profile(col_of(others, "Hand")),
              `other faces` = mean_profile(col_of(others, "Face")),
              controls      = control_profile)
    for (n in names(q)) {
      name <- paste0("P", p, "_", gsub(" ", "_", n))
      rows[[name]] <- q[[n]]
      meta[[name]] <- data.frame(Env = n, SourceSink = ifelse(n == "sink", "Sink", "Source"),
                                 id = match(p, participants))      # id links sink and its sources
    }
  }
  C <- do.call(rbind, rows)
  storage.mode(C) <- "integer"
  C <- C[, colSums(C) > 0]
  metadata <- do.call(rbind, meta)
  rownames(metadata) <- names(meta)
  list(C = C, metadata = metadata)
}

# FEAST output: one row per sink, columns = sources ("P<id>_<source>_<Env>") + Unknown
read_feast <- function(file) {
  out <- read.table(file, sep = "\t", header = TRUE, check.names = FALSE)
  do.call(rbind, lapply(rownames(out), function(r) {
    p <- sub("^P([0-9]+)_.*", "\\1", r)
    vals <- sapply(sources, function(s) {
      k <- grep(paste0("^P", p, "_", gsub(" ", "_", s), "_"), names(out))
      sum(unlist(out[r, k]), na.rm = TRUE)
    })
    data.frame(participant = p, t(vals), Unknown = out[r, "Unknown"], check.names = FALSE)
  }))
}

# 3. Run FEAST with 10 seeds and average per participant ------------------------
input <- build_input()
project <- getwd()
runs <- do.call(rbind, lapply(seq_len(n_seeds), function(s) {
  name <- sprintf("feast_seed%02d", s)
  file <- file.path(runs_dir, paste0(name, "_source_contributions_matrix.txt"))
  if (!file.exists(file)) {
    set.seed(s)
    invisible(capture.output(
      FEAST(C = input$C, metadata = input$metadata, different_sources_flag = 1,
            EM_iterations = em_iter, dir_path = file.path(project, runs_dir), outfile = name)))
    setwd(project)                       # FEAST changes the working directory
  }
  message("FEAST seed ", s, " of ", n_seeds, " done")
  cbind(read_feast(file), seed = s)
}))
cols <- c(sources, "Unknown")
feast <- aggregate(runs[, cols], by = list(participant = runs$participant), FUN = mean)
feast$reads_OSM <- colSums(pooled[, col_of(feast$participant, "OSM")])

# Eye rubbing
meta <- as.data.frame(read_excel("data/Finger_Eye_analysis_metadata.xlsx", sheet = "Analysis"))
meta <- meta[!duplicated(meta$`patient nr.`), ]
im <- match(feast$participant, as.character(meta$`patient nr.`))
feast$frequency <- as.numeric(meta$`Frequency of eye rubbing/touch`)[im]
feast$force     <- as.numeric(meta$`Force of eye rubbing`)[im]
feast$score     <- feast$frequency + feast$force
feast$rubber <- factor(ifelse(feast$score > rub_cut, "Eye rubber", "Non-eye-rubber"), levels = c("Non-eye-rubber", "Eye rubber"))
feast$group  <- factor(meta$`CASE/CONTROL`[match(feast$participant, as.character(meta$`patient nr.`))],
                       levels = c("CONTROL", "CASE"))

# 4. Tests ---------------------------------------------------------------------
summary_tab <- data.frame(source = cols,
                          mean_pct   = 100 * colMeans(feast[, cols]),
                          median_pct = 100 * apply(feast[, cols], 2, median),
                          IQR_low    = 100 * apply(feast[, cols], 2, quantile, 0.25),
                          IQR_high   = 100 * apply(feast[, cols], 2, quantile, 0.75), row.names = NULL)

paired <- function(a, b, label) {
  data.frame(comparison = label, n = nrow(feast),
             median_1_pct = 100 * median(feast[[a]]), median_2_pct = 100 * median(feast[[b]]),
             n_first_higher = sum(feast[[a]] > feast[[b]]),
             p_wilcoxon = wilcox.test(feast[[a]], feast[[b]], paired = TRUE, exact = FALSE)$p.value)
}
own_other <- rbind(paired("own hand", "other hands", "Own hand vs. other hands"),
                   paired("own face", "other faces", "Own face vs. other faces"),
                   paired("own hand", "own face",    "Own hand vs. own face"))

rubbing <- do.call(rbind, lapply(c("own hand", "own face"), function(s) {
  ct <- cor.test(feast$score, feast[[s]], method = "spearman", exact = FALSE)
  a <- feast[[s]][feast$rubber == "Eye rubber"]; b <- feast[[s]][feast$rubber == "Non-eye-rubber"]
  data.frame(source = s, n = nrow(feast),
             spearman_rho = unname(ct$estimate), p_spearman = ct$p.value,
             n_rubber = length(a), n_non_rubber = length(b),
             median_rubber_pct = 100 * median(a), median_non_rubber_pct = 100 * median(b),
             p_mann_whitney = wilcox.test(a, b, exact = FALSE)$p.value)
}))

# Components of the score: frequency and force separately (Spearman), and both
# together in a linear model on ranks (they are correlated with each other)
freq_force <- cor.test(feast$frequency, feast$force, method = "spearman", exact = FALSE)
components <- do.call(rbind, lapply(c("own hand", "own face"), function(s) {
  sp <- lapply(c("frequency", "force"), function(x)
    cor.test(feast[[x]], feast[[s]], method = "spearman", exact = FALSE))
  j <- summary(lm(rank(feast[[s]]) ~ rank(feast$frequency) + rank(feast$force)))$coefficients
  data.frame(source = s, n = nrow(feast),
             rho_frequency = unname(sp[[1]]$estimate), p_frequency = sp[[1]]$p.value,
             rho_force = unname(sp[[2]]$estimate), p_force = sp[[2]]$p.value,
             joint_rank_coef_frequency = j[2, "Estimate"], joint_p_frequency = j[2, "Pr(>|t|)"],
             joint_rank_coef_force = j[3, "Estimate"], joint_p_force = j[3, "Pr(>|t|)"],
             rho_frequency_vs_force = unname(freq_force$estimate), p_frequency_vs_force = freq_force$p.value)
}))

# Allergy status: own-hand contribution by group, and rubbing adjusted for group
rank_term <- function(x, term) {
  s <- summary(lm(rank(feast$`own hand`) ~ x + feast$group))$coefficients
  s[grep("^x", rownames(s)), c("Estimate", "Pr(>|t|)")]
}
tab_rub <- table(feast$group, feast$rubber)
allergy <- rbind(
  data.frame(analysis = "Own hand: case vs. control", test = "Mann-Whitney U",
             n = sprintf("%d cases vs. %d controls", sum(feast$group == "CASE"), sum(feast$group == "CONTROL")),
             effect = sprintf("median %.1f %% vs. %.1f %%",
                              100 * median(feast$`own hand`[feast$group == "CASE"]),
                              100 * median(feast$`own hand`[feast$group == "CONTROL"])),
             p = wilcox.test(`own hand` ~ group, data = feast, exact = FALSE)$p.value),
  data.frame(analysis = "Own hand: rubber vs. non-rubber, adjusted for case/control",
             test = "Linear model on ranks", n = as.character(nrow(feast)),
             effect = sprintf("rank difference %.1f", rank_term(feast$rubber)[["Estimate"]]),
             p = rank_term(feast$rubber)[["Pr(>|t|)"]]),
  data.frame(analysis = "Own hand: rubbing score, adjusted for case/control",
             test = "Linear model on ranks", n = as.character(nrow(feast)),
             effect = sprintf("rank change %.2f per score point", rank_term(feast$score)[["Estimate"]]),
             p = rank_term(feast$score)[["Pr(>|t|)"]]),
  data.frame(analysis = "Rubbers among cases vs. controls", test = "Fisher's exact",
             n = as.character(nrow(feast)),
             effect = sprintf("rubbers: cases %d/%d, controls %d/%d",
                              tab_rub["CASE", "Eye rubber"], sum(tab_rub["CASE", ]),
                              tab_rub["CONTROL", "Eye rubber"], sum(tab_rub["CONTROL", ])),
             p = fisher.test(tab_rub)$p.value))

depth <- do.call(rbind, lapply(cols, function(s) {
  ct <- cor.test(log10(feast$reads_OSM), feast[[s]], method = "spearman", exact = FALSE)
  data.frame(source = s, rho_log10_reads_OSM = unname(ct$estimate), p = ct$p.value)
}))

# 5. Figure --------------------------------------------------------------------
p_text <- function(p) if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
colours <- c(`own hand` = "#33a02c", `own face` = "#ff7f00", `other hands` = "#b2df8a",
             `other faces` = "#fdbf6f", controls = "#e31a1c", Unknown = "grey75")
labels <- c(`own hand` = "Own hand", `own face` = "Own face", `other hands` = "Other participants' hands",
            `other faces` = "Other participants' faces", controls = "Negative controls",
            Unknown = "Unknown")
long <- do.call(rbind, lapply(cols, function(s)
  data.frame(participant = feast$participant, source = s, value = 100 * feast[[s]])))
long$source <- factor(long$source, levels = cols)
long$participant <- factor(long$participant,
                           levels = feast$participant[order(-(feast$`own hand` + feast$`own face`))])
p_bar <- ggplot(long, aes(participant, value, fill = source)) +
  geom_col(width = 0.9) +
  scale_fill_manual(values = colours, labels = labels, name = NULL) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(title = "Estimated origin of each participant's ocular surface microbiome (FEAST)",
       subtitle = sprintf("n = %d participants; mean of %d FEAST runs; sorted by own hand + own face",
                          nrow(feast), n_seeds),
       x = "Participant", y = "Estimated contribution (%)") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 7), panel.grid = element_blank())

pair_long <- rbind(
  data.frame(participant = feast$participant, site = "Hand", origin = "Own", value = feast$`own hand`),
  data.frame(participant = feast$participant, site = "Hand", origin = "Other participants", value = feast$`other hands`),
  data.frame(participant = feast$participant, site = "Face", origin = "Own", value = feast$`own face`),
  data.frame(participant = feast$participant, site = "Face", origin = "Other participants", value = feast$`other faces`))
pair_long$origin <- factor(pair_long$origin, levels = c("Own", "Other participants"))
pair_long$site <- factor(pair_long$site, levels = c("Hand", "Face"))
pair_lab <- data.frame(site = factor(c("Hand", "Face"), levels = c("Hand", "Face")),
                       label = paste("Wilcoxon", sapply(own_other$p_wilcoxon[1:2], p_text)))
p_pair <- ggplot(pair_long, aes(origin, 100 * value)) +
  geom_line(aes(group = participant), colour = "grey65", linewidth = 0.3) +
  geom_point(size = 1.5, colour = "grey25") +
  geom_text(data = pair_lab, aes(x = 1.5, y = Inf, label = label), vjust = 1.3, size = 3.2) +
  facet_wrap(~ site) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
  labs(title = "Own vs. other participants' skin", x = NULL, y = "Estimated contribution (%)") +
  theme_minimal(base_size = 10) + theme(strip.text = element_text(face = "bold"))

# Eye rubbing panels: scatter with regression (left) and rubber boxplot (right),
# same y-axis; values above y_max are drawn as triangles with their value
rubbing_panels <- function(s, title, y_max) {
  r <- rubbing[rubbing$source == s, ]
  d <- data.frame(participant = feast$participant, score = feast$score, rubber = feast$rubber,
                  value = 100 * feast[[s]])
  ylim <- c(min(-1, min(d$value)), y_max + 3)
  above <- d[d$value > y_max, ]
  fills <- c(`Non-eye-rubber` = "#a6cee3", `Eye rubber` = "#1f78b4")
  sc <- ggplot(d, aes(score, value)) +
    geom_vline(xintercept = rub_cut + 0.5, linetype = 2, colour = "grey55") +
    geom_smooth(method = "lm", formula = y ~ x, colour = "grey20", fill = "grey80",
                linewidth = 0.7, alpha = 0.5) +
    geom_point(data = d[d$value <= y_max, ], aes(fill = rubber), shape = 21, size = 2.4,
               colour = "white", stroke = 0.5, position = position_jitter(width = 0.15, height = 0, seed = 1)) +
    geom_point(data = above, aes(y = y_max - 0.6, fill = rubber), shape = 24, size = 2.8,
               colour = "white", stroke = 0.5, show.legend = FALSE) +
    geom_text(data = above, aes(y = y_max - 0.6, label = sprintf("%.1f %%", value)), hjust = -0.3, size = 3) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3, size = 3.2,
             label = sprintf("Spearman ρ = %.2f, %s", r$spearman_rho, p_text(r$p_spearman))) +
    scale_fill_manual(values = fills, name = NULL) +
    scale_x_continuous(breaks = seq(2, 18, 2)) +
    coord_cartesian(ylim = ylim) +
    labs(title = title, x = "Eye rubbing score (frequency + force)",
         y = sprintf("Contribution of %s (%%)", s)) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
  bx <- ggplot(d, aes(rubber, value, fill = rubber)) +
    geom_boxplot(alpha = 0.45, outlier.shape = NA, width = 0.55) +
    geom_point(data = d[d$value <= y_max, ], size = 1.5, colour = "grey20",
               position = position_jitter(width = 0.1, height = 0, seed = 1)) +   # fixed seed: same figure every run
    geom_point(data = above, aes(y = y_max - 0.6), shape = 24, size = 2.6, fill = "grey20", colour = "grey20") +
    annotate("text", x = 1.5, y = Inf, vjust = 1.3, size = 3.2,
             label = sprintf("Mann–Whitney %s", p_text(r$p_mann_whitney))) +
    scale_fill_manual(values = fills) +
    scale_x_discrete(labels = c(sprintf("Non-eye-rubber\n(n = %d)", r$n_non_rubber),
                                sprintf("Eye rubber\n(n = %d)", r$n_rubber))) +
    coord_cartesian(ylim = ylim) +
    labs(title = if (is.null(title)) NULL else " ", x = NULL, y = NULL) +
    theme_minimal(base_size = 10) + theme(legend.position = "none")
  wrap_elements(full = sc + bx + plot_layout(widths = c(1.3, 1)))
}
build_figure <- function(titles) {
  strip <- function(p) if (titles) p else p + labs(title = NULL, subtitle = NULL)
  p_hand <- rubbing_panels("own hand", if (titles) "Own hand vs. eye rubbing", y_max = 25)  # one outlier (48 %) as triangle
  fig <- strip(p_bar) / (strip(p_pair) | p_hand) +
    plot_layout(heights = c(1.1, 1)) +
    plot_annotation(tag_levels = "A")
  fig[[2]] <- fig[[2]] + plot_layout(widths = c(1, 1.6))
  fig
}
for (titles in c(TRUE, FALSE)) {
  name <- file.path(out_dir, if (titles) "feast" else "Figure_6_feast")
  fig <- build_figure(titles)
  ggsave(paste0(name, ".png"), fig, width = 16, height = 10, dpi = 300, bg = "white")
  ggsave(paste0(name, ".tiff"), fig, width = 16, height = 10, dpi = 1200, compression = "lzw", bg = "white")
}

# 6. Save tables ---------------------------------------------------------------
round_df <- function(x) { n <- sapply(x, is.numeric); x[n] <- lapply(x[n], signif, 4); x }
per_participant <- feast
per_participant[cols] <- lapply(per_participant[cols], function(v) 100 * v)    # in %
write_xlsx(list(summary = round_df(summary_tab), own_vs_other = round_df(own_other),
                eye_rubbing = round_df(rubbing), rubbing_components = round_df(components),
                allergy_status = round_df(allergy),
                read_depth = round_df(depth),
                per_participant_pct = round_df(per_participant), single_runs = runs),
           file.path(out_dir, "feast_results.xlsx"))

# 7. Values reported in the text -----------------------------------------------
cat(sprintf("FEAST, n = %d participants, mean of %d runs, oxybuprocaine controls as source\n",
            nrow(feast), n_seeds))
cat("Mean (median) contribution:\n")
for (i in seq_len(nrow(summary_tab)))
  cat(sprintf("  %-12s %5.1f %% (median %.1f %%)\n", summary_tab$source[i],
              summary_tab$mean_pct[i], summary_tab$median_pct[i]))
cat(sprintf("  own skin (hand + face) %.1f %%, other participants' skin %.1f %%\n",
            100 * mean(feast$`own hand` + feast$`own face`),
            100 * mean(feast$`other hands` + feast$`other faces`)))
cat(sprintf("  own skin > 50 %% in %d participants; unknown > 50 %% in %d; controls > 50 %% in %d\n",
            sum(feast$`own hand` + feast$`own face` > 0.5), sum(feast$Unknown > 0.5), sum(feast$controls > 0.5)))
cat("Own vs. other skin (paired Wilcoxon):\n")
for (i in seq_len(nrow(own_other)))
  cat(sprintf("  %-26s median %.1f %% vs. %.1f %%; first higher in %d of %d; %s\n", own_other$comparison[i],
              own_other$median_1_pct[i], own_other$median_2_pct[i], own_other$n_first_higher[i],
              own_other$n[i], p_text(own_other$p_wilcoxon[i])))
cat("Eye rubbing:\n")
for (i in seq_len(nrow(rubbing)))
  cat(sprintf("  %-9s Spearman rho = %.2f, %s; rubbers (n = %d) vs. non-rubbers (n = %d): median %.1f %% vs. %.1f %%, Mann-Whitney %s\n",
              rubbing$source[i], rubbing$spearman_rho[i], p_text(rubbing$p_spearman[i]),
              rubbing$n_rubber[i], rubbing$n_non_rubber[i], rubbing$median_rubber_pct[i],
              rubbing$median_non_rubber_pct[i], p_text(rubbing$p_mann_whitney[i])))
cat(sprintf("Score components (frequency vs. force: Spearman rho = %.2f, %s):\n",
            freq_force$estimate, p_text(freq_force$p.value)))
for (i in seq_len(nrow(components)))
  with(components[i, ], cat(sprintf(
    "  %-9s frequency rho = %.2f, %s; force rho = %.2f, %s; joint rank model: frequency coef %.2f (%s), force coef %.2f (%s)\n",
    source, rho_frequency, p_text(p_frequency), rho_force, p_text(p_force),
    joint_rank_coef_frequency, p_text(joint_p_frequency), joint_rank_coef_force, p_text(joint_p_force))))
cat("Allergy status:\n")
for (i in seq_len(nrow(allergy)))
  cat(sprintf("  %-58s %s; %s\n", allergy$analysis[i], allergy$effect[i], p_text(allergy$p[i])))
cat("Spearman correlation with log10 OSM read depth:\n")
for (i in seq_len(nrow(depth)))
  cat(sprintf("  %-12s rho = %5.2f, %s\n", depth$source[i], depth$rho_log10_reads_OSM[i], p_text(depth$p[i])))
message("Done. Results saved to ", out_dir)
