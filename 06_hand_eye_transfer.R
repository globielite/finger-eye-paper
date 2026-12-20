# 06 – Hand-eye transfer: identification of the own skin and laterality
#
# If bacteria are transferred between the hands (or face) and the eyes, the
# ocular microbiome of a participant should resemble their own skin more than
# the skin of other participants. If transfer happened mainly by rubbing an
# eye with the hand of the same side, each eye should also resemble the
# ipsilateral hand more than the contralateral hand.
# Questions:
#   1. Identification: among all participants' hands (and faces), is the
#      participant's own hand (face) the most similar to their ocular surface?
#   2. Laterality: is each eye more similar to the hand of the same side
#      (ipsilateral) than to the hand of the other side (contralateral)?
# Run from the folder that contains the scripts.
#
# Input:   data/best_nb_tax_merged_freq_tax.tsv
#          (one row per ASV: id, Sequence, Taxon, Confidence, then one read
#          count column per sample; sample names "<participant>_<site><side>",
#          site O = OSM, F = face, H = hand, side L/R)
#          data/Finger_Eye_analysis_metadata.xlsx, sheet "Analysis"
#          (Eye_rubbing (bilateral / one hand))
#
# Filtering (as in all analyses): ASVs assigned to chloroplasts or
# mitochondria are removed; samples with < 100 reads are excluded. All
# analyses are at ASV level. Negative controls are not used.
#
# 1. Identification of the own skin
#    Participants with ocular, hand and face samples; left and right samples
#    are summed per site (one OSM, one hand and one face profile per
#    participant). For each participant, all hand profiles (and, separately,
#    all face profiles) are ranked by their similarity to the participant's
#    OSM profile; the rank of the own profile is recorded (1 = most similar).
#    Two similarity measures:
#    a) Rare shared ASVs: sum over all ASVs found in both the OSM and the skin
#       profile, each weighted by 1 / (number of skin profiles carrying that
#       ASV). An ASV carried by few people counts much, an ASV carried by
#       everybody (e.g. the dominant Cutibacterium acnes ASV) counts little.
#       Hand and face profiles are rarefied to the same depth (1,000 reads;
#       mean of 20 rarefactions) so that more deeply sequenced
#       samples do not appear more similar; skin profiles below this depth are
#       excluded as candidates.
#    b) Bray-Curtis similarity (1 - Bray-Curtis dissimilarity) of relative
#       abundances, i.e. overall community composition.
#    Test: skin profiles are randomly re-assigned to participants (9,999
#    permutations); one-sided p for the number of participants with rank 1
#    and for the mean rank.
#
# 2. Laterality (hand)
#    Participants with both eyes (OR, OL) and both hands (HR, HL).
#    Bray-Curtis dissimilarity of relative abundances (unpooled samples):
#      ipsilateral   = mean of OR-HR and OL-HL
#      contralateral = mean of OR-HL and OL-HR
#    Every eye and every hand enters both means exactly once, so differences
#    between the eyes or between the hands (e.g. sequencing depth) cancel out.
#    Test: paired Wilcoxon signed-rank test and a sign-flip permutation test
#    (9,999 permutations, two-sided).
#    For comparison, in the same participants: dissimilarity of the eyes to
#    the own hands vs. to the hands of all other participants (mean over all
#    eye-hand pairs; paired Wilcoxon signed-rank test).
#    Self-reported eye rubbing pattern (metadata "Eye_rubbing (bilateral /
#    one hand)") is counted for all participants and for the participants of
#    the laterality analysis (tables and console only).
#
# Output:  output/06_hand_eye_transfer/
#   identification.png/.tiff    histograms of the rank of the own hand / face
#   Figure_S4_laterality.png/.tiff  (Figure S4) A ipsilateral vs. contralateral hand
#                              B own hands vs. other participants' hands
#   hand_eye_transfer.xlsx     tests and values per participant
#   console: values reported in the text

library(vegan)
library(readxl)
library(ggplot2)
library(patchwork)
library(writexl)

min_reads   <- 100
rare_depth  <- c(Hand = 1000, Face = 1000)   # rarefaction depth for rare shared ASVs
rare_iter   <- 20                            # rarefaction repetitions
n_perm      <- 9999
out_dir     <- "output/06_hand_eye_transfer"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(42)

# 1. Load data -----------------------------------------------------------------
tab <- read.delim("data/best_nb_tax_merged_freq_tax.tsv", check.names = FALSE,
                  stringsAsFactors = FALSE)
tab <- tab[!grepl("Chloroplast|Mitochondria", tab$Taxon), ]
samples <- grep("^[0-9]+_[OFH][LR]$", names(tab), value = TRUE)   # participants only
counts  <- as.matrix(tab[, samples])
counts  <- counts[, colSums(counts) >= min_reads]

# 2. Identification: profiles per participant and site --------------------------
site   <- c(O = "OSM", F = "Face", H = "Hand")[substr(sub("^[0-9]+_", "", colnames(counts)), 1, 1)]
pooled <- t(rowsum(t(counts), paste(sub("_.*", "", colnames(counts)), site, sep = "|")))
ps     <- do.call(rbind, strsplit(colnames(pooled), "|", fixed = TRUE))
participants <- names(which(table(ps[, 1]) == 3))          # OSM, face and hand present
profile <- function(s) { m <- pooled[, paste(participants, s, sep = "|")]; colnames(m) <- participants; m }
osm <- profile("OSM")

# Similarity matrices: rows = OSM of a participant, columns = skin candidates;
# higher value = more similar
similarity_bray <- function(skin) {
  a <- sweep(osm, 2, colSums(osm), "/")
  b <- sweep(profile(skin), 2, colSums(profile(skin)), "/")
  # for proportions, 1 - Bray-Curtis = sum of the element-wise minima
  s <- sapply(participants, function(q) colSums(pmin(a, b[, q])))
  matrix(s, nrow = length(participants), dimnames = list(participants, participants))
}
similarity_rare <- function(skin) {
  h <- profile(skin)
  candidates <- participants[colSums(h) >= rare_depth[[skin]]]
  in_osm <- osm > 0
  reps <- replicate(rare_iter, {
    r <- t(suppressWarnings(rrarefy(t(h[, candidates]), rare_depth[[skin]]))) > 0
    weight <- ifelse(rowSums(r) > 0, 1 / rowSums(r), 0)   # 1 / no. of skin profiles with the ASV
    sapply(candidates, function(q) colSums(in_osm * (r[, q] * weight)))
  }, simplify = "array")
  s <- apply(reps, c(1, 2), mean)
  dimnames(s) <- list(participants, candidates)
  s
}

identify <- function(s, measure, skin) {
  candidates <- colnames(s)
  rows <- intersect(participants, candidates)        # own skin must be a candidate
  rank_of <- function(assign) sapply(rows, function(p)
    rank(-s[p, ], ties.method = "average")[[assign[[p]]]])
  rank <- rank_of(setNames(rows, rows))
  perm <- replicate(n_perm, {
    r <- rank_of(setNames(sample(candidates, length(rows)), rows))
    c(top1 = sum(r == 1), mean = mean(r))
  })
  list(test = data.frame(skin = skin, measure = measure, n_participants = length(rows),
                         n_candidates = length(candidates),
                         rank1_observed = sum(rank == 1), rank1_chance = mean(perm["top1", ]),
                         top3_observed = sum(rank <= 3),
                         median_rank = median(rank), mean_rank = mean(rank),
                         mean_rank_chance = mean(perm["mean", ]),
                         p_rank1 = (sum(perm["top1", ] >= sum(rank == 1)) + 1) / (n_perm + 1),
                         p_mean_rank = (sum(perm["mean", ] <= mean(rank)) + 1) / (n_perm + 1)),
       ranks = data.frame(participant = rows, skin = skin, measure = measure, rank = rank,
                          n_candidates = length(candidates), row.names = NULL))
}

id_res <- list()
for (skin in c("Hand", "Face")) {
  id_res[[length(id_res) + 1]] <- identify(similarity_bray(skin), "Bray-Curtis", skin)
  id_res[[length(id_res) + 1]] <- identify(similarity_rare(skin), "Rare shared ASVs", skin)
}
id_tests <- do.call(rbind, lapply(id_res, `[[`, "test"))
id_ranks <- do.call(rbind, lapply(id_res, `[[`, "ranks"))

# 3. Laterality: ipsilateral vs. contralateral hand ----------------------------
rel <- sweep(counts, 2, colSums(counts), "/")
bc  <- function(a, b) sum(abs(rel[, a] - rel[, b])) / 2          # Bray-Curtis
lat_ids <- unique(sub("_.*", "", colnames(counts)))
lat_ids <- lat_ids[sapply(lat_ids, function(p) all(paste0(p, c("_OR", "_OL", "_HR", "_HL")) %in% colnames(counts)))]

lat <- do.call(rbind, lapply(lat_ids, function(p) {
  s <- function(x) paste0(p, "_", x)
  d <- c(OR_HR = bc(s("OR"), s("HR")), OL_HL = bc(s("OL"), s("HL")),
         OR_HL = bc(s("OR"), s("HL")), OL_HR = bc(s("OL"), s("HR")))
  other_hands <- paste0(rep(setdiff(lat_ids, p), each = 2), c("_HR", "_HL"))
  data.frame(participant = p, as.list(d),
             ipsilateral = mean(d[c("OR_HR", "OL_HL")]),
             contralateral = mean(d[c("OR_HL", "OL_HR")]),
             own_hands = mean(d),
             other_hands = mean(sapply(c(s("OR"), s("OL")), function(e)
               sapply(other_hands, function(h) bc(e, h)))))
}))

sign_flip <- function(diff) {
  null <- replicate(n_perm, mean(diff * sample(c(-1, 1), length(diff), replace = TRUE)))
  (sum(abs(null) >= abs(mean(diff))) + 1) / (n_perm + 1)
}
lat_tests <- rbind(
  data.frame(comparison = "Ipsilateral vs. contralateral hand", n_participants = nrow(lat),
             median_1 = median(lat$ipsilateral), median_2 = median(lat$contralateral),
             mean_1 = mean(lat$ipsilateral), mean_2 = mean(lat$contralateral),
             n_first_lower = sum(lat$ipsilateral < lat$contralateral),
             p_wilcoxon = wilcox.test(lat$ipsilateral, lat$contralateral, paired = TRUE, exact = FALSE)$p.value,
             p_permutation = sign_flip(lat$ipsilateral - lat$contralateral)),
  data.frame(comparison = "Own hands vs. other participants' hands", n_participants = nrow(lat),
             median_1 = median(lat$own_hands), median_2 = median(lat$other_hands),
             mean_1 = mean(lat$own_hands), mean_2 = mean(lat$other_hands),
             n_first_lower = sum(lat$own_hands < lat$other_hands),
             p_wilcoxon = wilcox.test(lat$own_hands, lat$other_hands, paired = TRUE, exact = FALSE)$p.value,
             p_permutation = NA))

# Self-reported eye rubbing pattern
meta <- as.data.frame(read_excel("data/Finger_Eye_analysis_metadata.xlsx", sheet = "Analysis"))
meta <- meta[!duplicated(meta$`patient nr.`), ]
pattern <- setNames(meta$`Eye_rubbing (bilateral / one hand)`, as.character(meta$`patient nr.`))
rub_pattern <- rbind(
  data.frame(participants = sprintf("All (n = %d)", length(pattern)),
             as.data.frame(table(pattern = pattern), responseName = "n")),
  data.frame(participants = sprintf("Laterality analysis (n = %d)", nrow(lat)),
             as.data.frame(table(pattern = pattern[lat$participant]), responseName = "n")))

# 4. Figures -------------------------------------------------------------------
p_text <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.2g", p))

r <- id_ranks
r$skin    <- factor(r$skin, levels = c("Hand", "Face"), labels = c("Own hand", "Own face"))
r$measure <- factor(r$measure, levels = c("Rare shared ASVs", "Bray-Curtis"))
lab <- id_tests
lab$skin    <- factor(lab$skin, levels = c("Hand", "Face"), labels = c("Own hand", "Own face"))
lab$measure <- factor(lab$measure, levels = levels(r$measure))
lab$text <- sprintf("Rank 1: %d of %d (chance %.1f), %s\nMedian rank %s of %d, %s",
                    lab$rank1_observed, lab$n_participants, lab$rank1_chance, p_text(lab$p_rank1),
                    format(lab$median_rank), lab$n_candidates, p_text(lab$p_mean_rank))
fig_id <- ggplot(r, aes(rank)) +
  geom_histogram(binwidth = 1, boundary = 0.5, fill = "#1f78b4", colour = "white") +
  geom_hline(aes(yintercept = n_participants / n_candidates), data = lab,
             linetype = "dashed", colour = "grey40") +
  geom_text(data = lab, aes(x = Inf, y = Inf, label = text), hjust = 1.02, vjust = 1.3,
            size = 3, lineheight = 0.95) +
  facet_grid(measure ~ skin) +
  scale_x_continuous(breaks = c(1, seq(5, 35, 5))) +
  labs(title = "Identification of the own skin from the ocular surface microbiome (ASV level)",
       subtitle = paste0("Rank of the participant's own sample among all participants' samples ",
                         "(1 = most similar to the participant's OSM); dashed line = expected by chance"),
       x = "Rank of own skin sample", y = "Participants") +
  theme_minimal(base_size = 10) +
  theme(strip.text = element_text(face = "bold", size = 10.5), panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "identification.png"), fig_id, width = 11, height = 7.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "identification.tiff"), fig_id, width = 11, height = 7.5, dpi = 1200, compression = "lzw", bg = "white")

paired_panel <- function(a, b, labels, fill, title, test) {
  long <- data.frame(participant = rep(lat$participant, 2),
                     x = factor(rep(labels, each = nrow(lat)), levels = labels),
                     value = c(lat[[a]], lat[[b]]))
  ggplot(long, aes(x, value)) +
    geom_boxplot(aes(fill = x), alpha = 0.4, width = 0.5, outlier.shape = NA) +
    geom_line(aes(group = participant), colour = "grey65", linewidth = 0.3) +
    geom_point(size = 1.2, colour = "grey25") +
    scale_fill_manual(values = setNames(fill, labels)) +
    labs(title = title, x = NULL, y = "Bray-Curtis dissimilarity eye - hand",
         subtitle = sprintf("Wilcoxon signed-rank %s; lower in %d of %d participants",
                            p_text(test$p_wilcoxon), test$n_first_lower, test$n_participants)) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none", plot.subtitle = element_text(size = 9))
}
fig_lat <- paired_panel("ipsilateral", "contralateral",
                        c("Ipsilateral\n(OR-HR, OL-HL)", "Contralateral\n(OR-HL, OL-HR)"),
                        c("#1f78b4", "#ff7f00"), "Same side vs. other side", lat_tests[1, ]) +
  paired_panel("own_hands", "other_hands", c("Own hands", "Other participants'\nhands"),
               c("#33a02c", "grey60"), "Own vs. other participants' hands", lat_tests[2, ]) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(out_dir, "Figure_S4_laterality.png"), fig_lat, width = 11, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Figure_S4_laterality.tiff"), fig_lat, width = 11, height = 5.5, dpi = 1200, compression = "lzw", bg = "white")

# 5. Save tables ---------------------------------------------------------------
round_df <- function(x) { n <- sapply(x, is.numeric); x[n] <- lapply(x[n], signif, 4); x }
write_xlsx(list(identification_tests = round_df(id_tests), identification_ranks = id_ranks,
                laterality_tests = round_df(lat_tests), laterality_per_participant = round_df(lat),
                eye_rubbing_pattern = rub_pattern),
           file.path(out_dir, "hand_eye_transfer.xlsx"))

# 6. Values reported in the text -----------------------------------------------
cat("Identification of the own skin from the OSM (ASV level):\n")
for (i in seq_len(nrow(id_tests))) {
  t <- id_tests[i, ]
  cat(sprintf("  %-4s %-16s rank 1 in %d of %d (%.0f %%; chance %.1f; %s); top 3 in %d; median rank %s; mean rank %.1f (chance %.1f; %s)\n",
              t$skin, t$measure, t$rank1_observed, t$n_participants,
              100 * t$rank1_observed / t$n_participants, t$rank1_chance, p_text(t$p_rank1),
              t$top3_observed, format(t$median_rank), t$mean_rank, t$mean_rank_chance,
              p_text(t$p_mean_rank)))
}
cat(sprintf("\nLaterality (n = %d), Bray-Curtis eye-hand, mean:\n", nrow(lat)))
for (i in seq_len(nrow(lat_tests))) {
  t <- lat_tests[i, ]
  cat(sprintf("  %-40s %.2f vs. %.2f; lower in %d of %d; Wilcoxon %s%s\n", t$comparison,
              t$mean_1, t$mean_2, t$n_first_lower, t$n_participants, p_text(t$p_wilcoxon),
              if (is.na(t$p_permutation)) "" else paste0("; permutation ", p_text(t$p_permutation))))
}
cat("\nSelf-reported eye rubbing pattern:\n")
for (i in seq_len(nrow(rub_pattern)))
  cat(sprintf("  %-32s %-30s %d\n", rub_pattern$participants[i], rub_pattern$pattern[i], rub_pattern$n[i]))
message("Done. Results saved to ", out_dir)
