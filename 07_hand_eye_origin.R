# 07 – Hand-eye origin: candidate ocular species (MaAsLin3) and where ocular
#      ASVs are found on the skin
#
# Questions:
#   1. Are ocular species associated with eye rubbing or contact lens wear?
#      Differential abundance and prevalence with MaAsLin3.
#   2. Candidate species: in participants carrying the species on the ocular
#      surface (OSM), is the same ASV also found on their own face and hand?
#   3. ASV level: does the OSM share more ASVs with the participant's own skin
#      than with other participants' skin, and is this most evident for rare
#      ASVs? Where are the ocular ASVs found on the skin?
# Run from the folder that contains the scripts.
# Runtime: a few minutes (MaAsLin3, permutations).
#
# Input:   data/best_nb_tax_merged_freq_tax.tsv
#          (one row per ASV: id, Sequence, Taxon, Confidence, then one read
#          count column per sample; sample names "<participant>_<site><side>",
#          site O = OSM, F = face, H = hand, side L/R)
#          data/Finger_Eye_analysis_metadata.xlsx, sheet "Analysis"
#          (Frequency of eye rubbing/touch, Force of eye rubbing, CL (yes/no))
#
# Filtering (as in all analyses): ASVs assigned to chloroplasts or
# mitochondria are removed; samples with < 100 reads are excluded. Negative
# controls are not used.
#
# 1. MaAsLin3 (OSM, species level)
#    One eye per participant, because the two eyes of a participant are not
#    independent: the eye with more reads (the choice depends only on
#    sequencing depth, not on group or species). ASVs are summed per species;
#    ASVs without species assignment are grouped per deepest rank
#    ("<genus> (unclassified)"), "Unassigned" is removed.
#    Three separate models:
#      rubber   eye rubbers vs. non-eye-rubbers (reference); eye rubbing
#               score = frequency + force, eye rubber = score > 10 (as in 01,
#               08 and 09)
#      score    eye rubbing score as a continuous variable (coef per point;
#               table and console only, not used for the candidate figure)
#      cl       contact lens wear yes vs. no (reference: no)
#    MaAsLin3 fits two models per species:
#      abundance   linear model of log2 relative abundance in the samples in
#                  which the species is present
#      prevalence  logistic model of presence/absence
#    Settings: total-sum scaling, log transformation, minimum prevalence 10 %,
#    Benjamini-Hochberg correction (q), q < 0.25 considered noteworthy
#    (MaAsLin default). log10(read depth) is included as a covariate in both
#    models: OSM read depth ranges from 100 to > 100,000 reads, and both the
#    detection of a species and its relative abundance depend on depth (a
#    contaminant with a constant number of reads reaches a high relative
#    abundance in shallow samples).
#    Candidate species = species classified to species level with p < 0.05 in
#    the abundance or prevalence model of the rubber or cl comparison (no
#    species reached q < 0.25, so candidates are exploratory).
#    Abundance results are only considered if the species is present in at
#    least 3 participants of each group (for score: of each eye rubbing
#    group), because the abundance model uses only the samples in which the
#    species is present (this excludes Streptococcus oralis E 351036, present
#    in only 1 contact lens wearer, and Moraxella A sp002478835, present in
#    only 1 non-eye-rubber).
#
# 2. Candidate species (figure: one row and one panel letter per candidate,
#    currently A Corynebacterium kroppenstedtii, contact lens wear;
#    B Streptococcus oralis E 351036, eye rubbing)
#    S. oralis is added as a trend (eye rubbing prevalence p = 0.07, the
#    lowest eye rubbing prevalence p; oral species with plausible hand-to-eye
#    transfer), see trend_candidates.
#    Left:  prevalence in the OSM by group (same eye as in MaAsLin3).
#    Right: one tile per participant and site for all participants carrying
#           the species in the OSM (OSM = MaAsLin3 eye; face and hand = left
#           and right pooled). Light grey = species not detected. Coloured
#           stripes = ASVs of the participant's own OSM (one colour per ASV,
#           same colour in all participants); brown bar = all other ASVs of
#           the species on the face / hand (not in the own OSM), pooled.
#           Lines connect the same ASV in the own OSM and own face (straight)
#           or own hand (curved).
#
# 3. Ocular ASVs on the skin (the two panels after the candidates, currently
#    C and D)
#    Participants with OSM, face and hand samples; left and right pooled per
#    site. Present = at least 1 read.
#    C  Species level view of where ocular ASVs are found on the skin. Species
#       (classified to species level) found in the OSM of >= 5 participants
#       and with >= 2 ASVs in total (only then can participants carry
#       different, personal variants). No criterion on the skin, so that
#       species rare on the skin are shown as well. Every ASV
#       of the species detected in a participant's OSM (participant x ASV) is
#       classified as found on the own hand and own face, own hand only, own
#       face only, or not on the own skin. Diamond = proportion found on the
#       hand or face of a random other participant (expected by chance).
#       Test: skin samples randomly re-assigned to participants (9,999
#       permutations, one-sided), Benjamini-Hochberg correction across species.
#       The same test is also done for the hand and the face separately (own
#       hand vs. random other participant's hand, own face vs. random other
#       participant's face; tables and console only). For every ocular ASV
#       detection the number of other participants carrying the ASV on their
#       hand / face is listed (how rare the shared ASV is).
#       Species level (tables and console): for the candidate species and the
#       species in C, number of participants carrying the species in the OSM
#       (both eyes pooled), on the face and on the hand, and how many OSM
#       carriers also carry it on the own face and own hand.
#    D  Rare ASVs: rarity of an ASV = fraction of participants whose hand
#       (face) carries it. For several thresholds (ASVs on <= 5 %, <= 10 %,
#       <= 20 % of participants, and all ASVs) the number of ASVs shared
#       between each participant's OSM and own hand (face) is summed over
#       participants and compared with a null distribution in which hands
#       (faces) are randomly re-assigned to participants (9,999 permutations;
#       one-sided p). Enrichment = observed / expected by chance.
#       Additionally per participant (threshold 10 %): rare ASVs shared with
#       the own hand vs. mean over other participants' hands, paired
#       Wilcoxon signed-rank test (one-sided).
#
# Output:  output/07_hand_eye_origin/
#   maaslin3/<comparison>/        full MaAsLin3 output (rubber, score, cl)
#   hand_eye_origin.png/.tiff      A-B candidate species (one letter per
#                                 candidate), C ocular ASVs of OSM species on
#                                 the own skin, D enrichment of shared ASVs by
#                                 rarity
#   Figure_5_hand_eye_origin.png/.tiff  same without titles (Figure 5 of the paper)
#   hand_eye_origin.xlsx          MaAsLin3 results, candidate values, species
#                                 per site (species_sites), species classes and
#                                 tests (hand or face, hand, face), every ocular
#                                 ASV detection (ocular_asv_detections), rare
#                                 ASV tests, shared rare ASVs
#   console: values reported in the text

library(readxl)
library(writexl)
library(maaslin3)
library(ggplot2)
library(patchwork)

min_reads  <- 100
min_prev   <- 0.10     # MaAsLin3 minimum prevalence
p_cand     <- 0.05     # nominal p for candidate species
rub_cut    <- 10       # eye rubber: score > 10
rarity     <- c(0.05, 0.10, 0.20, 1)   # 1 = all ASVs
main_rare  <- 0.10
n_perm     <- 9999
out_dir    <- "output/07_hand_eye_origin"
dir.create(file.path(out_dir, "maaslin3"), showWarnings = FALSE, recursive = TRUE)
set.seed(42)

# 1. Load data -----------------------------------------------------------------
tab <- read.delim("data/best_nb_tax_merged_freq_tax.tsv", check.names = FALSE,
                  stringsAsFactors = FALSE)
tab <- tab[!grepl("Chloroplast|Mitochondria", tab$Taxon), ]
samples <- grep("^[0-9]+_[OFH][LR]$", names(tab), value = TRUE)
counts  <- as.matrix(tab[, samples])
rownames(counts) <- substr(tab$id, 1, 10)                 # short ASV names
counts  <- counts[, colSums(counts) >= min_reads]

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
asv_species <- setNames(species_name(tab$Taxon), rownames(counts))
# Names shown in the figure: GTDB cluster suffix of S. oralis dropped (only this
# cluster occurs in the OSM; tables and console keep the full GTDB name)
show_name <- function(x) sub("^Streptococcus oralis E 351036$", "Streptococcus oralis", x)

meta <- as.data.frame(read_excel("data/Finger_Eye_analysis_metadata.xlsx", sheet = "Analysis"))
person_meta <- meta[!duplicated(meta$`patient nr.`), ]
groups <- data.frame(participant = as.character(person_meta$`patient nr.`),
                     score = as.numeric(person_meta$`Frequency of eye rubbing/touch`) +
                             as.numeric(person_meta$`Force of eye rubbing`),
                     cl = person_meta$`CL (yes/no)`)
groups$rubber <- ifelse(groups$score > rub_cut, "yes", "no")

# variable = MaAsLin3 term; group = grouping for carrier counts and plots
rubbing_levels  <- c(no = "Non-eye-rubber", yes = "Eye rubber")
rubbing_colours <- c("Non-eye-rubber" = "#1f78b4", "Eye rubber" = "#e31a1c")
comparisons <- list(
  rubber = list(variable = "rubber", group = "rubber", title = "Eye rubbing", reference = "no",
                levels = rubbing_levels, colours = rubbing_colours),
  score  = list(variable = "score", group = "rubber", title = "Eye rubbing score (per point)", reference = NULL,
                levels = rubbing_levels, colours = rubbing_colours),
  cl     = list(variable = "cl", group = "cl", title = "Contact lens wear", reference = "no",
                levels = c(no = "No contact lenses", yes = "Contact lenses"),
                colours = c("No contact lenses" = "#33a02c", "Contact lenses" = "#6a3d9a")))
group_of <- function(ids, comp) {
  v <- comparisons[[comp]]
  factor(unname(v$levels[groups[[v$group]][match(ids, groups$participant)]]), levels = v$levels)
}

# 2. MaAsLin3 on the OSM -------------------------------------------------------
osm_cols  <- grep("_O[LR]$", colnames(counts), value = TRUE)
osm_reads <- colSums(counts[, osm_cols])
best_eye  <- tapply(osm_cols, sub("_.*", "", osm_cols), function(s) s[which.max(osm_reads[s])])
eye_ids   <- names(best_eye)

species_osm <- rowsum(counts[, best_eye], asv_species)
species_osm <- species_osm[rownames(species_osm) != "Unassigned", , drop = FALSE]
colnames(species_osm) <- eye_ids
maaslin_data <- as.data.frame(t(species_osm))             # participants as rows
idx <- match(eye_ids, groups$participant)
maaslin_meta <- data.frame(rubber = factor(groups$rubber[idx], levels = c("no", "yes")),
                           score  = groups$score[idx],
                           cl     = factor(groups$cl[idx], levels = c("no", "yes")),
                           log10_reads = log10(osm_reads[best_eye]), row.names = eye_ids)
original_name <- setNames(colnames(maaslin_data), make.names(colnames(maaslin_data)))

run_maaslin3 <- function(comp) {
  v <- comparisons[[comp]]
  m <- maaslin_meta[!is.na(maaslin_meta[[v$variable]]), ]
  fit <- maaslin3(input_data = maaslin_data[rownames(m), , drop = FALSE], input_metadata = m,
                  output = file.path(out_dir, "maaslin3", comp),
                  formula = paste("~", v$variable, "+ log10_reads"),
                  reference = if (!is.null(v$reference)) paste(v$variable, v$reference, sep = ","),
                  normalization = "TSS", transform = "LOG", min_prevalence = min_prev,
                  correction = "BH", standardize = FALSE,
                  plot_summary_plot = FALSE, plot_associations = FALSE,
                  verbosity = "ERROR", cores = 1)
  do.call(rbind, lapply(c("abundance", "prevalence"), function(model) {
    r <- fit[[paste0("fit_data_", model)]]$results
    r <- r[r$metadata == v$variable, ]
    sp <- ifelse(r$feature %in% names(original_name), original_name[r$feature], r$feature)
    present <- function(lvl) sapply(sp, function(s) sum(maaslin_data[rownames(m)[m[[v$group]] == lvl], s] > 0))
    lv <- names(v$levels)
    data.frame(comparison = comp, comparison_title = v$title, model = model, species = sp,
               n_participants = nrow(m),
               present_reference = sprintf("%d/%d", present(lv[1]), sum(m[[v$group]] == lv[1])),
               present_other     = sprintf("%d/%d", present(lv[2]), sum(m[[v$group]] == lv[2])),
               coef = r$coef, se = r$stderr, p = r$pval_individual, q = r$qval_individual,
               error = r$error, row.names = NULL)
  }))
}
maaslin <- do.call(rbind, lapply(names(comparisons), run_maaslin3))
maaslin <- maaslin[order(maaslin$comparison, maaslin$model, maaslin$p), ]

min_carriers <- function(r) min(as.integer(sub("/.*", "", c(r$present_reference, r$present_other))))
enough <- maaslin$model == "prevalence" |
  sapply(seq_len(nrow(maaslin)), function(i) min_carriers(maaslin[i, ]) >= 3)
candidates <- maaslin[!is.na(maaslin$p) & maaslin$p < p_cand & enough & maaslin$comparison != "score" &
                      !grepl("\\(unclassified\\)$", maaslin$species), ]
candidates <- candidates[order(candidates$comparison, candidates$p), ]
candidates <- candidates[!duplicated(candidates$species), c("species", "comparison", "model", "p")]
# Additional candidate shown as a trend (p >= 0.05): Streptococcus oralis and
# eye rubbing (lowest eye rubbing prevalence p; oral species, plausible
# hand-to-eye transfer)
trend_candidates <- data.frame(species = "Streptococcus oralis E 351036", comparison = "rubber",
                               model = "prevalence")
trend_candidates <- merge(trend_candidates, maaslin[, c("species", "comparison", "model", "p")])
candidates <- rbind(candidates, trend_candidates[, names(candidates)])
candidates$trend <- candidates$p >= p_cand

# 3. Candidate species: abundance and ASVs per participant and site -------------
site_short <- c(O = "OSM", F = "Face", H = "Hand")
sites      <- c("OSM", "Face", "Hand")
pid  <- sub("_.*", "", colnames(counts))
site <- site_short[substr(sub("^[0-9]+_", "", colnames(counts)), 1, 1)]
keep <- site != "OSM" | colnames(counts) %in% best_eye     # OSM = MaAsLin3 eye
cand_profile <- t(rowsum(t(counts[, keep]), paste(pid[keep], site[keep], sep = "|")))

# One colour per ASV found in the OSM of a carrier (same colour in all
# participants). On the face and hand only the ASVs of the participant's own
# OSM are coloured; all other ASVs of the species are pooled in one brown bar.
asv_colours <- c("#E69F00", "#56B4E9", "#CC79A7", "#F0E442", "#D55E00", "#0072B2", "#009E73",
                 "#882255", "#999933", "#44AA99", "#AA4499", "#6699CC", "#DDCC77", "#117733", "#332288")
other_colour <- "#8C6D31"   # brown, not used for single ASVs
other_asvs  <- "ASVs not in own OSM"

abundance_data <- function(sp, comp) {
  asvs <- names(asv_species)[asv_species == sp]
  d <- data.frame(participant = eye_ids, sample = unname(best_eye))
  d$rel_pct <- 100 * colSums(counts[asvs, d$sample, drop = FALSE]) / osm_reads[d$sample]
  d$group <- group_of(d$participant, comp)
  d$species <- sp
  d[!is.na(d$group), ]
}

tile_data <- function(sp, comp) {
  v <- comparisons[[comp]]
  asvs <- names(asv_species)[asv_species == sp]
  osm_p <- paste(eye_ids, "OSM", sep = "|")
  carriers <- eye_ids[colSums(cand_profile[asvs, osm_p, drop = FALSE]) > 0]
  pers <- data.frame(participant = carriers, group = group_of(carriers, comp))
  pers <- pers[!is.na(pers$group), ]
  pers <- pers[order(pers$group, as.integer(pers$participant)), ]
  pers$x <- seq_len(nrow(pers)) + (as.integer(pers$group) - 1)       # gap between groups
  own_osm <- paste(pers$participant, "OSM", sep = "|")

  # ASVs of the species in the carriers' OSM, most frequent first
  n_osm    <- rowSums(cand_profile[asvs, own_osm, drop = FALSE] > 0)
  asvs_osm <- asvs[n_osm > 0][order(-n_osm[n_osm > 0])]
  if (length(asvs_osm) > length(asv_colours)) stop("More ocular ASVs than colours for ", sp)
  label <- setNames(paste("ASV", asvs_osm), asvs_osm)
  fills <- setNames(asv_colours[seq_along(asvs_osm)], label)

  tiles <- do.call(rbind, lapply(seq_len(nrow(pers)), function(i) {
    in_own_osm <- intersect(asvs_osm, asvs[cand_profile[asvs, own_osm[i]] > 0])
    do.call(rbind, lapply(seq_along(sites), function(j) {
      col <- paste(pers$participant[i], sites[j], sep = "|")
      y <- length(sites) + 1 - j                                       # OSM on top
      base <- data.frame(participant = pers$participant[i], group = pers$group[i], site = sites[j],
                         xmin = pers$x[i] - 0.45, xmax = pers$x[i] + 0.45,
                         ymin = y - 0.35, ymax = y + 0.35)
      if (!col %in% colnames(cand_profile)) return(cbind(base, asv = NA, fill = "no sample"))
      found <- asvs[cand_profile[asvs, col] > 0]
      if (!length(found)) return(cbind(base, asv = NA, fill = "not detected"))
      same <- intersect(in_own_osm, found)
      stripes <- c(same, if (any(!found %in% in_own_osm)) NA)          # NA = pooled other ASVs
      w <- 0.9 / length(stripes)
      base <- base[rep(1, length(stripes)), ]
      base$xmin <- pers$x[i] - 0.45 + (seq_along(stripes) - 1) * w
      base$xmax <- base$xmin + w
      cbind(base, asv = stripes, fill = ifelse(is.na(stripes), other_asvs, label[stripes]))
    }))
  }))
  tiles$xmid <- (tiles$xmin + tiles$xmax) / 2

  # Solid lines: same ASV in own OSM and own face / hand
  st <- tiles[!is.na(tiles$asv), ]
  links <- merge(st[st$site == "OSM", c("participant", "asv", "xmid", "ymin")],
                 st[st$site != "OSM", c("participant", "asv", "site", "xmid", "ymax")],
                 by = c("participant", "asv"), suffixes = c("_osm", "_skin"))

  n_grp <- table(group_of(eye_ids, comp))
  n_pos <- table(pers$group)
  heads <- data.frame(group = unname(v$levels),
                      x = tapply(pers$x, pers$group, mean)[v$levels],
                      label = sprintf("%s (%d of %d)", v$levels, n_pos[v$levels], n_grp[v$levels]))
  list(pers = pers, tiles = tiles, links = links, heads = heads, fills = fills,
       ocular = unname(label))
}

p_fmt <- function(p) if (!length(p) || is.na(p)) "n.a." else if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
style <- list(theme_minimal(base_size = 10),
              theme(plot.title = element_text(size = 10.5, face = "italic"),
                    plot.subtitle = element_text(size = 8.5)))

candidate_row <- function(i) {
  sp <- candidates$species[i]; comp <- candidates$comparison[i]; v <- comparisons[[comp]]
  h <- abundance_data(sp, comp)
  a <- tile_data(sp, comp)
  res <- maaslin[maaslin$species == sp & maaslin$comparison == comp, ]
  n_pos <- tapply(h$rel_pct > 0, h$group, sum); n_gr <- table(h$group)

  # Prevalence: % of participants carrying the species in the OSM, per group
  prev <- data.frame(group = factor(names(n_gr), levels = names(n_gr)),
                     pct = 100 * as.numeric(n_pos[names(n_gr)]) / as.numeric(n_gr),
                     label = sprintf("%d/%d", n_pos[names(n_gr)], n_gr))
  p_prev <- res$p[res$model == "prevalence"]
  top_y <- max(prev$pct) + 12
  left <- ggplot(prev, aes(group, pct, fill = group)) +
    geom_col(width = 0.6, alpha = 0.8) +
    geom_text(aes(label = label), vjust = -0.4, size = 3.2) +
    annotate("segment", x = 1, xend = 2, y = top_y, yend = top_y, linewidth = 0.4) +
    annotate("text", x = 1.5, y = top_y + 2, vjust = 0, size = 3.2,
             label = sprintf("MaAsLin3 prevalence %s", p_fmt(p_prev))) +
    scale_fill_manual(values = v$colours) +
    scale_y_continuous(limits = c(0, top_y + 12), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    labs(title = show_name(sp),
         subtitle = sprintf("%s (n = %d)%s, MaAsLin3 adjusted for log10 read depth:\nprevalence %s, abundance %s",
                            v$title, nrow(h), if (candidates$trend[i]) ", trend" else "",
                            p_fmt(p_prev), p_fmt(res$p[res$model == "abundance"])),
         x = NULL, y = "Participants carrying\nthe species in the OSM (%)") +
    style + theme(legend.position = "none", panel.grid.major.x = element_blank())

  fills <- c(a$fills, setNames(other_colour, other_asvs), "not detected" = "grey85", "no sample" = "white")
  breaks <- c(a$ocular, intersect(c(other_asvs, "not detected"), a$tiles$fill))
  bar <- data.frame(xmin = a$pers$x - 0.5, xmax = a$pers$x + 0.5,
                    ymin = length(sites) + 0.5, ymax = length(sites) + 0.7, group = a$pers$group)
  lk <- a$links
  right <- ggplot() +
    geom_rect(data = bar, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = v$colours[as.character(bar$group)]) +
    geom_rect(data = a$tiles, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
              colour = "white", linewidth = 0.3) +
    geom_segment(data = lk[lk$site == "Face", ],
                 aes(x = xmid_osm, y = ymin, xend = xmid_skin, yend = ymax), linewidth = 0.5) +
    geom_curve(data = lk[lk$site == "Hand", ],
               aes(x = xmid_osm, y = ymin, xend = xmid_skin, yend = ymax),
               curvature = -0.35, linewidth = 0.5) +
    geom_point(data = lk, aes(x = xmid_osm, y = ymin), size = 1.1) +
    geom_point(data = lk, aes(x = xmid_skin, y = ymax), size = 1.1) +
    geom_text(data = a$heads, aes(x = x, y = length(sites) + 1.0, label = label),
              size = 3.2, colour = v$colours[a$heads$group], fontface = "bold") +
    scale_fill_manual(values = fills, breaks = breaks, limits = names(fills), name = NULL) +
    guides(fill = guide_legend(ncol = if (length(breaks) > 9) 2 else 1)) +
    scale_x_continuous(breaks = a$pers$x, labels = a$pers$participant, expand = expansion(add = 1)) +
    scale_y_continuous(breaks = length(sites):1, labels = sites,
                       limits = c(0.55, length(sites) + 1.2), expand = c(0, 0)) +
    labs(title = sprintf("%s ASVs in participants carrying the species in the OSM", show_name(sp)),
         x = "Participant", y = NULL) +
    style +
    theme(panel.grid = element_blank(), axis.text.x = element_text(size = 7.5, angle = 90, vjust = 0.5),
          axis.text.y = element_text(size = 9), legend.key.size = unit(0.45, "cm"))

  list(left = left, right = right, abundance = h,
       tiles = cbind(species = sp, a$tiles[, c("participant", "group", "site", "asv", "fill")]))
}
cand_rows <- lapply(seq_len(nrow(candidates)), candidate_row)

# 4. Ocular ASVs on the skin (pooled L + R) ------------------------------------
pooled <- t(rowsum(t(counts), paste(pid, site, sep = "|")))
present <- pooled > 0
ps <- do.call(rbind, strsplit(colnames(pooled), "|", fixed = TRUE))
participants <- names(which(table(ps[, 1]) == 3))                  # OSM, face and hand
pres <- function(s) { m <- present[, paste(participants, s, sep = "|"), drop = FALSE]; colnames(m) <- participants; m }
P_osm <- pres("OSM"); P_hand <- pres("Hand"); P_face <- pres("Face")

# Species selection: OSM of >= 5 participants and >= 2 ASVs (participant-specific
# variants can only be distinguished within species with more than one ASV)
P_skin <- P_hand | P_face
classified <- !grepl("\\(unclassified\\)$|^Unassigned$", asv_species)
sel_species <- do.call(rbind, lapply(split(names(asv_species)[classified], asv_species[classified]), function(a)
  data.frame(ASVs = length(a), participants_OSM = sum(colSums(P_osm[a, , drop = FALSE]) > 0),
             participants_hand = sum(colSums(P_hand[a, , drop = FALSE]) > 0))))
sel_species$species <- rownames(sel_species)
sel_species <- sel_species[sel_species$participants_OSM >= 5 & sel_species$ASVs >= 2, ]

categories <- c("Own hand and own face", "Own hand only", "Own face only", "Not found on own skin")
species_skin <- function(s) {
  a <- names(asv_species)[asv_species == s]
  carriers <- participants[colSums(P_osm[a, , drop = FALSE]) > 0]
  cls <- unlist(lapply(carriers, function(p) {
    k <- a[P_osm[a, p]]
    ifelse(P_hand[k, p] & P_face[k, p], categories[1], ifelse(P_hand[k, p], categories[2],
           ifelse(P_face[k, p], categories[3], categories[4])))
  }))
  total <- sum(P_osm[a, carriers])
  # hits[p, q]: ocular ASVs of p found on the skin of q (hand or face, hand, face)
  hits_on <- function(P) {
    h <- sapply(participants, function(q) colSums(P_osm[a, carriers, drop = FALSE] & P[a, q]))
    matrix(h, nrow = length(carriers), dimnames = list(carriers, participants))
  }
  hits <- list(skin = hits_on(P_skin), hand = hits_on(P_hand), face = hits_on(P_face))
  own    <- sapply(hits, function(h) sum(h[cbind(carriers, carriers)]) / total)
  chance <- sapply(hits, function(h) sum(sapply(carriers, function(p) mean(h[p, setdiff(participants, p)]))) / total)
  # the same random re-assignment is used for hand or face, hand and face
  null <- replicate(n_perm, {
    z <- setNames(sample(participants), participants)
    sapply(hits, function(h) sum(h[cbind(carriers, z[carriers])]) / total)
  })
  p_perm <- (rowSums(null >= own) + 1) / (n_perm + 1)

  # Every ocular ASV detection: on the own skin, and on how many other participants' skin
  others_with <- function(P, k, p) sum(P[k, setdiff(participants, p)])
  detections <- do.call(rbind, lapply(carriers, function(p) {
    k <- a[P_osm[a, p]]
    data.frame(species = s, participant = p, ASV = k,
               own_hand = P_hand[k, p], own_face = P_face[k, p],
               other_participants = length(participants) - 1,
               other_hands_with_ASV = sapply(k, others_with, P = P_hand, p = p),
               other_faces_with_ASV = sapply(k, others_with, P = P_face, p = p), row.names = NULL)
  }))

  list(classes = data.frame(species = s, class = categories,
                            share = as.numeric(table(factor(cls, levels = categories))) / length(cls)),
       test = data.frame(species = s, n_participants = length(carriers), ocular_detections = total,
                         own_skin = own[["skin"]], random_other_participant = chance[["skin"]],
                         p_permutation = p_perm[["skin"]],
                         own_hand = own[["hand"]], random_other_hand = chance[["hand"]],
                         p_permutation_hand = p_perm[["hand"]],
                         own_face = own[["face"]], random_other_face = chance[["face"]],
                         p_permutation_face = p_perm[["face"]]),
       detections = detections)
}
sk <- lapply(sel_species$species, species_skin)
sk_classes <- do.call(rbind, lapply(sk, `[[`, "classes"))
sk_tests   <- do.call(rbind, lapply(sk, `[[`, "test"))
sk_tests$q_BH <- p.adjust(sk_tests$p_permutation, "BH")
sk_tests$q_BH_hand <- p.adjust(sk_tests$p_permutation_hand, "BH")
sk_tests$q_BH_face <- p.adjust(sk_tests$p_permutation_face, "BH")
sk_detections <- do.call(rbind, lapply(sk, `[[`, "detections"))

# Species level: participants carrying the species in the OSM (both eyes pooled)
# and how many of them also carry it on the own face and own hand
species_sites <- do.call(rbind, lapply(union(candidates$species, sel_species$species), function(s) {
  a <- names(asv_species)[asv_species == s]
  on <- function(P) colSums(P[a, , drop = FALSE]) > 0
  o <- on(P_osm); f <- on(P_face); h <- on(P_hand)
  data.frame(species = s, n_participants = length(participants),
             OSM = sum(o), face = sum(f), hand = sum(h),
             OSM_and_own_face = sum(o & f), OSM_and_own_hand = sum(o & h),
             OSM_and_own_face_and_hand = sum(o & f & h))
}))

# Rare ASVs shared between OSM and own skin vs. random assignment
shared_test <- function(P_skin, skin) {
  prev <- rowMeans(P_skin)                       # fraction of participants carrying the ASV
  n <- length(participants)
  res <- lapply(rarity, function(r) {
    sel <- prev > 0 & prev <= r
    shared <- crossprod(P_osm[sel, , drop = FALSE] * 1, P_skin[sel, , drop = FALSE] * 1)  # OSM i x skin j
    own   <- diag(shared)
    other <- sapply(seq_len(n), function(i) mean(shared[i, -i]))
    null  <- replicate(n_perm, sum(shared[cbind(seq_len(n), sample(n))]))
    list(row = data.frame(skin = skin,
                          rarity = if (r == 1) "All ASVs" else sprintf("<= %g %%", 100 * r),
                          n_participants = n, ASVs_on_skin = sum(sel),
                          ASVs_also_in_OSM = sum(rowSums(P_osm[sel, , drop = FALSE]) > 0),
                          shared_own_skin = sum(own), expected_by_chance = mean(null),
                          enrichment = sum(own) / mean(null),
                          participants_sharing = sum(own > 0),
                          p_permutation = (sum(null >= sum(own)) + 1) / (n_perm + 1),
                          p_wilcoxon_own_vs_other = wilcox.test(own, other, paired = TRUE, exact = FALSE,
                                                                alternative = "greater")$p.value),
         sel = sel, own = own, other = other)
  })
  main <- res[[which(rarity == main_rare)]]
  shared_list <- do.call(rbind, lapply(participants, function(p) {
    a <- rownames(P_osm)[main$sel & P_osm[, p] & P_skin[, p]]
    if (!length(a)) return(NULL)
    data.frame(participant = p, skin = skin, ASV = a, species = unname(asv_species[a]),
               reads_osm = pooled[a, paste(p, "OSM", sep = "|")],
               reads_skin = pooled[a, paste(p, skin, sep = "|")],
               participants_with_ASV_on_skin = rowSums(P_skin[a, , drop = FALSE]))
  }))
  list(tests = do.call(rbind, lapply(res, `[[`, "row")), list = shared_list,
       per_participant = data.frame(participant = participants, skin = skin,
                                    rare_shared_own = main$own, rare_shared_other_mean = main$other))
}
rare_hand <- shared_test(P_hand, "Hand")
rare_face <- shared_test(P_face, "Face")
rare_tests <- rbind(rare_hand$tests, rare_face$tests)

# 5. Figure --------------------------------------------------------------------
cat_colours <- setNames(c("#08519c", "#33a02c", "#ff7f00", "#cfcfcf"), categories)
order_sp <- sk_tests$species[order(sk_tests$own_skin - sk_tests$random_other_participant)]
skc <- sk_classes
skc$species <- factor(show_name(skc$species), levels = show_name(order_sp))
skc$class   <- factor(skc$class, levels = rev(categories))
skt <- sk_tests
skt$species <- factor(show_name(skt$species), levels = show_name(order_sp))
skt$label <- sprintf("n = %d  %s", skt$n_participants,
                     ifelse(skt$q_BH < 0.001, "q < 0.001", sprintf("q = %.3f", skt$q_BH)))
p_where <- ggplot(skc, aes(100 * share, species, fill = class)) +
  geom_col(width = 0.75, colour = "grey60", linewidth = 0.2) +
  geom_point(data = skt, aes(x = 100 * random_other_participant, y = species), inherit.aes = FALSE,
             shape = 23, size = 2.6, fill = "white", colour = "black") +
  geom_text(data = skt, aes(x = 102, y = species, label = label), inherit.aes = FALSE,
            hjust = 0, size = 2.9, colour = "grey25") +
  scale_fill_manual(values = cat_colours, breaks = categories, name = NULL) +
  scale_x_continuous(limits = c(0, 125), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(title = "Where are the ocular ASVs found on the skin?",
       subtitle = paste0("Each ASV of the species detected in a participant's OSM, classified by where it is also found ",
                         "\n(n = participants carrying the species in the OSM). ",
                         "Diamond = share found on the hand or face of a random other participant.\n",
                         "q: own vs. other participants' skin (permutation test, BH). Sorted by excess over chance."),
       x = "Ocular ASV detections (%)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom",
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.subtitle = element_text(size = 8.5)) +
  guides(fill = guide_legend(nrow = 1))

rt <- rare_tests
rt$rarity <- factor(rt$rarity, levels = c(sprintf("<= %g %%", 100 * rarity[rarity < 1]), "All ASVs"))
rt$skin <- factor(rt$skin, levels = c("Hand", "Face"))
p_rare <- ggplot(rt, aes(rarity, enrichment, fill = skin)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 1, linetype = 2) +
  geom_text(aes(label = sprintf("%.1f", enrichment)),
            position = position_dodge(width = 0.8), vjust = -0.4, size = 2.8) +
  scale_fill_manual(values = c(Hand = "#33a02c", Face = "#ff7f00"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "ASVs shared with own skin vs. chance",
       subtitle = sprintf("Rarity = fraction of participants carrying\nthe ASV on that skin site; permutation %s",
                          if (all(rare_tests$p_permutation < 0.001)) "p < 0.001 for all"
                          else sprintf("p = %.3f-%.3f", min(rare_tests$p_permutation), max(rare_tests$p_permutation))),
       x = "ASVs on how many participants' skin", y = "Observed / expected (random skin)") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", plot.subtitle = element_text(size = 8.5),
        axis.text.x = element_text(size = 8))

# One letter per candidate species (left + right panel together), then the two
# panels of section 4 (currently C and D).
# titles = FALSE gives the version for the paper (all text in the legend);
# the species name stays as the only title of each candidate row.
build_figure <- function(titles) {
  strip <- function(p, keep_title = FALSE) {
    if (titles) return(p)
    p + labs(title = if (keep_title) p$labels$title else NULL, subtitle = NULL)
  }
  rows <- lapply(cand_rows, function(z)
    wrap_elements(full = strip(z$left, keep_title = TRUE) + strip(z$right) +
                    plot_layout(widths = c(1, 3))))
  bottom <- strip(p_where) + strip(p_rare) + plot_layout(widths = c(3, 1))
  fig <- wrap_plots(c(rows, list(bottom)), ncol = 1,
                    heights = c(rep(1, length(rows)), 1.9))
  if (!titles) return(fig + plot_annotation(tag_levels = "A"))
  n_c <- length(rows)                                  # panel letters follow the candidates
  span <- function(from, to) if (from == to) LETTERS[from] else paste0(LETTERS[from], "-", LETTERS[to])
  fig + plot_annotation(
    title = "Candidate ocular species (MaAsLin3) and the origin of ocular ASVs on the skin",
    subtitle = paste0(
      span(1, n_c), ": OSM = one eye per participant (higher read depth, as in MaAsLin3); face and hand: left and right pooled. ",
      "\nColoured = ASVs of the own OSM (same colour in all participants); brown = other ASVs of the species, pooled; light grey = species not detected.\n",
      "Lines = same ASV in own OSM and own face (straight) or own hand (curved). ",
      span(n_c + 1, n_c + 2), ": left and right pooled per site."),
    tag_levels = "A")
}
fig_h <- 4 * nrow(candidates) + 7.5
for (titles in c(TRUE, FALSE)) {
  name <- file.path(out_dir, if (titles) "hand_eye_origin" else "Figure_5_hand_eye_origin")
  fig <- build_figure(titles)
  ggsave(paste0(name, ".png"), fig, width = 15, height = fig_h, dpi = 300, bg = "white")
  ggsave(paste0(name, ".tiff"), fig, width = 15, height = fig_h, dpi = 1200, compression = "lzw", bg = "white")
}

# 6. Save tables ---------------------------------------------------------------
round_df <- function(x) { n <- sapply(x, is.numeric); x[n] <- lapply(x[n], signif, 4); x }
write_xlsx(list(maaslin3 = round_df(maaslin),
                candidates = round_df(candidates),
                candidate_abundance = round_df(do.call(rbind, lapply(cand_rows, `[[`, "abundance"))),
                candidate_asv_tiles = do.call(rbind, lapply(cand_rows, `[[`, "tiles")),
                species_sites = species_sites,
                skin_species_selection = sel_species,
                skin_species_classes = round_df(sk_classes),
                skin_species_tests = round_df(sk_tests[order(sk_tests$p_permutation), ]),
                ocular_asv_detections = sk_detections,
                rare_asv_tests = round_df(rare_tests),
                rare_per_participant = round_df(rbind(rare_hand$per_participant, rare_face$per_participant)),
                rare_shared_hand = rare_hand$list, rare_shared_face = rare_face$list),
           file.path(out_dir, "hand_eye_origin.xlsx"))

# 7. Values reported in the text -----------------------------------------------
cat("MaAsLin3, OSM (one eye per participant), species with p < 0.05:\n")
sig <- maaslin[!is.na(maaslin$p) & maaslin$p < p_cand, ]
for (i in seq_len(nrow(sig)))
  cat(sprintf("  %-18s %-10s %-45s %s vs. %s present; coef %.2f; p = %.3f; q = %.2f\n",
              sig$comparison_title[i], sig$model[i], sig$species[i], sig$present_reference[i],
              sig$present_other[i], sig$coef[i], sig$p[i], sig$q[i]))
cat(sprintf("  lowest q: %.2f (q < 0.25: %d)\n", min(maaslin$q, na.rm = TRUE), sum(maaslin$q < 0.25, na.rm = TRUE)))
cat("Per model: species tested, p < 0.05, lowest p (species):\n")
for (comp in names(comparisons)) for (mod in c("abundance", "prevalence")) {
  r <- maaslin[maaslin$comparison == comp & maaslin$model == mod & !is.na(maaslin$p), ]
  cat(sprintf("  %-30s %-10s %2d tested, %d with p < 0.05, lowest p = %.3f (%s)\n", comparisons[[comp]]$title,
              mod, nrow(r), sum(r$p < p_cand), min(r$p), r$species[which.min(r$p)]))
}
cat("Candidates shown:", paste(candidates$species, collapse = ", "), "\n")
cat(sprintf("\nOcular ASVs of OSM species found on the own skin (%d species; n = %d participants):\n",
            nrow(sk_tests), length(participants)))
skp <- sk_tests[order(-(sk_tests$own_skin - sk_tests$random_other_participant)), ]
for (i in seq_len(nrow(skp)))
  cat(sprintf("  %-36s n = %2d  own skin %3.0f %% vs. random other %3.0f %%, q = %.3g\n", skp$species[i],
              skp$n_participants[i], 100 * skp$own_skin[i], 100 * skp$random_other_participant[i], skp$q_BH[i]))
cat(sprintf("  q < 0.05 in %d of %d species\n", sum(sk_tests$q_BH < 0.05), nrow(sk_tests)))
cat("\nCandidate species: participants carrying the species (OSM both eyes pooled):\n")
for (s in candidates$species) {
  x <- species_sites[species_sites$species == s, ]
  t <- sk_tests[sk_tests$species == s, ]
  cat(sprintf("  %s: OSM %d, face %d, hand %d of %d participants; of the %d OSM carriers %d on own face, %d on own hand, %d on both\n",
              s, x$OSM, x$face, x$hand, x$n_participants, x$OSM, x$OSM_and_own_face, x$OSM_and_own_hand,
              x$OSM_and_own_face_and_hand))
  if (nrow(t))
    cat(sprintf("    ocular ASVs (%d detections) on own hand %.0f %% vs. random other hand %.0f %% (p = %.4f); own face %.0f %% vs. random other face %.0f %% (p = %.4f)\n",
                t$ocular_detections, 100 * t$own_hand, 100 * t$random_other_hand, t$p_permutation_hand,
                100 * t$own_face, 100 * t$random_other_face, t$p_permutation_face))
  dd <- sk_detections[sk_detections$species == s & sk_detections$own_hand & sk_detections$own_face, ]
  for (i in seq_len(nrow(dd)))
    cat(sprintf("    participant %s, ASV %s: on own hand and face; on the hands of %d and faces of %d of %d other participants\n",
                dd$participant[i], dd$ASV[i], dd$other_hands_with_ASV[i], dd$other_faces_with_ASV[i],
                dd$other_participants[i]))
}
cat("\nASVs shared between OSM and own skin vs. random assignment:\n")
for (i in seq_len(nrow(rare_tests))) {
  t <- rare_tests[i, ]
  cat(sprintf("  %-4s %-9s observed %d vs. expected %.1f (%.1f-fold), %d of %d participants, permutation p = %.4f, Wilcoxon own vs. other p = %.2g\n",
              t$skin, t$rarity, t$shared_own_skin, t$expected_by_chance, t$enrichment,
              t$participants_sharing, t$n_participants, t$p_permutation, t$p_wilcoxon_own_vs_other))
}
message("Done. Results saved to ", out_dir)
