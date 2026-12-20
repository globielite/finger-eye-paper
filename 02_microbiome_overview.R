# 02 – Microbiome overview: samples, read depth, species and phyla per niche
#
# Describes the 16S rRNA amplicon data of the three sampled niches:
#   OSM    ocular surface (left and right eye: OL, OR)
#   Face   periocular skin (FL, FR)
#   Hand   fingertips (HL, HR)
# Negative controls are not part of this overview.
# Run from the folder that contains the scripts.
#
# Input:   data/best_nb_tax_merged_freq_tax.tsv
#          (one row per ASV: id, Sequence, Taxon, Confidence, then one read
#          count column per sample)
#
# Filtering (same in all analyses):
#   1. ASVs assigned to chloroplasts or mitochondria are removed.
#   2. Samples with < 100 reads (after step 1) are excluded.
#
# Output:  output/02_microbiome_overview/
#   microbiome_overview.xlsx   sheet "samples_species": samples analysed,
#                              read depth (mean, SD, range), number of species per niche
#                              sheet "phyla": mean relative abundance of
#                              each phylum per niche
#                              sheet "phyla_tests": main phyla (Actinomycetota,
#                              Bacillota, Pseudomonadota) between niches:
#                              L/R averaged per participant, participants with
#                              all three niches; Friedman test, then paired
#                              Wilcoxon signed-rank tests (BH within phylum)
#   Figure_1_phylum_combined.png/.tiff  (Figure 1) stacked bar plots of the 10 most abundant phyla
#                              (all other phyla and reads without a phylum = "Other"):
#                              A OSM, B face, C hand (each participant, left
#                              and right side next to each other), D mean per niche
#   console: values reported in the text
#
# Definitions:
#   Species    ASVs are summed per species name (SILVA/GTDB taxonomy string,
#              level "s__"). Only ASVs classified to species level are counted;
#              ASVs without a species assignment are left out of the species
#              counts (they still count towards read depth).
#   Present    a species is present in a sample if it has at least 1 read.
#   Phyla      relative abundance (%) of each phylum per sample, then the mean
#              (and SD) over all samples of a niche. GTDB splits the former
#              phylum Firmicutes into several phyla with letter suffixes
#              (Bacillota, Bacillota_A, Bacillota_C, Bacillota_I, ...). In these
#              data the same genera (e.g. Staphylococcus, Streptococcus, Gemella)
#              occur under both Bacillota and Bacillota_I, so all of them are
#              merged into one phylum "Bacillota" (stated in the figure legend).
#              The same is done for every other phylum with a GTDB letter
#              suffix (e.g. Campylobacterota_A -> Campylobacterota).
#              Reads without a phylum ("Bacteria (unclassified)") are kept in
#              the denominator and shown as part of "Other" in the figure.

library(ggplot2)
library(patchwork)
library(writexl)

min_reads <- 100
out_dir   <- "output/02_microbiome_overview"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
niches <- c(OSM = "O", Face = "F", Hand = "H")

# 1. Load data and apply filters -----------------------------------------------
tab <- read.delim("data/best_nb_tax_merged_freq_tax.tsv", check.names = FALSE,
                  stringsAsFactors = FALSE)
tab <- tab[!grepl("Chloroplast|Mitochondria", tab$Taxon), ]

all_samples <- grep("^[0-9]+_[OFH][LR]$", names(tab), value = TRUE)   # participants only
depth_all   <- colSums(as.matrix(tab[, all_samples]))
samples     <- all_samples[depth_all >= min_reads]
counts      <- as.matrix(tab[, samples])
niche_of    <- function(s) names(niches)[match(substr(sub("^[0-9]+_", "", s), 1, 1), niches)]

# Taxon name at one rank ("p" = phylum, "s" = species). If the rank is missing,
# the deepest available rank + "(unclassified)" is used, e.g.
# "Streptococcus (unclassified)".
taxon_name <- function(taxon, rank) {
  sapply(strsplit(taxon, ";"), function(parts) {
    values <- sub("^.*__", "", parts)
    prefix <- sub("^.:(.)__.*$", "\\1", parts)
    hit <- values[prefix == rank & values != ""]
    if (length(hit)) return(gsub("_", " ", hit[1]))
    present <- values[values != ""]
    if (!length(present)) return("Unassigned")
    paste0(gsub("_", " ", present[length(present)]), " (unclassified)")
  })
}

# 2. Samples, read depth and species per niche ---------------------------------
species <- rowsum(counts, group = taxon_name(tab$Taxon, "s"))
species <- species[!grepl("\\(unclassified\\)$|^Unassigned$", rownames(species)), ]

summarise_niche <- function(cols, label) {
  sp    <- species[, cols, drop = FALSE]
  rich  <- colSums(sp > 0)                 # species per sample
  reads <- colSums(counts[, cols, drop = FALSE])
  data.frame(
    niche                 = label,
    samples_collected     = if (label == "Total") length(all_samples) else sum(niche_of(all_samples) == label),
    samples_analysed      = length(cols),
    species_total         = sum(rowSums(sp) > 0),
    species_per_sample_mean = mean(rich),
    species_per_sample_sd = sd(rich),
    species_per_sample_min = min(rich),
    species_per_sample_max = max(rich),
    reads_mean            = mean(reads),
    reads_sd              = sd(reads),
    reads_min             = min(reads),
    reads_max             = max(reads)
  )
}
overview <- rbind(
  summarise_niche(samples, "Total"),
  do.call(rbind, lapply(names(niches), function(n)
    summarise_niche(samples[niche_of(samples) == n], n)))
)

# 3. Phyla: mean relative abundance per niche ----------------------------------
phylum <- taxon_name(tab$Taxon, "p")
suffixed <- sort(unique(grep(" [A-Z]+( [0-9]+)?$", phylum, value = TRUE)))
phylum   <- sub(" [A-Z]+( [0-9]+)?$", "", phylum)   # merge GTDB subdivisions (Bacillota A -> Bacillota)
phyla <- rowsum(counts, group = phylum)
rel    <- sweep(phyla, 2, colSums(phyla), "/") * 100      # % per sample

phyla_tab <- data.frame(phylum = rownames(rel))
for (n in names(niches)) {
  r <- rel[, niche_of(colnames(rel)) == n, drop = FALSE]
  phyla_tab[[paste0(n, "_mean")]] <- rowMeans(r)
  phyla_tab[[paste0(n, "_sd")]]   <- apply(r, 1, sd)
}
phyla_tab <- phyla_tab[order(-rowMeans(phyla_tab[, paste0(names(niches), "_mean")])), ]

# Test: does the share of the main phyla differ between the niches?
# Left and right samples of a niche are averaged per participant (one value per
# participant and niche); participants with all three niches are included.
# Friedman test per phylum, then paired Wilcoxon signed-rank tests between the
# niches (BH-corrected within each phylum).
main_phyla <- c("Actinomycetota", "Bacillota", "Pseudomonadota")
pid <- sub("_.*", "", colnames(rel))
per_participant <- function(p, n) {
  cols <- niche_of(colnames(rel)) == n
  tapply(rel[p, cols], pid[cols], mean)
}
test_ids <- Reduce(intersect, lapply(names(niches), function(n) unique(pid[niche_of(colnames(rel)) == n])))
pairs <- list(c("OSM", "Face"), c("OSM", "Hand"), c("Face", "Hand"))
phyla_tests <- do.call(rbind, lapply(main_phyla, function(p) {
  m <- sapply(names(niches), function(n) per_participant(p, n)[test_ids])
  fr <- friedman.test(m)$p.value
  pw <- sapply(pairs, function(x) wilcox.test(m[, x[1]], m[, x[2]], paired = TRUE, exact = FALSE)$p.value)
  data.frame(phylum = p, n_participants = nrow(m),
             comparison = sapply(pairs, paste, collapse = " vs. "),
             median_1 = sapply(pairs, function(x) median(m[, x[1]])),
             median_2 = sapply(pairs, function(x) median(m[, x[2]])),
             p_friedman = fr, p_wilcoxon = pw, p_BH = p.adjust(pw, "BH"))
}))

# 4. Figure: stacked bar plots of the 10 most abundant phyla -------------------
n_top <- 10
# Reads without a phylum ("Unassigned", "Bacteria (unclassified)") are not a
# phylum; they stay in the denominator but are shown as part of "Other".
top   <- grep("\\(unclassified\\)$|^Unassigned$", names(sort(rowMeans(rel), decreasing = TRUE)),
              value = TRUE, invert = TRUE)[seq_len(n_top)]
rel_top <- rowsum(rel, group = ifelse(rownames(rel) %in% top, rownames(rel), "Other"))
long <- data.frame(sample    = rep(colnames(rel_top), each = nrow(rel_top)),
                   phylum    = factor(rep(rownames(rel_top), ncol(rel_top)), levels = c(top, "Other")),
                   abundance = as.vector(rel_top))
colours <- c(setNames(RColorBrewer::brewer.pal(12, "Paired")[seq_len(n_top)], top), Other = "grey75")
style <- list(scale_fill_manual(values = colours, drop = FALSE, name = "Phylum"),
              scale_y_continuous(expand = c(0, 0)),
              theme_minimal(base_size = 11),
              theme(panel.grid = element_blank(), legend.key.size = unit(0.7, "cm"),
                    legend.text = element_text(size = 14), legend.title = element_text(size = 15)))

# One panel per participant with left and right side next to each other.
# All participants are shown in every row so that the panels line up;
# an excluded sample (< 100 reads) leaves an empty bar.
participants <- sort(unique(as.integer(sub("_.*", "", all_samples))))
plot_niche <- function(n, title) {
  d <- long[niche_of(long$sample) == n, ]
  d$participant <- factor(as.integer(sub("_.*", "", d$sample)), levels = participants)
  d$side <- factor(substring(d$sample, nchar(d$sample)), levels = c("L", "R"))
  ggplot(d, aes(side, abundance, fill = phylum)) +
    geom_col(width = 0.9) +
    facet_grid(~ participant, switch = "x", drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    labs(title = title, x = "Participant (left / right)", y = "Relative abundance (%)") +
    style +
    theme(panel.spacing.x = unit(0.15, "lines"), strip.placement = "outside",
          strip.text = element_text(size = 7, angle = 90), axis.text.x = element_text(size = 6))
}

mean_long <- aggregate(abundance ~ niche + phylum,
                       data = transform(long, niche = niche_of(sample)), FUN = mean)
n_per_niche <- table(niche_of(samples))
mean_long$niche <- factor(mean_long$niche, levels = names(niches),
                          labels = sprintf("%s\n(n = %d)", names(niches), n_per_niche[names(niches)]))
plot_mean <- ggplot(mean_long, aes(niche, abundance, fill = phylum)) +
  geom_col(width = 0.8) +
  labs(title = "Mean per niche", x = NULL, y = "Mean relative abundance (%)") +
  style +
  theme(axis.text.x = element_text(size = 12))

fig <- plot_niche("OSM", "Ocular surface (OSM)") + plot_niche("Face", "Periocular skin (face)") +
  plot_niche("Hand", "Fingertips (hand)") + plot_mean +
  plot_layout(design = "AD\nBD\nCD", widths = c(6, 1), guides = "collect") +
  plot_annotation(tag_levels = "A")
ggsave(file.path(out_dir, "Figure_1_phylum_combined.png"), fig, width = 19, height = 14, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Figure_1_phylum_combined.tiff"), fig, width = 19, height = 14, dpi = 1200, compression = "lzw", bg = "white")

# 5. Values reported in the text -----------------------------------------------
num <- function(x) format(round(x), big.mark = ",", trim = TRUE)
cat(sprintf("Samples analysed: %d of %d (excluded with < %d reads: %s)\n",
            length(samples), length(all_samples), min_reads,
            paste(sprintf("%s %d", names(niches),
                          table(factor(niche_of(setdiff(all_samples, samples)), levels = names(niches)))),
                  collapse = ", ")))
for (i in seq_len(nrow(overview))) {
  o <- overview[i, ]
  cat(sprintf("%-5s n = %d samples; %d species in total; %.1f (SD %.1f) species per sample (range %d–%d); mean read depth %s (SD %s, range %s–%s)\n",
              o$niche, o$samples_analysed, o$species_total, o$species_per_sample_mean,
              o$species_per_sample_sd, o$species_per_sample_min, o$species_per_sample_max,
              num(o$reads_mean), num(o$reads_sd), num(o$reads_min), num(o$reads_max)))
}
cat("\nMean relative abundance (%) of the main phyla, mean (SD):\n")
for (p in main_phyla) {
  r <- phyla_tab[phyla_tab$phylum == p, ]
  cat(sprintf("%-15s %s\n", p, paste(sprintf("%s %.1f (%.1f)", names(niches),
      unlist(r[paste0(names(niches), "_mean")]), unlist(r[paste0(names(niches), "_sd")])), collapse = "; ")))
}
cat(sprintf("(GTDB phyla merged into their parent phylum: %s)\n", paste(suffixed, collapse = ", ")))
cat(sprintf("\nMain phyla between niches (n = %d participants, L/R averaged), median %%:\n", length(test_ids)))
for (i in seq_len(nrow(phyla_tests))) {
  t <- phyla_tests[i, ]
  cat(sprintf("  %-15s Friedman p = %.2g; %-13s %.1f vs. %.1f, Wilcoxon p(BH) = %.2g\n",
              t$phylum, t$p_friedman, t$comparison, t$median_1, t$median_2, t$p_BH))
}

# 6. Save tables ---------------------------------------------------------------
round_df <- function(x) { n <- sapply(x, is.numeric); x[n] <- lapply(x[n], round, 2); x }
write_xlsx(list(samples_species = round_df(overview), phyla = round_df(phyla_tab),
                phyla_tests = cbind(round_df(phyla_tests[, 1:5]), signif(phyla_tests[, 6:8], 3))),
           file.path(out_dir, "microbiome_overview.xlsx"))
message("Done. Results saved to ", out_dir)
