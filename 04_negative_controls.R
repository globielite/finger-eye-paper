# 04 – Negative controls: read counts, oxybuprocaine vs. water, species composition
#
# Two types of negative controls were processed alongside the samples:
#   Oxybuprocaine  sterile swab moistened with the topical anaesthetic used
#                  before ocular sampling (Control_Oxy_*, CO_*)
#   Water          sterile swab moistened with water (Control_Water_*, CW_*)
# Questions:
#   1. How many reads do the controls yield compared with the ocular surface
#      (OSM), face and hand samples?
#   2. Do oxybuprocaine and water controls differ in composition (PERMANOVA)?
#   3. Which species make up the controls (stacked bar plot)?
# Run from the folder that contains the scripts.
#
# Input:   data/best_nb_tax_merged_freq_tax.tsv
#          (one row per ASV: id, Sequence, Taxon, Confidence, then one read
#          count column per sample)
#
# Filtering:
#   ASVs assigned to chloroplasts or mitochondria are removed (as in all
#   analyses). OSM, face and hand samples with < 100 reads are excluded (as in
#   the other analyses). Controls are not filtered: they are expected to have
#   few reads.
#
# Statistics:
#   Read counts   mean (SD), median [IQR] and range per group (descriptive,
#                 no test).
#   PERMANOVA     adonis2 (vegan) on Bray-Curtis dissimilarities of relative
#                 abundances, oxybuprocaine vs. water, 9,999 permutations, at
#                 species and ASV level. PERMANOVA assumes similar dispersion
#                 in both groups, so homogeneity of dispersion is tested with
#                 betadisper (permutation test). A significant betadisper
#                 result would mean that a PERMANOVA difference may reflect
#                 different spread rather than different composition.
#   Species       ASV read counts summed per species name (taxonomy level
#                 "s__"); ASVs without species assignment are grouped as
#                 "<deepest rank> (unclassified)".
#
# Output:  output/04_negative_controls/
#   negative_controls.xlsx          sheet "read_counts": reads per group
#                                   sheet "permanova": PERMANOVA and betadisper
#                                   sheet "C_acnes": prevalence (controls with
#                                   >= 1 read) and relative abundance of
#                                   Cutibacterium acnes per control type
#                                   sheet "species": relative abundance (%) of
#                                   each species in each control
#   permanova_details.txt           full test output
#   Figure_3_controls_species.png/.tiff  (Figure 3) stacked bar plot of the 20 most abundant
#                                   species: A each control, B mean per group
#   console: values reported in the text

library(ggplot2)
library(patchwork)
library(vegan)
library(writexl)

min_reads <- 100   # minimum reads per OSM, face and hand sample (not controls)
n_top   <- 20      # species shown with their own colour, rest = "Other"
n_perm  <- 9999    # permutations for PERMANOVA and betadisper
out_dir <- "output/04_negative_controls"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(42)       # reproducible permutation p-values

# 1. Load data -----------------------------------------------------------------
tab <- read.delim("data/best_nb_tax_merged_freq_tax.tsv", check.names = FALSE,
                  stringsAsFactors = FALSE)
tab <- tab[!grepl("Chloroplast|Mitochondria", tab$Taxon), ]
rownames(tab) <- tab$id

controls <- grep("^(Control_Oxy_|CO_|Control_Water_|CW_)", names(tab), value = TRUE)
samples  <- grep("^[0-9]+_[OFH][LR]$", names(tab), value = TRUE)
samples  <- samples[colSums(as.matrix(tab[, samples])) >= min_reads]   # controls unfiltered

# Group of every sample: control type or niche
group_of <- function(s) {
  ifelse(grepl("^(Control_Oxy_|CO_)", s), "Oxybuprocaine",
  ifelse(grepl("^(Control_Water_|CW_)", s), "Water",
         c(O = "OSM", F = "Face", H = "Hand")[substr(sub("^[0-9]+_", "", s), 1, 1)]))
}
groups <- c("Oxybuprocaine", "Water", "OSM", "Face", "Hand")

# 2. Read counts: controls vs. samples -----------------------------------------
reads <- colSums(as.matrix(tab[, c(controls, samples)]))
reads_tab <- do.call(rbind, lapply(groups, function(g) {
  r <- reads[group_of(names(reads)) == g]
  data.frame(group = g, n = length(r), mean = mean(r), sd = sd(r), median = median(r),
             IQR_low = unname(quantile(r, 0.25)), IQR_high = unname(quantile(r, 0.75)),
             min = min(r), max = max(r))
}))

ctrl_group <- factor(group_of(controls), levels = c("Oxybuprocaine", "Water"))

# 3. Species and ASV tables of the controls ------------------------------------
counts <- as.matrix(tab[, controls])
counts <- counts[rowSums(counts) > 0, , drop = FALSE]     # ASVs found in controls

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
species <- rowsum(counts, group = species_name(tab[rownames(counts), "Taxon"]))
rel_species <- sweep(species, 2, colSums(species), "/") * 100

# Cutibacterium acnes in the controls: prevalence (controls with >= 1 read)
# and relative abundance, per group and for all controls
cacnes <- "Cutibacterium acnes"
cacnes_tab <- do.call(rbind, lapply(list(Oxybuprocaine = "Oxybuprocaine", Water = "Water",
                                         All = c("Oxybuprocaine", "Water")), function(g) {
  cols <- controls[ctrl_group %in% g]
  data.frame(group = paste(g, collapse = " + "), n = length(cols),
             n_with_C_acnes = sum(species[cacnes, cols] > 0),
             prevalence_pct = 100 * mean(species[cacnes, cols] > 0),
             mean_rel_abundance_pct = mean(rel_species[cacnes, cols]),
             median_rel_abundance_pct = median(rel_species[cacnes, cols]),
             min_pct = min(rel_species[cacnes, cols]), max_pct = max(rel_species[cacnes, cols]))
}))
cacnes_tab$group[3] <- "All controls"

# 4. PERMANOVA: oxybuprocaine vs. water ----------------------------------------
run_permanova <- function(mat, level) {
  rel_mat <- t(sweep(mat, 2, colSums(mat), "/"))         # samples as rows
  bc  <- vegdist(rel_mat, method = "bray")
  grp <- factor(group_of(rownames(rel_mat)), levels = c("Oxybuprocaine", "Water"))
  pm  <- adonis2(bc ~ grp, permutations = n_perm)
  bd  <- permutest(betadisper(bc, grp), permutations = n_perm)
  list(table = data.frame(
         level = level,
         test  = c("PERMANOVA (adonis2, Bray-Curtis)", "Dispersion (betadisper)"),
         df    = c(pm$Df[1], bd$tab$Df[1]),
         F     = c(pm$F[1], bd$tab$F[1]),
         R2    = c(pm$R2[1], NA),
         p     = c(pm$`Pr(>F)`[1], bd$tab$`Pr(>F)`[1])),
       pm = pm, bd = bd)
}
perm_species <- run_permanova(species, "Species")
perm_asv     <- run_permanova(counts,  "ASV")

perm_tab <- rbind(perm_species$table, perm_asv$table)

sink(file.path(out_dir, "permanova_details.txt"))
cat("Negative controls: oxybuprocaine vs. water\n")
print(table(ctrl_group))
cat("\n=== Species level: PERMANOVA ===\n"); print(perm_species$pm)
cat("\n=== Species level: betadisper ===\n"); print(perm_species$bd)
cat("\n=== ASV level: PERMANOVA ===\n");     print(perm_asv$pm)
cat("\n=== ASV level: betadisper ===\n");     print(perm_asv$bd)
sink()

# 5. Figure: stacked bar plot at species level ---------------------------------
top <- setdiff(names(sort(rowMeans(rel_species), decreasing = TRUE)), "Unassigned")
top <- top[seq_len(min(n_top, length(top)))]
rel_top <- rowsum(rel_species, ifelse(rownames(rel_species) %in% top, rownames(rel_species), "Other"))
long <- data.frame(sample    = rep(colnames(rel_top), each = nrow(rel_top)),
                   species   = factor(rep(rownames(rel_top), ncol(rel_top)), levels = c(top, "Other")),
                   abundance = as.vector(rel_top))
long$group <- factor(group_of(long$sample), levels = c("Oxybuprocaine", "Water"))

# Controls ordered by group and number
sample_order <- controls[order(ctrl_group, as.integer(sub(".*_", "", controls)))]
long$sample  <- factor(long$sample, levels = sample_order)

palette <- c(RColorBrewer::brewer.pal(12, "Paired"), RColorBrewer::brewer.pal(8, "Dark2"),
             RColorBrewer::brewer.pal(8, "Set2"))
palette <- setdiff(palette, c("#666666", "#B3B3B3"))   # greys are reserved for "Other"
colours <- c(setNames(palette[seq_along(top)], top), Other = "grey75")
style <- list(scale_fill_manual(values = colours, name = "Species",
                                guide = guide_legend(ncol = 1)),   # one column
              scale_y_continuous(expand = c(0, 0)),
              theme_minimal(base_size = 11),
              theme(panel.grid = element_blank(), legend.key.size = unit(0.5, "cm"),
                    legend.text = element_text(size = 11, face = "italic"),
                    legend.title = element_text(size = 12)))

p_each <- ggplot(long, aes(sample, abundance, fill = species)) +
  geom_col(width = 0.9) +
  facet_grid(~ group, scales = "free_x", space = "free_x") +
  labs(title = "Negative controls", x = NULL, y = "Relative abundance (%)") +
  style +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        strip.text = element_text(face = "bold", size = 11))

mean_long <- aggregate(abundance ~ group + species, data = long, FUN = mean)
n_ctrl <- table(ctrl_group)
mean_long$group <- factor(mean_long$group, levels = names(n_ctrl),
                          labels = sprintf("%s\n(n = %d)", sub("Oxybuprocaine", "Oxy", names(n_ctrl)), n_ctrl))   # short label in panel B
p_mean <- ggplot(mean_long, aes(group, abundance, fill = species)) +
  geom_col(width = 0.7) +
  labs(title = "Mean per group", x = NULL, y = "Mean relative abundance (%)") +
  style +
  theme(axis.text.x = element_text(size = 12, colour = "black"))   # group names larger

fig <- p_each + p_mean + plot_layout(widths = c(4, 1), guides = "collect") +
  plot_annotation(tag_levels = "A")
ggsave(file.path(out_dir, "Figure_3_controls_species.png"), fig, width = 17, height = 9, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Figure_3_controls_species.tiff"), fig, width = 17, height = 9, dpi = 1200, compression = "lzw", bg = "white")

# 6. Save tables ---------------------------------------------------------------
species_sheet <- data.frame(species = rownames(rel_species),
                            mean_all_controls = rowMeans(rel_species),
                            rel_species[, sample_order], check.names = FALSE, row.names = NULL)
species_sheet <- species_sheet[order(-species_sheet$mean_all_controls), ]
round_df <- function(x, d = 2) { n <- sapply(x, is.numeric); x[n] <- lapply(x[n], round, d); x }
write_xlsx(list(read_counts = round_df(reads_tab, 1),
                permanova   = round_df(perm_tab, 4),
                C_acnes     = round_df(cacnes_tab, 1),
                species     = round_df(species_sheet)),
           file.path(out_dir, "negative_controls.xlsx"))

# 7. Values reported in the text -----------------------------------------------
num <- function(x) format(round(x), big.mark = ",", trim = TRUE)
cat("Reads per sample, mean (SD); median [IQR]; range:\n")
for (i in seq_len(nrow(reads_tab))) {
  r <- reads_tab[i, ]
  cat(sprintf("  %-13s n = %2d  %s (%s); %s [%s-%s]; %s-%s\n", r$group, r$n,
              num(r$mean), num(r$sd), num(r$median), num(r$IQR_low), num(r$IQR_high),
              num(r$min), num(r$max)))
}
for (x in list(perm_species, perm_asv)) {
  t <- x$table
  cat(sprintf("%s level: PERMANOVA R2 = %.3f, F = %.2f, p = %.4f; betadisper F = %.2f, p = %.4f\n",
              t$level[1], t$R2[1], t$F[1], t$p[1], t$F[2], t$p[2]))
}
cat("\nCutibacterium acnes in the controls:\n")
for (i in seq_len(nrow(cacnes_tab))) {
  r <- cacnes_tab[i, ]
  cat(sprintf("  %-13s present in %d of %d (%.0f %%); relative abundance mean %.1f %%, median %.1f %% (%.1f-%.1f %%)\n",
              r$group, r$n_with_C_acnes, r$n, r$prevalence_pct, r$mean_rel_abundance_pct,
              r$median_rel_abundance_pct, r$min_pct, r$max_pct))
}
cat("\nMost abundant species in the controls (mean relative abundance, %):\n")
mean_by_group <- sapply(levels(ctrl_group), function(g) rowMeans(rel_species[, ctrl_group == g, drop = FALSE]))
print(round(mean_by_group[top[1:10], ], 1))
message("Done. Results saved to ", out_dir)
