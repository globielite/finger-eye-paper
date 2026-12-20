# 03 – Species overview: overlap of species between ocular surface, face and hand
#
# Which bacterial species are found at the ocular surface (OSM), the periocular
# skin (face) and the fingertips (hand), and which of them are shared between
# these sites, and how much of each site's reads do the shared species account
# for? Venn diagram, share of reads per species group and the shared species.
# Run from the folder that contains the scripts.
#
# Input:   data/best_nb_tax_merged_freq_tax.tsv
#          (one row per ASV: id, Sequence, Taxon, Confidence, then one read
#          count column per sample; sample names "<participant>_<site><side>",
#          site O = OSM, F = face, H = hand, side L/R)
#
# Filtering (same as in 02_microbiome_overview.R):
#   1. ASVs assigned to chloroplasts or mitochondria are removed.
#   2. Samples with < 100 reads (after step 1) are excluded.
#   Negative controls are not used.
#
# Definitions:
#   Species    ASV read counts are summed per species name (taxonomy level
#              "s__"). ASVs without a species assignment ("<genus>
#              (unclassified)", "Unassigned") are not shown in the Venn diagram.
#   Relative   read count of a species / all reads of the sample x 100.
#   abundance  The denominator includes the reads not classified to species
#              level, so that 0.1 % always means 0.1 % of the sample's reads.
#   Present    a species is considered present at a site if it reaches a
#   at a site  relative abundance of >= 0.1 % in >= 10 % of that site's
#              samples. Left and right samples of a site are analysed together,
#              each sample counted separately (reads are not summed).
#
# Output:  output/03_species_overview/
#   Figure_2_species_overview.png/.tiff  main figure (Figure 2):
#                           A Venn diagram (number of species per region)
#                           B share of each site's reads (mean % over the
#                             site's samples) from species shared by all three
#                             sites, shared with one other site, only at this
#                             site, other species (below the presence
#                             threshold at this site) and reads not classified
#                             to species level
#                           C species shared by all three sites: dot size =
#                             prevalence (% of samples with >= 0.1 %), colour =
#                             mean relative abundance per site
#   Figure_S2_rank_abundance.png/.tiff  supplement (Figure S2): rank abundance plot per site
#                           (OSM, face, hand): all species with >= 1 read,
#                           ranked by mean relative abundance, coloured by
#                           their group in B, top 10 labelled; dashed line =
#                           number of species making up 95 % of the reads
#   species_venn_lists.png/.tiff  supplement: Venn diagram with the species
#                           names of each region
#   species_venn.xlsx       sheet "regions": number of species per Venn region
#                           and the mean relative abundance (%) these species
#                           account for in each site
#                           sheet "species": every species present at >= 1
#                           site, its Venn region, prevalence (% of samples
#                           with >= 0.1 %) and mean relative abundance per site
#   supplementary_table_venn_species.xlsx  supplement: the species of every
#                           Venn region (shared species first) with prevalence
#                           and mean relative abundance per site
#   console: values reported in the text

library(ggplot2)
library(writexl)

min_reads      <- 100    # samples with fewer reads are excluded
min_rel_abund  <- 0.1    # minimum relative abundance in a sample (%)
min_prevalence <- 0.10   # minimum fraction of a site's samples
out_dir        <- "output/03_species_overview"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
sites <- c(OSM = "O", Face = "F", Hand = "H")

# 1. Load data and apply filters -----------------------------------------------
tab <- read.delim("data/best_nb_tax_merged_freq_tax.tsv", check.names = FALSE,
                  stringsAsFactors = FALSE)
tab <- tab[!grepl("Chloroplast|Mitochondria", tab$Taxon), ]

all_samples <- grep("^[0-9]+_[OFH][LR]$", names(tab), value = TRUE)   # participants only
depth_all   <- colSums(as.matrix(tab[, all_samples]))
samples     <- all_samples[depth_all >= min_reads]
counts      <- as.matrix(tab[, samples])
site_of     <- function(s) names(sites)[match(substr(sub("^[0-9]+_", "", s), 1, 1), sites)]

# Species name. If the species rank is missing, the deepest available rank +
# "(unclassified)" is returned (e.g. "Streptococcus (unclassified)").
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

# 2. Relative abundance per species --------------------------------------------
species <- rowsum(counts, group = species_name(tab$Taxon))
rel     <- sweep(species, 2, colSums(species), "/") * 100   # % of all reads

# Remove taxa not classified to species level (after computing % above)
unclassified  <- grepl("\\(unclassified\\)$|^Unassigned$", rownames(rel))
pct_unclass   <- colSums(rel[unclassified, , drop = FALSE])   # per sample
rel           <- rel[!unclassified, , drop = FALSE]

# 3. Species present per site --------------------------------------------------
cols_of <- lapply(names(sites), function(s) which(site_of(colnames(rel)) == s))
names(cols_of) <- names(sites)

prevalence <- sapply(cols_of, function(cols) rowMeans(rel[, cols] >= min_rel_abund))
mean_rel   <- sapply(cols_of, function(cols) rowMeans(rel[, cols]))
present    <- prevalence >= min_prevalence           # species x site, TRUE/FALSE
sets       <- lapply(names(sites), function(s) sort(rownames(rel)[present[, s]]))
names(sets) <- names(sites)
n_samples  <- lengths(cols_of)

# Venn region of each species, e.g. "OSM+Hand"
in_any  <- rownames(present)[rowSums(present) > 0]
region  <- apply(present[in_any, , drop = FALSE], 1,
                 function(r) paste(names(sites)[r], collapse = "+"))
region_keys <- c("OSM", "Face", "Hand", "OSM+Face", "OSM+Hand", "Face+Hand", "OSM+Face+Hand")
members <- lapply(region_keys, function(k) sort(names(region)[region == k]))
names(members) <- region_keys
n_in <- function(k) length(members[[k]])

# 4. Venn diagram --------------------------------------------------------------
circle <- function(x0, y0, name, r = 2.8) {
  w <- seq(0, 2 * pi, length.out = 200)
  data.frame(x = x0 + r * cos(w), y = y0 + r * sin(w), site = name)
}
circles <- rbind(circle(-1.8, 1.2, "OSM"), circle(1.8, 1.2, "Face"), circle(0, -1.8, "Hand"))
colours <- c(OSM = "#1f78b4", Face = "#ff7f00", Hand = "#33a02c")

counts_pos <- data.frame(
  key = region_keys,
  x   = c(-3.0, 3.0,  0.0, 0.0, -1.9,  1.9, 0.0),
  y   = c( 2.0, 2.0, -3.5, 2.4, -0.9, -0.9, 0.3))
counts_pos$n <- sapply(counts_pos$key, n_in)

circle_titles <- data.frame(
  x = c(-3.6, 3.6, 0), y = c(4.6, 4.6, -5.2), site = names(sites),
  label = sprintf("%s\n%d species, n = %d samples", names(sites), lengths(sets), n_samples))

# Species names of each region as text blocks around the diagram
dy <- 0.36   # line spacing
text_block <- function(key, title, x, y, ncol = 1) {
  nm <- members[[key]]
  head <- data.frame(x = x, y = y, label = sprintf("%s (%d)", title, length(nm)), bold = TRUE)
  if (!length(nm)) return(head)
  per_col <- ceiling(length(nm) / ncol)
  i <- seq_along(nm) - 1
  rbind(head, data.frame(x = x + (i %/% per_col) * 5.2, y = y - (i %% per_col + 1.3) * dy,
                         label = nm, bold = FALSE))
}
block_height <- function(key) (n_in(key) + 2.3) * dy
left_x <- -12.5; right_x <- 6.4; top_y <- 4.6

labels <- rbind(
  text_block("OSM",      "OSM only",   left_x, top_y),
  text_block("OSM+Hand", "OSM + hand", left_x, top_y - block_height("OSM")),
  text_block("OSM+Face", "OSM + face", left_x, top_y - block_height("OSM") - block_height("OSM+Hand")),
  text_block("OSM+Face+Hand", "All three sites", right_x, top_y),
  text_block("Face+Hand", "Face + hand", right_x, top_y - block_height("OSM+Face+Hand")),
  text_block("Face", "Face only", right_x,
             top_y - block_height("OSM+Face+Hand") - block_height("Face+Hand")),
  text_block("Hand", "Hand only", left_x, -6.0, ncol = 4)
)

venn <- ggplot() +
  geom_polygon(data = circles, aes(x, y, fill = site, colour = site),
               alpha = 0.25, linewidth = 0.8) +
  geom_text(data = counts_pos, aes(x, y, label = n), size = 6, fontface = "bold") +
  geom_text(data = circle_titles, aes(x, y, label = label, colour = site),
            size = 5, fontface = "bold", lineheight = 0.9) +
  scale_fill_manual(values = colours) +
  scale_colour_manual(values = colours) +
  coord_equal(clip = "off") +
  theme_void(base_size = 12) +
  theme(legend.position = "none", plot.margin = margin(10, 10, 10, 10))

# Supplement: Venn diagram with the species names of every region
p_lists <- venn +
  geom_text(data = labels[!labels$bold, ], aes(x, y, label = label), hjust = 0, size = 2.9,
            fontface = "italic") +
  geom_text(data = labels[labels$bold, ], aes(x, y, label = label), hjust = 0, size = 3.4,
            fontface = "bold") +
  geom_blank(data = data.frame(x = c(left_x, right_x + 6.5), y = c(top_y, min(labels$y))),
             aes(x, y))                      # keeps room for the name lists
ggsave(file.path(out_dir, "species_venn_lists.png"), p_lists, width = 15, height = 10, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "species_venn_lists.tiff"), p_lists, width = 15, height = 10, dpi = 1200, compression = "lzw", bg = "white")

# 5. Main figure: A Venn, B share of reads, C core species ------------------------
# B: for each site, share of its reads (mean % over the site's samples) from
#    species present at this site and at both other sites (core), at this site
#    and one other site, only at this site, from species not present at this
#    site (below the presence threshold) and from reads not classified to
#    species level.
groups_b <- c("Shared by all three sites", "Shared with one other site", "Only at this site",
              "Other species (below threshold at this site)", "Not classified to species level")
group_colours <- c("#08519c", "#6baed6", "#c6dbef", "#d9d9d9", "#969696")
share_long <- do.call(rbind, lapply(names(sites), function(s) {
  n_sites <- rowSums(present)
  grp <- ifelse(!present[, s], groups_b[4],
                ifelse(n_sites == 3, groups_b[1], ifelse(n_sites == 2, groups_b[2], groups_b[3])))
  v <- c(tapply(mean_rel[, s], factor(grp, levels = groups_b[1:4]), sum),
         mean(pct_unclass[cols_of[[s]]]))
  data.frame(site = s, group = groups_b, pct = as.numeric(v))
}))
share_long$group <- factor(share_long$group, levels = rev(groups_b))
share_long$site  <- factor(share_long$site, levels = names(sites))
core <- share_long[share_long$group == groups_b[1], ]
p_share <- ggplot(share_long, aes(site, pct, fill = group)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.4) +
  geom_text(data = core, aes(site, pct / 2, label = sprintf("%.0f %%", pct)),
            colour = "white", fontface = "bold", size = 4.2) +
  scale_fill_manual(values = setNames(group_colours, groups_b), breaks = groups_b, name = NULL) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 100, 25)) +
  labs(x = NULL, y = "Share of reads (mean %)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        axis.text.x = element_text(size = 12, colour = colours[names(sites)], face = "bold"),
        legend.position = "bottom", legend.direction = "vertical", legend.text = element_text(size = 10))

# C: the species shared by all three sites; dot size = prevalence (% of samples
#    with >= min_rel_abund), colour = mean relative abundance
core_sp <- members[["OSM+Face+Hand"]]
core_sp <- core_sp[order(rowMeans(mean_rel[core_sp, , drop = FALSE]))]
dots <- data.frame(species = factor(rep(core_sp, length(sites)), levels = core_sp),
                   site = factor(rep(names(sites), each = length(core_sp)), levels = names(sites)),
                   prevalence = as.vector(prevalence[core_sp, ]) * 100,
                   abundance = pmax(as.vector(mean_rel[core_sp, ]), 0.01))
p_core <- ggplot(dots, aes(site, species)) +
  geom_point(aes(size = prevalence, fill = abundance), shape = 21, colour = "grey30", stroke = 0.3) +
  scale_size_area(max_size = 9, breaks = c(25, 50, 75, 100), limits = c(0, 100),
                  name = "Prevalence\n(% of samples)") +
  scale_fill_gradient(low = "#deebf7", high = "#08306b", trans = "log10",
                      breaks = c(0.1, 1, 10), labels = c("0.1", "1", "10"),
                      name = "Mean relative\nabundance (%)") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major = element_line(colour = "grey92"),
        axis.text.y = element_text(face = "italic", size = 10.5),
        axis.text.x = element_text(size = 12, colour = colours[names(sites)], face = "bold"))

library(patchwork)
fig <- venn + p_share + p_core +
  plot_layout(widths = c(1.35, 0.55, 1)) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(out_dir, "Figure_2_species_overview.png"), fig, width = 17, height = 7.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Figure_2_species_overview.tiff"), fig, width = 17, height = 7.5, dpi = 1200, compression = "lzw", bg = "white")

# 5b. Rank abundance plot (supplement): one panel per site --------------------
#    All species with >= 1 read at the site, ranked by their mean relative
#    abundance over the site's samples (log scale). Colour = group as in B;
#    the 10 most abundant species per site are labelled. Dashed line = rank
#    at which the species reach 95 % of the site's species-level reads
#    (cumulative mean relative abundance).
rank_long <- do.call(rbind, lapply(names(sites), function(s) {
  v <- sort(mean_rel[mean_rel[, s] > 0, s], decreasing = TRUE)
  n_sites <- rowSums(present[names(v), , drop = FALSE])
  grp <- ifelse(!present[names(v), s], groups_b[4],
                ifelse(n_sites == 3, groups_b[1], ifelse(n_sites == 2, groups_b[2], groups_b[3])))
  data.frame(site = s, species = names(v), rank = seq_along(v), abundance = as.numeric(v),
             group = grp, label = ifelse(seq_along(v) <= 10, names(v), ""))
}))
# Rank at which the cumulative mean relative abundance reaches 95 % of the
# site's species-level reads (reads not classified to species are left out)
cut95 <- do.call(rbind, lapply(names(sites), function(s) {
  a <- rank_long$abundance[rank_long$site == s]
  data.frame(site = s, rank = which(cumsum(a) / sum(a) >= 0.95)[1])
}))
cut95$label <- sprintf("95 %% of reads:\n%d species", cut95$rank)
rank_long$site  <- factor(rank_long$site, levels = names(sites),
                          labels = sprintf("%s (%d species, n = %d samples)", names(sites),
                                           table(factor(rank_long$site, levels = names(sites))), n_samples))
cut95$site <- factor(cut95$site, levels = names(sites), labels = levels(rank_long$site))
rank_long$group <- factor(rank_long$group, levels = groups_b[1:4])
point_colours <- setNames(c("#08519c", "#6baed6", "#c6dbef", "#bdbdbd"), groups_b[1:4])
p_rank <- ggplot(rank_long, aes(rank, abundance)) +
  geom_vline(data = cut95, aes(xintercept = rank), linetype = "dashed", colour = "#b2182b", linewidth = 0.5) +
  geom_text(data = cut95, aes(x = rank, y = 1e-4, label = label), hjust = 1.08, vjust = 0.5,
            colour = "#b2182b", size = 3.6, lineheight = 0.9) +
  geom_line(colour = "grey70", linewidth = 0.4) +
  geom_point(aes(fill = group), shape = 21, colour = "grey30", stroke = 0.2, size = 1.8) +
  ggrepel::geom_text_repel(aes(label = label), fontface = "italic", size = 3.2, direction = "y",
                           xlim = log10(c(150, 1200)), ylim = log10(c(0.2, 80)),   # log units, right of the 95 % lines
                           hjust = 0, segment.colour = "grey60",
                           segment.size = 0.3, min.segment.length = 0, max.overlaps = Inf, seed = 1) +
  facet_wrap(~ site, ncol = 1) +
  scale_x_log10(breaks = c(1, 10, 100, 1000), limits = c(1, max(rank_long$rank))) +
  scale_y_log10(breaks = 10^(-4:2), labels = c("0.0001", "0.001", "0.01", "0.1", "1", "10", "100")) +
  scale_fill_manual(values = point_colours, drop = FALSE, name = NULL) +
  guides(fill = guide_legend(override.aes = list(size = 4))) +
  labs(x = "Species rank (log scale)", y = "Mean relative abundance (%, log scale)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 12, face = "bold", hjust = 0),
        legend.position = "bottom", legend.text = element_text(size = 10))
ggsave(file.path(out_dir, "Figure_S2_rank_abundance.png"), p_rank, width = 11, height = 13, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Figure_S2_rank_abundance.tiff"), p_rank, width = 11, height = 13, dpi = 1200, compression = "lzw", bg = "white")

# 6. Tables --------------------------------------------------------------------
# Share of each site's reads (mean % over the site's samples) covered by the
# species of a region. The last two rows complete the total to 100 %.
share <- function(spp) colSums(mean_rel[spp, , drop = FALSE])
mean_unclass <- sapply(cols_of, function(cols) mean(pct_unclass[cols]))
not_present  <- setdiff(rownames(rel), in_any)
regions_tab <- data.frame(
  region  = c(region_keys, "species not present at any site", "not classified to species level"),
  species = c(sapply(region_keys, n_in), length(not_present), sum(unclassified)),
  rbind(t(sapply(region_keys, function(k) share(members[[k]]))),
        share(not_present), mean_unclass),
  row.names = NULL)
names(regions_tab)[3:5] <- paste0(names(sites), "_mean_rel_abund_pct")

species_tab <- data.frame(
  species = in_any,
  region  = factor(region[in_any], levels = region_keys),
  setNames(as.data.frame(prevalence[in_any, ] * 100), paste0(names(sites), "_prevalence_pct")),
  setNames(as.data.frame(mean_rel[in_any, ]),         paste0(names(sites), "_mean_rel_abund_pct")),
  row.names = NULL)
species_tab <- species_tab[order(species_tab$region, -species_tab$OSM_mean_rel_abund_pct), ]
species_tab$region <- as.character(species_tab$region)

round_df <- function(x) { n <- sapply(x, is.numeric); x[n] <- lapply(x[n], round, 2); x }
write_xlsx(list(regions = round_df(regions_tab), species = round_df(species_tab)),
           file.path(out_dir, "species_venn.xlsx"))

# Supplementary table: species of every Venn region (shared species first)
supp_keys   <- c("OSM+Face+Hand", "OSM+Face", "OSM+Hand", "Face+Hand", "OSM", "Face", "Hand")
supp_labels <- c("OSM, face and hand", "OSM and face", "OSM and hand", "Face and hand",
                 "OSM only", "Face only", "Hand only")
supp <- species_tab[order(match(species_tab$region, supp_keys), -rowMeans(species_tab[, 6:8]),
                          species_tab$species), ]
supp <- data.frame(
  "Venn region" = supp_labels[match(supp$region, supp_keys)],
  "Species"     = supp$species,
  setNames(round(supp[, 3:5], 1), paste0("Prevalence ", c("OSM", "face", "hand"), " (%)")),
  setNames(signif(supp[, 6:8], 2), paste0("Mean relative abundance ", c("OSM", "face", "hand"), " (%)")),
  check.names = FALSE, row.names = NULL)
write_xlsx(list(Species = supp), file.path(out_dir, "supplementary_table_venn_species.xlsx"))

# 7. Values reported in the text -----------------------------------------------
cat(sprintf("Samples: %s\n", paste(sprintf("%s n = %d", names(sites), n_samples), collapse = ", ")))
cat(sprintf("Species present (>= %g %% in >= %g %% of samples): %s; %d species at >= 1 site\n",
            min_rel_abund, min_prevalence * 100,
            paste(sprintf("%s %d", names(sites), lengths(sets)), collapse = ", "), length(in_any)))
cat("\nSpecies per Venn region and mean relative abundance (%) they account for per site:\n")
print(round_df(regions_tab), row.names = FALSE)
cat(sprintf("\nShared by all three sites: %s\n", paste(members[["OSM+Face+Hand"]], collapse = ", ")))
cat(sprintf("OSM only: %s\n", paste(members[["OSM"]], collapse = ", ")))
message("Done. Results saved to ", out_dir)
