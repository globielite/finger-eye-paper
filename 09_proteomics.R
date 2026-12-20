# 09 – Proteomics of the ocular surface: proteome-wide associations with the
#      ocular microbiome (FEAST, alpha diversity) and eye rubbing
#
# Questions:
#   1. Which ocular surface proteins are associated with the FEAST source
#      contributions to the ocular microbiome (own hand, own face, other hands,
#      other faces, negative controls, unknown)?
#   2. Which proteins are associated with eye rubbing (eye rubbers vs.
#      non-eye-rubbers, and the continuous eye rubbing score)?
#   3. Which proteins are associated with the alpha diversity (Shannon) of the
#      ocular microbiome of the same eye?
#   4. Are skin-associated proteins increased in eye rubbers?
# All proteins are tested; there is no pre-selection by function.
# Run from the folder that contains the scripts.
# Requires 08_feast_analysis.R to have been run (FEAST contributions).
#
# Input:   data/20260707_240_DZ (1).xlsx (proteomics core facility, FragPipe),
#            sheet "combined proteins cleaned": normalised MaxLFQ intensities
#            of all proteins, including the skin keratins that the facility
#            flags as possible contaminants. (The sheet "proteinGroups DE test"
#            is not used: the skin keratins are removed there.)
#          data/Finger_Eye_analysis_metadata.xlsx, sheet "Analysis"
#          data/best_nb_tax_merged_freq_tax.tsv (16S, for Shannon diversity)
#          output/08_feast_analysis/feast_results.xlsx, sheet "per_participant_pct"
#
# Samples: one eye per participant (n = 34). Sample IDs "<participant>OS"
#   (left) / "OD" (right); "1214OD" is a typo for participant 214.
#   Case/control status is taken from the study metadata (participant 206 is a
#   case; the core facility's design sheet wrongly lists 206 as control).
#
# Protein quantification:
#   Human proteins only. MaxLFQ intensities as provided by the core facility
#   (FragPipe; vsn-normalised so that the intensity of a protein can be
#   compared between samples), log2-transformed. MaxLFQ is used rather than
#   iBAQ because the analyses compare the same protein between samples (iBAQ
#   is meant for comparing different proteins within a sample).
#   Missing values (protein not quantified in a sample) are not imputed: each
#   protein is analysed in the samples in which it was quantified.
#   Proteome-wide analyses: proteins quantified in >= 50 % of the samples
#   (>= 17 of 34).
#
# Predictors:
#   FEAST        contribution (%) of each source to the participant's ocular
#                microbiome (script 08; left and right eye pooled per
#                participant); effect per 10 percentage points
#   Eye rubbing  eye rubber (frequency + force of eye rubbing > 10) vs.
#                non-eye-rubber (<= 10), as in Table 1; and the continuous
#                score (frequency + force, 2-18); effect per 1 score point
#   Shannon      Shannon diversity of the same eye as the proteomics sample
#                (ASV level, chloroplasts/mitochondria removed, rarefied to
#                100 reads, mean of 100 rarefactions; eyes with < 100 reads
#                excluded); effect per 1 unit
#
# Statistics:
#   1-3  For every protein and predictor (samples in which the protein was
#        quantified; at least 10 samples and, for eye rubbers vs. non-rubbers,
#        at least 3 per group): Spearman correlation of log2 MaxLFQ with the
#        FEAST contributions, the eye rubbing score and Shannon diversity;
#        Mann-Whitney U test eye rubbers vs. non-eye-rubbers. Rank-based tests are used because the FEAST
#        contributions are very skewed (a linear model was dominated by single
#        participants with high contributions).
#        Effect sizes: Spearman rho; log2 fold change from a simple linear
#        regression (per 10 % FEAST contribution, eye rubbers vs.
#        non-eye-rubbers, per 1 rubbing score point, per 1 Shannon unit)
#        with 95 % CI.
#        Benjamini-Hochberg correction across all proteins, separately for
#        each predictor (q < 0.05 considered significant).
#   4    Skin-associated proteins (cornified epidermis and eccrine sweat, not
#        produced by the ocular surface epithelium): KRT1, KRT2, KRT9, KRT10,
#        KRT77, FLG, FLG2, DSG1, DSC1, CDSN, DCD. Analysed if quantified in
#        >= 5 samples.
#        a) each protein, eye rubbers vs. non-eye-rubbers:
#           detection (quantified or not): Fisher's exact test;
#           abundance (log2 MaxLFQ, samples in which it was quantified, at
#           least 3 per group): Mann-Whitney U test and linear model;
#           Benjamini-Hochberg across the skin proteins, separately per test
#        b) skin protein score = mean z-score of log2 MaxLFQ of the skin
#           proteins quantified in >= 50 % of samples (mean of the available
#           proteins per sample); Mann-Whitney U test and linear model
#        c) enrichment: are the log2 fold changes (eye rubbers vs.
#           non-eye-rubbers, from 2) of the skin proteins higher than those of
#           all other proteins? Mann-Whitney U test
#   Skin keratins are also common laboratory contaminants; no procedural blank
#   samples are available for proteomics. Contamination should, however, not
#   differ between eye rubbers and non-eye-rubbers.
#
# Output:  output/09_proteomics/
#   proteomics_results.xlsx    sheet "overview": number of significant
#                              proteins per predictor; "significant": all
#                              protein-predictor pairs with q < 0.05; one sheet
#                              per predictor with all proteins; "skin_proteins",
#                              "skin_score", "skin_enrichment"; values per
#                              participant (predictors, skin proteins)
#   proteome_volcano.png/.tiff  volcano plot per predictor, skin proteins marked
#   skin_proteins_rubbing.png/.tiff  skin protein score and single skin proteins,
#                              eye rubbers vs. non-eye-rubbers
#   console: values reported in the text

library(readxl)
library(writexl)
library(vegan)
library(ggplot2)
library(ggrepel)
library(patchwork)

file_prot  <- "data/20260707_240_DZ (1).xlsx"
min_detect <- 0.5     # proteome-wide: quantified in >= 50 % of samples
min_skin   <- 5       # skin proteins: quantified in >= 5 samples
min_group  <- 3       # eye rubbing: >= 3 quantified samples per group
rub_cut    <- 10      # eye rubber: frequency + force > 10
skin_genes <- c("KRT1", "KRT2", "KRT9", "KRT10", "KRT77", "FLG", "FLG2",
                "DSG1", "DSC1", "CDSN", "DCD")
out_dir    <- "output/09_proteomics"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(42)

# 1. Proteomics: log2 MaxLFQ of human proteins ---------------------------------
a <- as.data.frame(read_excel(file_prot, sheet = "combined proteins cleaned", guess_max = 5000))
lfq_cols <- grep("^MaxLFQ [0-9]+O[SD]$", names(a), value = TRUE)
samples <- sub("^MaxLFQ ", "", lfq_cols)
participant <- sub("O[SD]$", "", samples)
participant[participant == "1214"] <- "214"

human <- a$Organism == "Homo sapiens"
lfq <- log2(apply(as.matrix(a[human, lfq_cols]), 2, as.numeric))   # NA = not quantified
info <- data.frame(protein_id = a$`Protein ID`[human], gene = a$Gene[human],
                   description = a$Description[human], n_quantified = rowSums(!is.na(lfq)))
info$gene[is.na(info$gene)] <- info$protein_id[is.na(info$gene)]
keep <- info$n_quantified >= min_detect * length(samples)
Y <- t(lfq[keep, ])                               # samples x proteins
prot <- info[keep, ]

# 2. Participant data: group, eye rubbing, FEAST, Shannon ----------------------
d <- data.frame(participant = participant, sample = samples,
                osm_sample = paste0(participant, "_", ifelse(grepl("OS$", samples), "OL", "OR")))
meta <- as.data.frame(read_excel("data/Finger_Eye_analysis_metadata.xlsx", sheet = "Analysis"))
meta <- meta[!duplicated(meta$`patient nr.`), ]
i <- match(d$participant, as.character(meta$`patient nr.`))
d$group  <- factor(meta$`CASE/CONTROL`[i], levels = c("CONTROL", "CASE"))
d$score  <- as.numeric(meta$`Frequency of eye rubbing/touch`[i]) + as.numeric(meta$`Force of eye rubbing`[i])
d$rubber <- factor(ifelse(d$score > rub_cut, "Eye rubber", "Non-eye-rubber"),
                   levels = c("Non-eye-rubber", "Eye rubber"))
stopifnot(!anyNA(d$group), !anyNA(d$rubber))

feast <- as.data.frame(read_excel("output/08_feast_analysis/feast_results.xlsx", sheet = "per_participant_pct"))
k <- match(d$participant, as.character(feast$participant))
feast_src <- c("own hand", "own face", "other hands", "other faces", "controls", "Unknown")
for (s in feast_src) d[[paste("FEAST", s)]] <- feast[[s]][k] / 100      # fraction

tab <- read.delim("data/best_nb_tax_merged_freq_tax.tsv", check.names = FALSE, stringsAsFactors = FALSE)
tab <- tab[!grepl("Chloroplast|Mitochondria", tab$Taxon), ]
osm <- as.matrix(tab[, grep("^[0-9]+_O[LR]$", names(tab), value = TRUE)])
reads <- colSums(osm)
x <- t(osm[, reads >= 100])
shannon <- rowMeans(replicate(100, diversity(suppressWarnings(rrarefy(x, 100)), "shannon")))
d$shannon <- unname(shannon[d$osm_sample])         # NA if the eye has < 100 reads

# Predictors: column in d, numeric coding, scale of the reported effect
predictors <- c(setNames(paste("FEAST", feast_src), paste("FEAST", feast_src)),
                `Eye rubber vs. non-eye-rubber` = "rubber", `Eye rubbing score` = "score",
                `Shannon diversity` = "shannon")
effect_unit <- c(setNames(rep("per 10 % contribution", length(feast_src)), paste("FEAST", feast_src)),
                 `Eye rubber vs. non-eye-rubber` = "eye rubbers vs. non-eye-rubbers",
                 `Eye rubbing score` = "per 1 score point",
                 `Shannon diversity` = "per 1 Shannon unit")
pred_value <- function(col) if (col == "rubber") as.numeric(d$rubber == "Eye rubber") else d[[col]]
pred_scale <- function(col) if (startsWith(col, "FEAST")) 0.1 else 1

# 3. Proteome-wide tests: log2(MaxLFQ) vs. predictor ---------------------------
# Per protein, in the samples in which it was quantified:
#   test (p):  Spearman correlation (FEAST, Shannon) or Mann-Whitney U test
#              (eye rubbers vs. non-eye-rubbers). Rank-based, because the FEAST
#              contributions are very skewed (most participants near 0, single
#              participants up to 48 %), so that in a linear model one
#              participant can determine the result.
#   effect:    Spearman rho (FEAST, Shannon), and the log2 fold change from a
#              simple linear regression (same as lm(y ~ x)) with 95 % CI
fit_one <- function(x, y, binary) {
  ok <- !is.na(x) & !is.na(y)
  x <- x[ok]; y <- y[ok]; n <- length(y)
  if (n < 10 || (binary && min(sum(x == 1), sum(x == 0)) < min_group))
    return(c(n = n, rho = NA, p = NA, est = NA, se = NA, df = NA))
  xc <- x - mean(x)
  est <- sum(xc * (y - mean(y))) / sum(xc^2)
  res <- y - mean(y) - est * xc
  if (binary) { rho <- NA; p <- wilcox.test(y[x == 1], y[x == 0], exact = FALSE)$p.value
  } else { ct <- cor.test(x, y, method = "spearman", exact = FALSE); rho <- ct$estimate; p <- ct$p.value }
  c(n = n, rho = unname(rho), p = p, est = est, se = sqrt(sum(res^2) / (n - 2) / sum(xc^2)), df = n - 2)
}
fit_all <- function(xv, Ymat, scale, binary) {
  f <- as.data.frame(t(apply(Ymat, 2, function(y) fit_one(xv, y, binary))))
  data.frame(n = f$n, test = if (binary) "Mann-Whitney U" else "Spearman",
             rho = f$rho, p = f$p, t = f$est / f$se,
             log2FC = f$est * scale,
             log2FC_low = (f$est - qt(0.975, f$df) * f$se) * scale,
             log2FC_high = (f$est + qt(0.975, f$df) * f$se) * scale)
}
res <- lapply(names(predictors), function(nm) {
  col <- predictors[[nm]]
  r <- fit_all(pred_value(col), Y, pred_scale(col), binary = col == "rubber")
  r <- cbind(predictor = nm, effect = effect_unit[[nm]], prot, r)
  r <- r[!is.na(r$p), ]
  r$q <- p.adjust(r$p, "BH")
  r[order(r$p), ]
})
names(res) <- names(predictors)
all_res <- do.call(rbind, res)
all_res$skin <- all_res$gene %in% skin_genes
rownames(all_res) <- NULL

overview <- do.call(rbind, lapply(res, function(r) data.frame(
  predictor = r$predictor[1], n_participants_max = max(r$n), n_participants_median = median(r$n),
  proteins_tested = nrow(r),
  p_below_0.05 = sum(r$p < 0.05), q_below_0.05 = sum(r$q < 0.05),
  q_below_0.05_up = sum(r$q < 0.05 & r$log2FC > 0), q_below_0.05_down = sum(r$q < 0.05 & r$log2FC < 0),
  lowest_q = min(r$q))))
significant <- all_res[all_res$q < 0.05, ]

# 4. Skin-associated proteins in eye rubbers ------------------------------------
gene_h <- toupper(info$gene)
stopifnot(all(sapply(skin_genes, function(g) sum(gene_h == g)) <= 1))   # one row per skin protein
skin_det <- sapply(skin_genes, function(g) max(c(0, info$n_quantified[gene_h == g])))
skin_test <- skin_genes[skin_det >= min_skin]
skin_val <- sapply(skin_test, function(g) lfq[gene_h == g, ])          # log2 MaxLFQ, NA = not quantified
rub <- d$rubber == "Eye rubber"
lm_rub <- function(y) {
  fit <- lm(y ~ rubber, data = data.frame(y = y, rubber = d$rubber))
  c(est = coef(fit)[["rubberEye rubber"]], confint(fit)["rubberEye rubber", ],
    p = summary(fit)$coefficients["rubberEye rubber", "Pr(>|t|)"])
}
skin_res <- do.call(rbind, lapply(skin_test, function(g) {
  v <- skin_val[, g]; q <- !is.na(v)
  testable <- sum(q & rub) >= min_group && sum(q & !rub) >= min_group
  l <- if (testable) lm_rub(v) else c(est = NA, NA, NA, p = NA)
  data.frame(gene = g, quantified_rubbers = sprintf("%d/%d", sum(q & rub), sum(rub)),
             quantified_non_rubbers = sprintf("%d/%d", sum(q & !rub), sum(!rub)),
             p_fisher_detection = fisher.test(table(factor(q, c(FALSE, TRUE)), d$rubber))$p.value,
             median_log2_rubbers = median(v[rub], na.rm = TRUE),
             median_log2_non_rubbers = median(v[!rub], na.rm = TRUE),
             p_mann_whitney = if (testable) wilcox.test(v[rub], v[!rub], exact = FALSE)$p.value else NA,
             log2FC_lm = l[["est"]], log2FC_low = l[[2]], log2FC_high = l[[3]], p_lm = l[["p"]])
}))
skin_res$q_fisher_detection <- p.adjust(skin_res$p_fisher_detection, "BH")
skin_res$q_mann_whitney     <- p.adjust(skin_res$p_mann_whitney, "BH")
skin_res$q_lm               <- p.adjust(skin_res$p_lm, "BH")

score_genes <- skin_test[skin_det[skin_test] >= min_detect * length(samples)]
d$skin_score <- rowMeans(scale(skin_val[, score_genes, drop = FALSE]), na.rm = TRUE)
l <- lm_rub(d$skin_score)
skin_score <- data.frame(
  score = paste("Mean z-score of", paste(score_genes, collapse = ", ")),
  n_rubbers = sum(rub), n_non_rubbers = sum(!rub),
  median_rubbers = median(d$skin_score[rub]), median_non_rubbers = median(d$skin_score[!rub]),
  p_mann_whitney = wilcox.test(d$skin_score[rub], d$skin_score[!rub], exact = FALSE)$p.value,
  difference_lm = l[["est"]], ci_low = l[[2]], ci_high = l[[3]], p_lm = l[["p"]])

r_rub <- res[["Eye rubber vs. non-eye-rubber"]]
in_skin <- toupper(r_rub$gene) %in% skin_genes
skin_enrich <- data.frame(
  skin_proteins_in_proteome_analysis = paste(r_rub$gene[in_skin], collapse = ", "),
  n_skin = sum(in_skin), n_other = sum(!in_skin),
  median_log2FC_skin = median(r_rub$log2FC[in_skin]), median_log2FC_other = median(r_rub$log2FC[!in_skin]),
  skin_ranks_of_log2FC = paste(rank(-r_rub$log2FC)[in_skin], collapse = ", "),
  p_mann_whitney = wilcox.test(r_rub$log2FC[in_skin], r_rub$log2FC[!in_skin], exact = FALSE)$p.value)

# 5. Tables ---------------------------------------------------------------------
sig4 <- function(df) { num <- sapply(df, is.numeric); df[num] <- lapply(df[num], signif, 4); df }
values <- cbind(d, setNames(as.data.frame(skin_val), paste0(skin_test, "_log2_MaxLFQ")))
sheets <- c(list(overview = overview, significant = sig4(significant)),
            setNames(lapply(res, sig4), substr(gsub("[^A-Za-z]+", "_", names(res)), 1, 31)),
            list(skin_proteins = sig4(skin_res), skin_score = sig4(skin_score),
                 skin_enrichment = sig4(skin_enrich), values_per_participant = sig4(values)))
write_xlsx(sheets, file.path(out_dir, "proteomics_results.xlsx"))

# 6. Figures ---------------------------------------------------------------------
col_skin <- "#e6550d"; col_sig <- "#1f78b4"; col_other <- "grey75"
v <- all_res
v$predictor <- factor(v$predictor, levels = names(predictors))
v$class <- ifelse(v$skin, "Skin-associated protein", ifelse(v$q < 0.05, "q < 0.05", "Other"))
v$class <- factor(v$class, levels = c("Other", "q < 0.05", "Skin-associated protein"))
v <- v[order(v$class), ]
v$x <- ifelse(is.na(v$rho), v$log2FC, v$rho)       # rho for FEAST/score/Shannon, log2FC for rubbers vs. non-rubbers
lab <- v[v$skin | (v$q < 0.05 & ave(v$p, v$predictor, FUN = rank) <= 5), ]
x_of <- function(p) ifelse(p == "Eye rubber vs. non-eye-rubber", "log2 fold change", "Spearman rho")
volcano <- ggplot(v, aes(x, -log10(p))) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey60", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_point(aes(colour = class), size = 1.1, alpha = 0.8) +
  geom_text_repel(data = lab, aes(label = gene), size = 2.3, max.overlaps = 20,
                  segment.size = 0.2, min.segment.length = 0) +
  scale_colour_manual(values = c(Other = col_other, `q < 0.05` = col_sig,
                                 `Skin-associated protein` = col_skin), name = NULL) +
  facet_wrap(~ predictor, scales = "free_x", ncol = 4,
             labeller = labeller(predictor = function(p) sprintf("%s\n(x: %s)", p, x_of(p)))) +
  labs(x = "Spearman rho (FEAST, eye rubbing score, Shannon) / log2 fold change (eye rubbers vs. non-eye-rubbers)", y = expression(-log[10](p)),
       title = "Ocular surface proteome: associations with the ocular microbiome and eye rubbing",
       subtitle = sprintf("%d proteins (log2 MaxLFQ, quantified in >= 50 %% of samples); Spearman correlation / Mann-Whitney U test; dashed line = p = 0.05; blue = q < 0.05 (Benjamini-Hochberg per predictor)",
                          ncol(Y))) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.text = element_text(face = "bold"))
ggsave(file.path(out_dir, "proteome_volcano.png"), volcano, width = 13, height = 10, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "proteome_volcano.tiff"), volcano, width = 13, height = 10, dpi = 1200, compression = "lzw", bg = "white")

fills <- c(`Non-eye-rubber` = "#a6cee3", `Eye rubber` = "#1f78b4")
p_txt <- function(p) if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
fa <- ggplot(d, aes(rubber, skin_score, fill = rubber)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.6, linewidth = 0.4) +
  geom_point(shape = 21, size = 2.2, stroke = 0.3, colour = "white",
             position = position_jitter(width = 0.12, seed = 1)) +
  scale_fill_manual(values = fills, guide = "none") +
  scale_x_discrete(labels = sprintf("%s\n(n = %d)", levels(d$rubber), as.vector(table(d$rubber)))) +
  labs(x = NULL, y = "Skin protein score (mean z-score)",
       title = "A  Skin protein score",
       subtitle = sprintf("Mann-Whitney %s; linear model %s",
                          p_txt(skin_score$p_mann_whitney), p_txt(skin_score$p_lm))) +
  theme_minimal(base_size = 10) + theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank())
sr <- skin_res[!is.na(skin_res$p_lm), ]
sr$label <- sprintf("MW q = %.2f  (n = %s vs. %s)", sr$q_mann_whitney,sub("/.*", "", sr$quantified_rubbers),
                    sub("/.*", "", sr$quantified_non_rubbers))
sr$gene <- factor(sr$gene, levels = rev(sr$gene[order(sr$log2FC_lm)]))
fb <- ggplot(sr, aes(log2FC_lm, gene)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = log2FC_low, xmax = log2FC_high), width = 0, orientation = "y",
                colour = "grey40", linewidth = 0.4) +
  geom_point(size = 2.4, colour = col_skin) +
  geom_text(aes(x = max(log2FC_high) + 0.05 * diff(range(c(log2FC_low, log2FC_high))), label = label),
            hjust = 0, size = 2.8, colour = "grey30") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.6))) +
  labs(x = "log2 fold change, eye rubbers vs. non-eye-rubbers\n(log2 MaxLFQ, linear model, 95 % CI)", y = NULL,
       title = "B  Single skin-associated proteins") +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank())
skin_fig <- fa + fb + plot_layout(widths = c(1, 1.3))
ggsave(file.path(out_dir, "skin_proteins_rubbing.png"), skin_fig, width = 10, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "skin_proteins_rubbing.tiff"), skin_fig, width = 10, height = 4.5, dpi = 1200, compression = "lzw", bg = "white")

# 7. Values reported in the text -----------------------------------------------
cat(sprintf("Proteomics: n = %d participants (%d cases, %d controls; %d eye rubbers, %d non-eye-rubbers)\n",
            nrow(d), sum(d$group == "CASE"), sum(d$group == "CONTROL"), sum(rub), sum(!rub)))
cat(sprintf("Human proteins: %d identified, %d with MaxLFQ in >= 1 sample, %d quantified in >= 50 %% of samples (tested)\n",
            nrow(info), sum(info$n_quantified > 0), ncol(Y)))
cat(sprintf("FEAST available for %d, Shannon diversity for %d participants\n\n",
            sum(!is.na(d$`FEAST own hand`)), sum(!is.na(d$shannon))))
for (nm in names(res)) {
  r <- res[[nm]]
  cat(sprintf("%-32s %d proteins, n <= %d: %d p < 0.05, %d q < 0.05 (%d up, %d down); lowest q = %.3f\n",
              nm, nrow(r), max(r$n), sum(r$p < 0.05), sum(r$q < 0.05), sum(r$q < 0.05 & r$log2FC > 0),
              sum(r$q < 0.05 & r$log2FC < 0), min(r$q)))
  top <- head(r, 3)
  for (j in seq_len(nrow(top)))
    cat(sprintf("     %-10s n = %d, rho = %5.2f, log2FC %6.2f (95%% CI %.2f to %.2f), p = %.2g, q = %.3f\n",
                top$gene[j], top$n[j], top$rho[j], top$log2FC[j], top$log2FC_low[j], top$log2FC_high[j],
                top$p[j], top$q[j]))
}
cat("\nSkin-associated proteins, eye rubbers vs. non-eye-rubbers:\n")
for (j in seq_len(nrow(skin_res)))
  with(skin_res[j, ], cat(sprintf("   %-6s quantified %s vs. %s (Fisher p = %.3f); median log2 %.2f vs. %.2f; MW p = %.3f (q = %.2f); log2FC %.2f (%.2f to %.2f), p = %.3f (q = %.2f)\n",
                                  gene, quantified_rubbers, quantified_non_rubbers, p_fisher_detection,
                                  median_log2_rubbers, median_log2_non_rubbers,
                                  p_mann_whitney, q_mann_whitney, log2FC_lm, log2FC_low, log2FC_high,
                                  p_lm, q_lm)))
with(skin_score, cat(sprintf("Skin protein score (%s): median %.2f vs. %.2f; MW p = %.3f; linear model difference %.2f (%.2f to %.2f), p = %.3f\n",
                             paste(score_genes, collapse = ", "), median_rubbers, median_non_rubbers,
                             p_mann_whitney, difference_lm, ci_low, ci_high, p_lm)))
with(skin_enrich, cat(sprintf("Enrichment (proteome-wide eye rubbing log2FC, %d skin vs. %d other proteins): median log2FC %.2f vs. %.2f, p = %.3f\n",
                              n_skin, n_other, median_log2FC_skin, median_log2FC_other, p_mann_whitney)))
message("Done. Results saved to ", out_dir)
