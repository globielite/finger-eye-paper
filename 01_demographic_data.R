# 01 – Demographic and clinical characteristics (Table 1)
#
# Compares eye rubbers and non-eye-rubbers.
# Eye rubbing score = frequency + force of eye rubbing;
#   eye rubber:     score > 10
#   non-eye-rubber: score <= 10
# (same cut-off as in 08_feast_analysis.R and 09_proteomics.R).
# Run from the folder that contains the scripts,
# so that the relative paths below work.
#
# Input:   data/Finger_Eye_analysis_metadata.xlsx, sheet "Analysis"
#          (two rows per participant, one per eye; all variables used here are
#          participant-level and identical in both rows, so one row per
#          participant is kept)
# Output:  output/01_demographic_data/table1.xlsx
#          console: values reported in the text (group sizes, age mean, SD
#          and range)
#
# Statistics:
#   Age                                   mean (SD), Welch's t-test
#   Sex, smoking, contact lens wear,      n (%), Fisher's exact test
#   allergy (CASE/CONTROL)
#   Eye rubbing frequency and force       median [IQR], Mann-Whitney U test

library(readxl)
library(writexl)

rub_cut <- 10   # eye rubber: score > 10
grp     <- c("Eye rubber", "Non-eye-rubber")

# 1. Load data: one row per participant ----------------------------------------
meta <- read_excel("data/Finger_Eye_analysis_metadata.xlsx", sheet = "Analysis")
meta <- meta[!duplicated(meta$`patient nr.`), ]

d <- data.frame(
  age       = meta$Age,
  sex       = factor(meta$`sex (m/w)`, levels = c("m", "w"), labels = c("male", "female")),
  smoker    = factor(meta$`smoker (yes/no)`, levels = c("no", "yes")),
  cl        = factor(meta$`CL (yes/no)`, levels = c("no", "yes")),
  allergy   = factor(meta$`CASE/CONTROL`, levels = c("CASE", "CONTROL"),
                     labels = c("allergic (CASE)", "non-allergic (CONTROL)")),
  frequency = as.numeric(meta$`Frequency of eye rubbing/touch`),
  force     = as.numeric(meta$`Force of eye rubbing`)
)
d$score <- d$frequency + d$force
stopifnot(!anyNA(d))
d$group <- factor(ifelse(d$score > rub_cut, grp[1], grp[2]), levels = grp)

# 2. Helper functions: one block of table rows per variable --------------------
fmt_p <- function(p) if (p < 0.001) "<0.001" else sprintf("%.3f", p)

two_cols <- function(s) setNames(data.frame(s[[grp[1]]], s[[grp[2]]]), grp)

# Continuous, approximately normal: mean (SD), Welch's t-test
row_mean <- function(x, label) {
  s <- tapply(x, d$group, function(v) sprintf("%.1f (%.1f)", mean(v), sd(v)))
  cbind(data.frame(Variable = label), two_cols(s),
        data.frame(p = fmt_p(t.test(x ~ d$group)$p.value), Test = "Welch's t-test"))
}

# Scores (ordinal / skewed): median [IQR], Mann-Whitney U test
row_median <- function(x, label) {
  s <- tapply(x, d$group, function(v) {
    q <- quantile(v, c(0.25, 0.5, 0.75))
    sprintf("%g [%g–%g]", q[2], q[1], q[3])
  })
  p <- wilcox.test(x ~ d$group, exact = FALSE)$p.value
  cbind(data.frame(Variable = label), two_cols(s),
        data.frame(p = fmt_p(p), Test = "Mann-Whitney U test"))
}

# Categorical: n (%) per level, Fisher's exact test
row_cat <- function(x, label) {
  tab <- table(x, d$group)
  pct <- prop.table(tab, margin = 2) * 100
  header <- cbind(data.frame(Variable = label), two_cols(list("", "") |> setNames(grp)),
                  data.frame(p = fmt_p(fisher.test(tab)$p.value), Test = "Fisher's exact test"))
  cells <- lapply(setNames(grp, grp), function(g) sprintf("%d (%.1f%%)", tab[, g], pct[, g]))
  levels <- cbind(data.frame(Variable = paste0("   ", rownames(tab))), as.data.frame(cells, check.names = FALSE),
                  data.frame(p = "", Test = ""))
  rbind(header, levels)
}

# 3. Table 1 -------------------------------------------------------------------
n <- table(d$group)
table1 <- rbind(
  row_mean(d$age, "Age (years), mean (SD)"),
  row_cat(d$sex, "Sex, n (%)"),
  row_cat(d$smoker, "Smoker, n (%)"),
  row_cat(d$cl, "Contact lens wear, n (%)"),
  row_cat(d$allergy, "Allergy, n (%)"),
  row_median(d$frequency, "Eye rubbing frequency, median [IQR]"),
  row_median(d$force, "Eye rubbing force, median [IQR]")
)
names(table1)[2:3] <- sprintf("%s (n = %d)", grp, n[grp])

# 4. Values reported in the text -----------------------------------------------
age_text <- function(v) sprintf("mean %.1f (SD %.1f), range %d–%d years",
                                mean(v), sd(v), min(v), max(v))
cat(sprintf("Participants: %d (%s %d, %s %d; eye rubber = score > %d)\n",
            nrow(d), grp[1], n[[grp[1]]], grp[2], n[[grp[2]]], rub_cut))
cat("Age, all participants:", age_text(d$age), "\n")
for (g in grp) cat(sprintf("Age, %-15s ", paste0(g, ":")), age_text(d$age[d$group == g]), "\n")
cat("\n")

# 5. Show and save -------------------------------------------------------------
print(table1, row.names = FALSE, right = FALSE)
dir.create("output/01_demographic_data", showWarnings = FALSE, recursive = TRUE)
write_xlsx(table1, "output/01_demographic_data/table1.xlsx")
message("Done. Table 1 saved to output/01_demographic_data/table1.xlsx")
