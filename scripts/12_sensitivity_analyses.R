# =============================================================================
# Step 12 - Sensitivity analyses of the pooled SMDs (peer review)
# Script: 12_sensitivity_analyses.R
# =============================================================================
#
# Purpose
# -------
# Re-pool every biomarker x comparison that is meta-analysed in the primary
# analysis (k >= MIN_K) under the sensitivity rules agreed during the
# revision, so the reviewers' robustness questions are answered from one
# script:
#
#   Scenario                                   Reviewer comments
#   ---------------------------------------    -------------------------------
#   Directly reported means and SDs only       R1.7 converted data, R1.10, R3.3
#   One report per centre or series            R1.1 participant overlap, R1.7
#   Said 2022 and Torretta 2018/2021 omitted   R1.7, R1.10 (range-derived)
#   Kamalian 2024 omitted                      R1.8 comparator definition
#   Clinical controls omitted (vs HC)          R1.7 control selection, R1.8,
#                                              R2.1
#   Lumbar CSF only (ventricular omitted)      CSF sampling site
#   Studies with both an HC and an AD arm      R1.7 dual-comparator pattern
#
# It also writes the per-study HC and AD SMDs for studies with both arms, the
# age meta-regression with each Torretta report omitted (decision 4), and the
# R session information (package versions, R1.10). Prediction intervals
# (R1.7) are produced by Step 02 for the primary analysis and here for every
# scenario.
#
# Where the rows come from
# ------------------------
# - Primary rows: output/tables/clean_data.rds (Step 01).
# - R1 (25 Nov 2026): the primary sheets are the reviewed workbooks minus
#   Vanninen 2021, Seppala 2012 and Kudo 2000 (AD); see sheet List decisions. Every
#   sensitivity scenario below therefore REMOVES rows from the primary set.
#   The "List nonprimary" sheet now holds only excluded or unusable rows and
#   is not read here.
# - Direct vs converted means/SDs: data/conversion_status.csv, one row per
#   primary row, derived from Dr. Nila's conversion_audit.csv (24 Nov 2026).
#   direct_mean_sd = 0 marks means/SDs estimated from medians and quartiles
#   (Luo mean, Wan SD).
#
# Outputs
# -------
# output/tables/sensitivity_smd.csv
# output/tables/sensitivity_dual_comparator_studies.csv
# output/tables/sensitivity_age_torretta.csv
# output/tables/Repository_Table_R1_SMD_sensitivity.docx
# output/tables/session_info.txt
#
# Run order
# ---------
# Requires Steps 01 and 02. Independent of Steps 03-11.
# =============================================================================

source("R/00_setup.R")
source("R/load_data.R")            # clean_biomarker()
source("R/meta_smd.R")             # run_smd_one(), smd_prediction_interval()
source("R/theme_bist.R")           # biomarker_label(), comparison_style()
source("R/meta_regression.R")      # run_age_metareg()

if (!requireNamespace("officer", quietly = TRUE))
  install.packages("officer", repos = "https://cloud.r-project.org")
library(officer)

# Proposed number: S6 became free when the SMD-derived AUC tables were
# dropped. Change here if the manuscript numbers it differently.
SENS_TABLE_LABEL <- "Repository Table R1"   # v1.2.0: not in the submitted supplement (S6/S8 there are other tables)

# Reports from the same centre or series whose participants may overlap
# (not stated in the publications). The one-report scenario keeps, for each
# biomarker x comparison, the report with the largest total n in each group.
OVERLAP_GROUPS <- list(
  Jeppsson   = "^Jeppsson et al\\., 20(13|16|19)",
  Santangelo = "^Santangelo et al\\., 20(17|19)",
  Torretta   = "^Torretta et al\\., 20(18|21)",
  deGeus     = "^de Geus et al\\., 20(23|25)",
  Yang       = "^Yang [FL] et al\\., 2023")
# Range-derived means (medians and ranges converted).
RANGE_DERIVED <- "^(Said et al\\., 2022|Torretta et al\\., 20(18|21))"
# Healthy-control arms that were clinical, non-neurodegenerative patients
# rather than volunteers or surgical patients.
CLINICAL_HC <- c("Schirinzi et al., 2015", "de Geus et al., 2023",
                 "de Geus et al., 2025", "Pyykko et al., 2014")

COLS <- c("study", "biomarker", "comparison", "sheet",
          "En", "Em", "Esd", "Cn", "Cm", "Csd", "CSF_Type", "iNPH_age")
WB   <- c(iNPH_vs_HC = file.path(PATHS$data, "CSF_iNPH_vs_HC.xlsx"),
          iNPH_vs_AD = file.path(PATHS$data, "CSF_iNPH_vs_AD.xlsx"))

# ---- Primary rows -----------------------------------------------------------
prim <- readRDS(file.path(PATHS$tables, "clean_data.rds"))$smd[, COLS]

# ---- Scenario helpers -------------------------------------------------------
drop_studies <- function(d, pattern, comparison = NULL) {
  hit <- grepl(pattern, d$study)
  if (!is.null(comparison)) hit <- hit & d$comparison == comparison
  d[!hit, , drop = FALSE]
}
one_report <- function(d) {
  d$.tot <- d$En + d$Cn
  drop <- rep(FALSE, nrow(d))
  for (pat in OVERLAP_GROUPS) {
    g <- grepl(pat, d$study)
    for (key in unique(paste(d$comparison, d$biomarker)[g])) {
      idx <- which(g & paste(d$comparison, d$biomarker) == key)
      if (length(idx) > 1) drop[idx[-which.max(d$.tot[idx])]] <- TRUE
    }
  }
  d$.tot <- NULL
  d[!drop, , drop = FALSE]
}
within_study <- function(d) {
  id   <- paste(d$study, d$biomarker)
  both <- intersect(id[d$comparison == "iNPH_vs_HC"],
                    id[d$comparison == "iNPH_vs_AD"])
  d[id %in% both, , drop = FALSE]
}

# ---- Direct vs converted means/SDs ------------------------------------------
conv <- read.csv(file.path(PATHS$data, "conversion_status.csv"),
                 stringsAsFactors = FALSE, fileEncoding = "UTF-8")
row_key <- function(d) enc2utf8(paste(d$comparison, d$study, d$sheet, sep = "|"))
direct  <- conv$direct_mean_sd[match(row_key(prim), row_key(conv))]
if (anyNA(direct)) {
  warning("conversion_status.csv has no entry for ", sum(is.na(direct)),
          " primary row(s); they are left out of the direct-only analysis:\n  ",
          paste(row_key(prim)[is.na(direct)], collapse = "\n  "), call. = FALSE)
}
message("Primary rows with directly reported means/SDs: ",
        sum(direct %in% 1), " of ", nrow(prim))

# ---- Study characteristics (coded by Dr. Nila, Nov 2026) --------------------
# Used for two scenarios added after the coding: AD comparisons in which CSF
# contributed to the AD diagnosis (incorporation; R1.8, R2.1), and Jurjevic
# 2017, whose AD comparator was possible iNPH with AD features identified
# clinically or by an AD-pattern CSF profile.
chars_path <- file.path(PATHS$data, "study_characteristics.xlsx")
csf_dx_studies <- character(0)
if (file.exists(chars_path)) {
  chars <- as.data.frame(suppressMessages(readxl::read_excel(chars_path,
                                                             sheet = "Coding")))
  csf_dx_studies <- chars$study[chars$AD_dx_used_CSF %in% "Yes"]
  message("AD comparisons with CSF-based AD diagnosis: ",
          paste(csf_dx_studies, collapse = "; "))
} else {
  message("(study_characteristics.xlsx not found - CSF-diagnosis scenario skipped)")
}
drop_ad <- function(d, studies)
  d[!(d$comparison == "iNPH_vs_AD" & d$study %in% studies), , drop = FALSE]

# ---- Scenarios --------------------------------------------------------------
SCENARIOS <- list(
  list(id = "primary", label = "Primary analysis", data = prim),
  list(id = "direct_only", label = "Directly reported means and SDs only",
       data = prim[direct %in% 1, , drop = FALSE]),
  list(id = "one_report",
       label = "One report per centre or series (possible participant overlap)",
       data = one_report(prim)),
  list(id = "range_omitted",
       label = "Said 2022 and Torretta 2018 and 2021 omitted (range-derived means)",
       data = drop_studies(prim, RANGE_DERIVED)),
  list(id = "kamalian_omitted", label = "Kamalian 2024 omitted",
       data = drop_studies(prim, "^Kamalian")),
  list(id = "seppala_omitted",
       label = "Seppälä 2012 omitted (AD and iNPH classified within one cohort)",
       data = drop_studies(prim, "^Sepp")),
  list(id = "clinical_controls_omitted",
       label = "Clinical control groups omitted from the healthy-control comparison",
       data = prim[!(prim$comparison == "iNPH_vs_HC" &
                       prim$study %in% CLINICAL_HC), , drop = FALSE]),
  list(id = "lumbar_only", label = "Lumbar CSF only (ventricular CSF omitted)",
       data = prim[is.na(prim$CSF_Type) |
                     tolower(trimws(prim$CSF_Type)) == "lumbar", , drop = FALSE]),
  list(id = "within_study",
       label = "Studies with both a healthy-control and an AD arm",
       data = within_study(prim)),
  list(id = "ad_csf_dx_omitted",
       label = "AD comparisons with CSF-based AD diagnosis omitted",
       data = drop_ad(prim, csf_dx_studies)),
  list(id = "jurjevic_ad_omitted",
       label = "Jurjevic 2017 AD comparison omitted",
       data = drop_ad(prim, prim$study[grepl("^Jurjevi", prim$study)]))
)

# Biomarker x comparison combinations pooled in the primary analysis.
k_prim  <- table(paste(prim$comparison, prim$biomarker, sep = "::"))
TARGETS <- names(k_prim)[k_prim >= MIN_K]

row_sig <- function(d) {
  d <- d[order(d$study), , drop = FALSE]
  paste(d$study, d$En, d$Em, d$Esd, d$Cn, d$Cm, d$Csd, sep = "|")
}

# ---- Run --------------------------------------------------------------------
message("Running ", length(SCENARIOS), " scenarios over ", length(TARGETS),
        " pooled biomarker x comparison combinations ...")
rows <- list()
for (s in SCENARIOS) {
  for (tg in TARGETS) {
    cmp <- strsplit(tg, "::")[[1]][1]; bm <- strsplit(tg, "::")[[1]][2]
    p0 <- prim[prim$comparison == cmp & prim$biomarker == bm, , drop = FALSE]
    d  <- s$data[s$data$comparison == cmp & s$data$biomarker == bm, ,
                 drop = FALSE]
    same <- identical(row_sig(d), row_sig(p0))
    if (s$id != "primary" && same) next          # scenario does not touch it
    if (anyDuplicated(d$study))
      stop("duplicate study rows in scenario '", s$id, "' for ", tg)
    added   <- setdiff(d$study, p0$study)
    removed <- setdiff(p0$study, d$study)
    base <- data.frame(
      scenario = s$id, analysis = s$label, comparison = cmp, biomarker = bm,
      k = nrow(d), estimate = NA_real_, ci_lb = NA_real_, ci_ub = NA_real_,
      pval = NA_real_, I2 = NA_real_, tau2 = NA_real_,
      pi_lb = NA_real_, pi_ub = NA_real_,
      studies_added = paste(added, collapse = "; "),
      studies_removed = paste(removed, collapse = "; "),
      stringsAsFactors = FALSE)
    if (nrow(d) >= MIN_K) {
      r <- run_smd_one(d)$summary
      base[c("estimate", "ci_lb", "ci_ub", "pval", "I2", "tau2",
             "pi_lb", "pi_ub")] <-
        r[c("estimate", "ci_lb", "ci_ub", "pval", "I2", "tau2",
            "pi_lb", "pi_ub")]
    }
    rows[[length(rows) + 1]] <- base
  }
}
sens <- do.call(rbind, rows)

# Change from the primary estimate (same biomarker x comparison), and whether
# the 95% CI moves to the other side of zero (or onto it).
key     <- paste(sens$comparison, sens$biomarker)
is_prim <- sens$scenario == "primary"
is_sig  <- !is.na(sens$ci_lb) & (sens$ci_lb > 0 | sens$ci_ub < 0)
p_est   <- setNames(sens$estimate[is_prim], key[is_prim])
p_sig   <- setNames(is_sig[is_prim], key[is_prim])
sens$change_from_primary  <- sens$estimate - unname(p_est[key])
sens$significance_changed <- ifelse(is.na(sens$ci_lb), NA,
                                    is_sig != unname(p_sig[key]))

write.csv(sens, file.path(PATHS$tables, "sensitivity_smd.csv"),
          row.names = FALSE)
message("Sensitivity estimates written to sensitivity_smd.csv (",
        nrow(sens), " rows)")

flip <- sens[sens$significance_changed %in% TRUE, , drop = FALSE]
if (nrow(flip)) {
  message("\nScenarios in which the 95% CI changes side of zero:")
  print(flip[, c("analysis", "comparison", "biomarker", "k", "estimate",
                 "ci_lb", "ci_ub")], row.names = FALSE, digits = 3)
} else {
  message("\nNo scenario moves a 95% CI across zero.")
}

# ---- Dual-comparator pattern within studies ---------------------------------
ws <- within_study(prim)
es <- metafor::escalc(measure = "SMD", m1i = Em, sd1i = Esd, n1i = En,
                      m2i = Cm, sd2i = Csd, n2i = Cn, data = ws)
es$se <- sqrt(es$vi)
hc <- es[es$comparison == "iNPH_vs_HC", c("study", "biomarker", "yi", "se")]
ad <- es[es$comparison == "iNPH_vs_AD", c("study", "biomarker", "yi", "se")]
dual <- merge(hc, ad, by = c("study", "biomarker"), suffixes = c("_HC", "_AD"))
names(dual) <- c("study", "biomarker", "smd_vs_HC", "se_vs_HC",
                 "smd_vs_AD", "se_vs_AD")
dual$pattern <- ifelse(dual$smd_vs_HC < 0 & dual$smd_vs_AD > 0,
                       "lower than HC, higher than AD",
                ifelse(dual$smd_vs_HC < 0 & dual$smd_vs_AD < 0,
                       "lower than both",
                ifelse(dual$smd_vs_HC > 0 & dual$smd_vs_AD > 0,
                       "higher than both", "higher than HC, lower than AD")))
dual <- dual[order(dual$biomarker, dual$study), ]
write.csv(dual, file.path(PATHS$tables,
                          "sensitivity_dual_comparator_studies.csv"),
          row.names = FALSE)
message("\nStudies with both an HC and an AD arm (per-study SMDs in ",
        "sensitivity_dual_comparator_studies.csv):")
for (bm in intersect(c("AB42", "pTau181", "tTau", "NFL"), dual$biomarker)) {
  tab <- table(dual$pattern[dual$biomarker == bm])
  message(sprintf("  %-8s k = %2d: %s", bm, sum(tab),
                  paste(sprintf("%s %d", names(tab), tab), collapse = "; ")))
}

# ---- Age meta-regression with each Torretta report omitted (decision 4) -----
# The Torretta cohorts are the oldest (mean iNPH age 85 and 86 years) and may
# drive the age slope.
age_rows <- list()
for (cmp in c("iNPH_vs_HC", "iNPH_vs_AD")) {
  fit_row <- function(dat, label) {
    reg <- suppressWarnings(run_age_metareg(dat, "AB42", cmp))
    data.frame(comparison = cmp, analysis = label, k = reg$k,
               slope_per_year = reg$slope, ci_lb = reg$ci[1],
               ci_ub = reg$ci[2], p_value = reg$p, R2_percent = reg$R2)
  }
  age_rows[[length(age_rows) + 1]] <- fit_row(prim, "Primary analysis")
  for (st in c("Torretta et al., 2018", "Torretta et al., 2021")) {
    if (!any(prim$study == st & prim$comparison == cmp &
             prim$biomarker == "AB42" & !is.na(prim$iNPH_age))) next
    age_rows[[length(age_rows) + 1]] <-
      fit_row(prim[prim$study != st, , drop = FALSE], paste(st, "omitted"))
  }
  age_rows[[length(age_rows) + 1]] <-
    fit_row(drop_studies(prim, "^Torretta"), "Both Torretta reports omitted")
}
age_tbl <- do.call(rbind, age_rows)
write.csv(age_tbl, file.path(PATHS$tables, "sensitivity_age_torretta.csv"),
          row.names = FALSE)
message("\nAge meta-regression (Abeta42) with Torretta reports omitted:")
print(transform(age_tbl, slope_per_year = round(slope_per_year, 4),
                ci_lb = round(ci_lb, 4), ci_ub = round(ci_ub, 4),
                p_value = signif(p_value, 3), R2_percent = round(R2_percent, 1)),
      row.names = FALSE)

# ---- Word table -------------------------------------------------------------
fmt_ci <- function(e, l, h) ifelse(is.na(e), "Not pooled",
                                   sprintf("%.2f (%.2f to %.2f)", e, l, h))
fmt_pi <- function(lb, ub, k) ifelse(is.na(lb) | k < PI_MIN_K, "\u2014",
                                     sprintf("%.2f to %.2f", lb, ub))
fmt_i2 <- function(x) ifelse(is.na(x), "\u2014", sprintf("%.1f", x))

doc <- read_docx()
doc <- body_add_par(doc, paste0(SENS_TABLE_LABEL,
  ". Sensitivity analyses of the pooled standardized mean differences"),
  style = "heading 2")
for (cmp in c("iNPH_vs_HC", "iNPH_vs_AD")) {
  blk <- sens[sens$comparison == cmp, , drop = FALSE]
  if (!nrow(blk)) next
  prim_blk <- blk[blk$scenario == "primary", , drop = FALSE]
  bm_order <- prim_blk$biomarker[order(-abs(prim_blk$estimate))]
  scen_order <- vapply(SCENARIOS, `[[`, "", "id")
  out <- list()
  for (bm in bm_order) {
    b <- blk[blk$biomarker == bm, , drop = FALSE]
    b <- b[order(match(b$scenario, scen_order)), , drop = FALSE]
    out[[bm]] <- data.frame(
      Biomarker = c(biomarker_label(bm), rep("", nrow(b) - 1)),
      Analysis  = b$analysis,
      Studies   = b$k,
      SMD       = fmt_ci(b$estimate, b$ci_lb, b$ci_ub),
      PI        = fmt_pi(b$pi_lb, b$pi_ub, b$k),
      I2        = fmt_i2(b$I2),
      stringsAsFactors = FALSE)
  }
  m <- do.call(rbind, out)
  names(m) <- c("Biomarker", "Analysis", "No. of Studies", "SMD (95% CI)",
                "95% PI", "I\u00B2, %")
  doc <- body_add_par(doc, comparison_style(cmp)$label, style = "Normal")
  doc <- body_add_table(doc, m, style = "table_template")
  doc <- body_add_par(doc, "", style = "Normal")
}
fn <- c(
  "Each analysis re-pools the biomarker with the same random-effects model as the primary analysis (REML, Hedges g, z-based 95% CI). Only analyses that change the set of contributing studies are listed under each biomarker.",
  "Directly reported means and SDs only: contrasts whose means and SDs were estimated from medians and interquartile ranges (Luo mean, Wan SD) are excluded.",
  "One report per centre or series: where reports from the same centre or series may share participants (Jeppsson 2013, 2016 and 2019; Santangelo 2017 and 2019; Torretta 2018 and 2021; de Geus 2023 and 2025; Yang F and Yang L 2023), only the report with the largest total sample is kept for each biomarker. The publications do not state shared participants, so all reports are in the primary analysis.",
  "Said 2022 and Torretta 2018 and 2021 omitted: these reports give medians and ranges, so their means were estimated from the range.",
  "Kamalian 2024 omitted: its AD comparator was biomarker-positive mild cognitive impairment due to AD rather than AD dementia, and its healthy controls had higher NfL than its iNPH patients.",
  "Seppälä 2012 omitted: its AD and iNPH groups are separate classifications of one ventricular-CSF cohort, and at least one patient met both diagnoses (Table 3 footnote).",
  "Clinical control groups omitted: removes healthy-control arms made up of clinical patients without neurodegeneration (Schirinzi 2015, suspected polyneuropathy; de Geus 2023 and 2025, cognitively unimpaired neurology patients; Pyykkö 2014, patients investigated for NPH without iNPH).",
  "Lumbar CSF only: omits contrasts measured in ventricular or biopsy-matched CSF, where any are in the primary analysis.",
  "Studies with both a healthy-control and an AD arm: restricted to studies contributing both comparisons for the biomarker, so the two pooled estimates come from the same studies.",
  "AD comparisons with CSF-based AD diagnosis omitted: excludes the AD comparisons of studies in which CSF biomarkers explicitly contributed to the AD diagnosis (study-characteristics coding), to address incorporation bias.",
  "Jurjevic 2017 AD comparison omitted: its comparator group was patients with possible iNPH and AD features, identified clinically or by an AD-pattern CSF profile.",
  paste0("PI, 95% prediction interval (t distribution with k \u2212 2 degrees of freedom), shown for analyses of at least ", PI_MIN_K, " studies. Not pooled: fewer than ", MIN_K, " studies."),
  "AD, Alzheimer disease; CI, confidence interval; iNPH, idiopathic normal pressure hydrocephalus; MCI, mild cognitive impairment; SMD, standardized mean difference."
)
for (line in fn) doc <- body_add_par(doc, line, style = "Normal")
out_docx <- file.path(PATHS$tables, "Repository_Table_R1_SMD_sensitivity.docx")
print(doc, target = out_docx)
message("\n  wrote ", out_docx)

# ---- Session information (package versions, R1.10) --------------------------
writeLines(capture.output(sessionInfo()),
           file.path(PATHS$tables, "session_info.txt"))
message("  wrote ", file.path(PATHS$tables, "session_info.txt"))

message("\n12_sensitivity_analyses.R complete.")
