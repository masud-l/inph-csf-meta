# =============================================================================
# run_figures_only.R  -  Re-draw all figures from the saved results (fast)
# -----------------------------------------------------------------------------
# Use this after a change to PLOTTING code only (R/forest_bist.R,
# R/theme_bist.R, R/forest_diagnostic.R, ...). It does not re-run any
# analysis: it reads the results saved by the last full pipeline run and
# re-renders the figures from them, so the numbers cannot change.
#
#   Step 04  individual forest plots, DTA forest plots, SROC curves
#            -> output/figures/
#   Step 11  Figure 3 and Supplementary Figures S1-S9 (composites)
#            -> output/figures/composite/
#   Step 14  Supplementary Figure S11 (QUADAS-2 traffic-light plot)
#            -> output/figures/composite/
#
# Not re-drawn here: Supplementary Figure S10 (funnel plots, Step 08) and
# Figure 2 (GraphPad / Step 05) - their captions do not use forest_bist().
#
# Run from the project root (open inph-csf-meta.Rproj), ideally in a fresh
# session (RStudio: Session > Restart R), then:
#   source("scripts/run_figures_only.R")
# =============================================================================

need <- file.path("output", "tables",
                  c("smd_results.rds", "clean_data.rds", "diagnostic_results.rds"))
missing <- need[!file.exists(need)]
if (length(missing))
  stop("Saved results not found (run the full pipeline once first): ",
       paste(missing, collapse = ", "))

steps <- c("scripts/04_render_figures.R",
           "scripts/11_composite_figures.R",
           "scripts/14_quadas2_traffic_light.R")

t0 <- Sys.time()
for (s in steps) {
  message("\n==== ", s, " ====")
  t1 <- Sys.time()
  source(s, encoding = "UTF-8")
  message(sprintf("     done in %.0f s", as.numeric(difftime(Sys.time(), t1, units = "secs"))))
}
message(sprintf("\nAll figures re-drawn in %.0f s. Results were not re-computed.",
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
