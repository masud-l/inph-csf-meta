# =============================================================================
# forest_bist.R  —  Shared, BIST-style SMD forest plot
# -----------------------------------------------------------------------------
# Strategy: metafor does the statistics; ggplot2 does the rendering. Every
# biomarker forest plot is produced by THIS ONE function, so all panels in the
# manuscript are typographically and structurally identical.
#
# Comparison encoding: the plot makes vs-HC vs. vs-AD unmistakable in THREE
# ways - the bold biomarker title, a colour-coded comparison subtitle, and the
# pooled diamond drawn in the comparison's accent colour.
#
# The plot is assembled with patchwork from four vertically-aligned panels:
#   [ study labels ] [ group sizes ] [ forest ] [ numeric SMD (95% CI) + weight ]
# v1.2.0 (Reviewer request): the group-size panel shows the number of iNPH
# patients and of comparator participants per study, with the totals on the
# pooled row and in the caption.
# Sharing one y-scale across panels guarantees the rows line up exactly.
# =============================================================================

# ---- Extract a 4-digit year from a study label, if present ------------------
.study_year <- function(s) {
  y <- stringr::str_extract(s, "(19|20)\\d{2}")
  suppressWarnings(as.numeric(y))
}

# ---- P value as written in the text: "< .001", "= .032", "> .99" -----------
# Same rounding as fmt_p() in scripts/07_tables.R (3 decimals, no leading zero).
.fmt_p_text <- function(p) {
  if (is.na(p))   return("not estimable")
  if (p < 0.001)  return("< .001")
  if (p > 0.99)   return("> .99")
  paste("=", sub("^0", "", sprintf("%.3f", p)))
}

# ---- Build the per-row plotting frame from a run_smd_one() result -----------
.forest_frame <- function(result, order_by = "effect") {
  es <- result$es
  df <- data.frame(
    study    = es$study,
    estimate = as.numeric(es$yi),
    se       = sqrt(as.numeric(es$vi)),
    n_inph   = if (!is.null(es$En)) as.integer(es$En) else NA_integer_,
    n_comp   = if (!is.null(es$Cn)) as.integer(es$Cn) else NA_integer_
  )
  df$ci_lb <- df$estimate - 1.96 * df$se
  df$ci_ub <- df$estimate + 1.96 * df$se

  # Study weights from the fitted random-effects model (percentage).
  df$weight <- if (!is.null(result$fit)) as.numeric(weights(result$fit))
               else 100

  ord <- switch(order_by,
    effect = order(df$estimate),
    year   = order(.study_year(df$study), df$study),
    alpha  = order(df$study, decreasing = TRUE),
    none   = rev(seq_len(nrow(df)))
  )
  df <- df[ord, , drop = FALSE]
  df$y <- seq_len(nrow(df)) + 1L     # row 1 reserved for the pooled diamond
  df
}

# ---- Main entry point -------------------------------------------------------
# result     : output of run_smd_one()
# biomarker  : biomarker name; defaults to result$summary$biomarker
# comparison : "iNPH_vs_HC" / "iNPH_vs_AD"; defaults to result$summary$comparison
# xlab       : x-axis label
# order_by   : "effect" | "year" | "alpha" | "none"
# show_pi    : NULL (default) = draw the 95% prediction interval for the
#              principal biomarkers (PI_BIOMARKERS) when k >= PI_MIN_K;
#              TRUE / FALSE forces it on / off (still needs k >= PI_MIN_K).
#              Added in the revision (Reviewer request). The interval is the
#              one already computed in Step 02 (summary$pi_lb / pi_ub); this
#              function only draws it, so no estimate changes.
PI_BIOMARKERS <- c("AB42", "NFL", "pTau181", "tTau")
forest_bist <- function(result,
                        biomarker  = NULL,
                        comparison = NULL,
                        xlab       = "Standardized mean difference (Hedges' g)",
                        order_by   = "effect",
                        show_pi    = NULL) {

  # --- Resolve identity and styling -----------------------------------------
  if (is.null(biomarker))  biomarker  <- result$summary$biomarker
  if (is.null(comparison)) comparison <- result$summary$comparison
  bm_label <- biomarker_label(biomarker)
  cs       <- comparison_style(comparison)   # $label, $color, $tag
  comp_col <- cs$color

  df <- .forest_frame(result, order_by)
  has_pool <- !is.null(result$fit)

  # Pooled estimate (row y = 1).
  if (has_pool) {
    pooled <- data.frame(est = as.numeric(result$fit$b),
                         lb  = result$fit$ci.lb,
                         ub  = result$fit$ci.ub)
  } else {
    pooled <- data.frame(est = df$estimate[1], lb = df$ci_lb[1],
                         ub = df$ci_ub[1])
  }
  diamond <- data.frame(
    x = c(pooled$lb, pooled$est, pooled$ub, pooled$est),
    y = c(1,         1 + 0.32,   1,         1 - 0.32)
  )

  # 95% prediction interval (already computed in run_smd_one / Step 02).
  pi_lb <- if (has_pool) result$summary$pi_lb else NA_real_
  pi_ub <- if (has_pool) result$summary$pi_ub else NA_real_
  if (is.null(show_pi))
    show_pi <- toupper(biomarker) %in% toupper(PI_BIOMARKERS)
  show_pi <- isTRUE(show_pi) && has_pool && result$fit$k >= PI_MIN_K &&
    is.finite(pi_lb) && is.finite(pi_ub)

  # Shared y scale across all three panels. The top limit leaves a full extra
  # row of headroom ABOVE the topmost study for the column-header row, plus a
  # margin so the header text is never clipped. Increase the "+ 1.8" if headers
  # still clip; decrease it to tighten the white space at the top.
  y_lim <- c(0.4, max(df$y) + 1.8)
  y_scale <- scale_y_continuous(limits = y_lim, expand = c(0, 0))

  # Box size scaled by weight (sqrt so area, not side, tracks weight).
  df$box <- scales::rescale(sqrt(df$weight), to = c(2, 6.5))

  # --- x-axis range: pad symmetrically around 0 ------------------------------
  x_rng <- range(c(df$ci_lb, df$ci_ub, diamond$x, 0,
                   if (show_pi) c(pi_lb, pi_ub)))
  x_pad <- diff(x_rng) * 0.08
  x_lim <- c(x_rng[1] - x_pad, x_rng[2] + x_pad)

  # Column-header row sits one row above the topmost study. Edit HEADER_Y to
  # move every header up/down together; it must stay below y_lim's top (which
  # is max(df$y) + 1.8) or the header text will clip again.
  header_y <- max(df$y) + 1.0

  # --- Panel 1: study labels -------------------------------------------------
  p_lab <- ggplot(df) +
    geom_text(aes(x = 0, y = y, label = study),
              hjust = 0, size = 3.1, colour = BIST_BLACK) +
    { if (has_pool)
        annotate("text", x = 0, y = 1, label = "Pooled estimate",
                 hjust = 0, fontface = "bold", size = 3.1, colour = BIST_BLACK) } +
    annotate("text", x = 0, y = header_y, label = "Study",
             hjust = 0, fontface = "bold", size = 3.0, colour = BIST_BLACK) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    y_scale +
    theme_void(base_family = BIST_FONT) +
    theme(plot.margin = margin(12, 2, 12, 8))

  # --- Panel 1b: group sizes (iNPH | comparator), totals on the pooled row --
  comp_abbr <- if (grepl("HC$", comparison)) "HC" else
               if (grepl("AD$", comparison)) "AD" else "Control"
  tot_inph <- sum(df$n_inph, na.rm = TRUE)
  tot_comp <- sum(df$n_comp, na.rm = TRUE)
  fmt_n    <- function(x) ifelse(is.na(x), "\u2014",
                                formatC(x, big.mark = ",", format = "d"))
  p_n <- ggplot(df) +
    geom_text(aes(x = 0.50, y = y, label = fmt_n(n_inph)),
              hjust = 1, size = 3.0, colour = BIST_BLACK) +
    geom_text(aes(x = 0.98, y = y, label = fmt_n(n_comp)),
              hjust = 1, size = 3.0, colour = BIST_BLACK) +
    annotate("text", x = 0.50, y = 1, label = fmt_n(tot_inph),
             hjust = 1, fontface = "bold", size = 3.0, colour = BIST_BLACK) +
    annotate("text", x = 0.98, y = 1, label = fmt_n(tot_comp),
             hjust = 1, fontface = "bold", size = 3.0, colour = BIST_BLACK) +
    annotate("text", x = 0.50, y = header_y, label = "iNPH",
             hjust = 1, fontface = "bold", size = 3.0, colour = BIST_BLACK) +
    annotate("text", x = 0.98, y = header_y, label = comp_abbr,
             hjust = 1, fontface = "bold", size = 3.0, colour = BIST_BLACK) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    y_scale +
    theme_void(base_family = BIST_FONT) +
    theme(plot.margin = margin(12, 2, 12, 2))

  # --- Panel 2: the forest (diamond + pooled line in comparison colour) ------
  p_for <- ggplot() +
    geom_vline(xintercept = 0, colour = BIST_GREY, linewidth = 0.4) +
    { if (has_pool)
        geom_vline(xintercept = pooled$est, colour = comp_col,
                   linetype = "dotted", linewidth = 0.4) } +
    geom_segment(data = df,
                 aes(x = ci_lb, xend = ci_ub, y = y, yend = y),
                 colour = BIST_BLACK, linewidth = 0.5) +
    geom_point(data = df, aes(x = estimate, y = y, size = box),
               shape = 15, colour = BIST_BLACK) +
    scale_size_identity() +
    # Prediction interval: thin line with end caps through the pooled row,
    # drawn first so the diamond sits on top of it.
    { if (show_pi)
        geom_segment(data = data.frame(x = pi_lb, xend = pi_ub),
                     aes(x = x, xend = xend, y = 1, yend = 1),
                     colour = comp_col, linewidth = 0.5) } +
    { if (show_pi)
        geom_segment(data = data.frame(x = c(pi_lb, pi_ub)),
                     aes(x = x, xend = x, y = 1 - 0.16, yend = 1 + 0.16),
                     colour = comp_col, linewidth = 0.5) } +
    { if (has_pool)
        geom_polygon(data = diamond, aes(x = x, y = y),
                     fill = comp_col, colour = comp_col) } +
    scale_x_continuous(limits = x_lim) +
    y_scale +
    labs(x = xlab) +
    theme_bist() +
    theme(axis.text.y = element_blank(), axis.title.y = element_blank(),
          plot.margin = margin(12, 6, 12, 6))

  # --- Panel 3: numeric column ----------------------------------------------
  df$lab_est <- sprintf("%.2f (%.2f to %.2f)",
                        df$estimate, df$ci_lb, df$ci_ub)
  df$lab_wt  <- sprintf("%.1f", df$weight)
  pooled_lab <- sprintf("%.2f (%.2f to %.2f)",
                        pooled$est, pooled$lb, pooled$ub)

  p_num <- ggplot(df) +
    geom_text(aes(x = 0, y = y, label = lab_est),
              hjust = 0, size = 3.0, colour = BIST_BLACK) +
    { if (has_pool)
        geom_text(aes(x = 1, y = y, label = lab_wt),
                  hjust = 1, size = 3.0, colour = BIST_GREY) } +
    { if (has_pool)
        annotate("text", x = 0, y = 1, label = pooled_lab,
                 hjust = 0, fontface = "bold", size = 3.0, colour = BIST_BLACK) } +
    annotate("text", x = 0, y = header_y,
             label = "SMD (95% CI)", hjust = 0, fontface = "bold",
             size = 3.0, colour = BIST_BLACK) +
    { if (has_pool)
        annotate("text", x = 1, y = header_y, label = "Wt, %",
                 hjust = 1, fontface = "bold", size = 3.0, colour = BIST_GREY) } +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    y_scale +
    theme_void(base_family = BIST_FONT) +
    theme(plot.margin = margin(12, 8, 12, 6))

  # --- Caption: pooled-effect P, then heterogeneity -------------------------
  # (Revision, 27 Nov 2026) The caption first gives the P value of the pooled
  # SMD (z test of SMD = 0; f$pval) - the same P as in the Results text,
  # Table 2 and Supplementary Table S3 - and then the heterogeneity statistics,
  # with Cochran's Q test (f$QEp) labelled as such. The earlier caption showed
  # only "Q-test P", which readers could mistake for the P of the pooled effect.
  cap <- if (has_pool) {
    f <- result$fit
    # Two lines, so the caption stays within the panel width.
    sprintf(paste0("Random-effects model (%s). k = %d studies. Pooled effect P %s.\n",
                   "Heterogeneity: I\u00B2 = %.0f%%, \u03C4\u00B2 = %.3f, Cochran's Q P %s."),
            f$method, f$k, .fmt_p_text(f$pval), f$I2, f$tau2, .fmt_p_text(f$QEp))
  } else if (nrow(df) == 1) {
    "Single study - descriptive estimate only; not pooled."
  } else {
    sprintf("k = %d studies (fewer than %d) - individual estimates shown; not pooled.",
            nrow(df), MIN_K)
  }

  # Participants (v1.2.0): group totals over the studies shown.
  cap <- paste0(cap, sprintf(
    "\nParticipants: %s (iNPH %s; %s %s) in %d %s.",
    fmt_n(tot_inph + tot_comp), fmt_n(tot_inph), comp_abbr, fmt_n(tot_comp),
    nrow(df), if (nrow(df) == 1) "study" else "studies"))

  # Explain the prediction-interval line in the caption (last line).
  if (show_pi)
    cap <- paste0(cap, sprintf(
      "\nThin line through the diamond: 95%% prediction interval (%.2f to %.2f; t distribution, k - 2 df).",
      pi_lb, pi_ub))

  # --- Compose: title = biomarker, subtitle = comparison (colour-coded) ------
  combined <- patchwork::wrap_plots(p_lab, p_n, p_for, p_num,
                                    widths = c(2.8, 1.35, 3.9, 2.9)) +
    patchwork::plot_annotation(
      title    = bm_label,
      subtitle = cs$label,
      caption  = cap,
      theme    = theme_bist() +
        theme(plot.subtitle = element_text(colour = comp_col,
                                           size = 11))
    )
  combined
}
