# =============================================================================
# Step 14 - QUADAS-2 traffic-light plot (Supplementary Figure S11)
# Script: 14_quadas2_traffic_light.R
# =============================================================================
#
# Purpose
# -------
# Plots the QUADAS-2 judgements of the seven diagnostic accuracy studies
# (iNPH vs Alzheimer disease) in the same style as the other composite figures
# (Step 11): theme_bist(), bold "A. ..." panel labels, comparison subtitle in
# the iNPH-vs-AD colour, two columns, 600-dpi LZW TIFF at the final width
# (7.1 in) + vector PDF at design size. The figure legend stays in the
# manuscript text.
#
#   A. Judgements by study   traffic-light grid: risk of bias D1-D4 + overall,
#                            applicability A1-A3; colour + symbol (+ ? -)
#   B. Judgements by domain  number of studies (of 7) with each judgement
#
# Judgements are those in data/quadas2_judgements.csv (reasons in the QUADAS-2
# table of the supplement). An alternative judgement of high is marked with a
# dagger (Hoshi 2021 D3, tested by omission in Supplementary Table S9;
# Kapaki 2007 and Schirinzi 2015 D4).
#
# Inputs : data/quadas2_judgements.csv
#          (study, index_tests, domain, judgement, alternative_high)
# Outputs: output/figures/composite/Supplementary_Figure_S11_QUADAS2.{tiff,pdf}
# Run    : any time (does not depend on Steps 01-13).
# =============================================================================

source("R/00_setup.R")
source("R/theme_bist.R")
library(ggplot2)
library(patchwork)

# ---- Layout settings (same values as Step 11) -------------------------------
FINAL_WIDTH <- 7.1     # inches, final printed width
GUTTER      <- 0.35    # design inches between the two columns
LABEL_SIZE  <- 20      # design pt for "A. ..." (~10-11 pt at final size)
PANEL_W_A   <- 7.4     # design inches, panel A (as the leave-one-out panels)
PANEL_W_B   <- 5.6     # design inches, panel B (columns sum to 13.35 in, as Step 11)
PANEL_H     <- 5.2     # design inches, both panels

OUT_DIR <- file.path(PATHS$figures, "composite")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

AD_STYLE <- comparison_style("iNPH_vs_AD")    # subtitle text + colour

# ---- Judgement colours and symbols ------------------------------------------
# Traffic-light convention. Checked for colour-vision deficiency (every pair
# separated in simulated protan/deutan/tritan vision); the symbol carries the
# judgement as well, so the figure also reads in greyscale.
JUDGEMENTS <- c("Low", "Unclear", "High")
J_FILL <- c(Low = "#0AAC23", Unclear = "#FBB315", High = "#B0201C")
J_EDGE <- c(Low = "#07851B", Unclear = "#C88A00", High = "#7F1713")
J_INK  <- c(Low = "#FFFFFF", Unclear = BIST_BLACK, High = "#FFFFFF")
J_SYM  <- c(Low = "+", Unclear = "?", High = "\u2212")
J_KEY  <- c(Low = "+  Low", Unclear = "?  Unclear", High = "\u2212  High")

DOMAINS <- c("D1", "D2", "D3", "D4", "Overall", "A1", "A2", "A3")
DOMAIN_LABELS <- c(D1 = "D1 Patient selection", D2 = "D2 Index test",
                   D3 = "D3 Reference standard", D4 = "D4 Flow and timing",
                   Overall = "Overall risk of bias",
                   A1 = "A1 Patient selection", A2 = "A2 Index test",
                   A3 = "A3 Reference standard")

# ---- Data -------------------------------------------------------------------
q <- read.csv(file.path(PATHS$data, "quadas2_judgements.csv"),
              encoding = "UTF-8", stringsAsFactors = FALSE)
stopifnot(all(q$domain %in% DOMAINS), all(q$judgement %in% JUDGEMENTS),
          all(table(q$study) == length(DOMAINS)))

studies <- sort(unique(q$study))
n_std   <- length(studies)
# "AB42;pTau181" -> "Abeta42, p-tau181" through the project's label map
q$index_label <- vapply(strsplit(q$index_tests, ";"), function(x)
  paste(biomarker_label(x), collapse = ", "), character(1))
q$judgement <- factor(q$judgement, levels = JUDGEMENTS)

# ---- Panel A: traffic-light grid --------------------------------------------
X_POS <- c(D1 = 1, D2 = 2, D3 = 3, D4 = 4, Overall = 5.3,
           A1 = 6.8, A2 = 7.8, A3 = 8.8)
X_STUDY <- -8.3         # study names (left-aligned)
X_INDEX <- -4.4         # index tests (left-aligned)
Y_HDR   <- n_std + 0.9  # domain codes
Y_GRP   <- n_std + 1.7  # "Risk of bias" / "Applicability concerns"
TXT     <- 11 / .pt     # base_size 11 in geom_text units

q$x <- X_POS[q$domain]
q$y <- match(q$study, rev(studies))
std_rows <- unique(q[, c("study", "index_label", "y")])

block <- data.frame(xmin = c(0.5, 6.3), xmax = c(5.8, 9.3))
p_a <- ggplot(q) +
  geom_rect(data = block, aes(xmin = xmin, xmax = xmax, ymin = 0.5,
                              ymax = n_std + 0.5),
            fill = NA, colour = "#D9D9D9", linewidth = 0.4) +
  geom_hline(yintercept = seq(1.5, n_std - 0.5, 1), colour = "#E6E6E6",
             linewidth = 0.35) +
  geom_point(aes(x, y, fill = judgement, colour = judgement), shape = 21,
             size = 6.6, stroke = 0.6) +
  lapply(JUDGEMENTS, function(j)
    geom_text(data = subset(q, judgement == j), aes(x, y), label = J_SYM[[j]],
              colour = J_INK[[j]], fontface = "bold", size = 4.4,
              family = BIST_FONT, vjust = 0.42)) +
  geom_text(data = subset(q, alternative_high == 1), aes(x + 0.34, y + 0.3),
            label = "\u2020", size = TXT, colour = BIST_BLACK,
            family = BIST_FONT) +
  geom_text(data = std_rows, aes(X_STUDY, y, label = study), hjust = 0,
            size = TXT, colour = BIST_BLACK, family = BIST_FONT) +
  geom_text(data = std_rows, aes(X_INDEX, y, label = index_label), hjust = 0,
            size = TXT * 0.9, colour = BIST_GREY, family = BIST_FONT) +
  annotate("text", x = X_POS, y = Y_HDR, label = names(X_POS),
           fontface = "bold", size = TXT, colour = BIST_BLACK,
           family = BIST_FONT) +
  annotate("text", x = c(mean(X_POS[1:5]), mean(X_POS[6:8])), y = Y_GRP,
           label = c("Risk of bias", "Applicability concerns"),
           fontface = "bold", size = TXT, colour = BIST_BLACK,
           family = BIST_FONT) +
  annotate("text", x = c(X_STUDY, X_INDEX), y = Y_HDR,
           label = c("Study", "Index test(s)"), hjust = 0, fontface = "bold",
           size = TXT, colour = BIST_BLACK, family = BIST_FONT) +
  scale_fill_manual(values = J_FILL, drop = FALSE, guide = "none") +
  scale_colour_manual(values = J_EDGE, drop = FALSE, guide = "none") +
  coord_cartesian(xlim = c(X_STUDY - 0.1, 9.4), ylim = c(0.4, Y_GRP + 0.5),
                  expand = FALSE, clip = "off") +
  labs(title = "A. Judgements by study", subtitle = AD_STYLE$label,
       caption = "+ low   ? unclear   \u2212 high   \u2020 alternative judgement of high") +
  theme_bist() +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text = element_blank(), axis.title = element_blank())

# ---- Panel B: judgements by domain (number of studies) ----------------------
Y_BAR <- c(D1 = 9, D2 = 8, D3 = 7, D4 = 6, Overall = 4.8,
           A1 = 2.9, A2 = 1.9, A3 = 0.9)          # gaps between the groups
BAR_H <- 0.34
GAP   <- 0.4                                       # % units, white gap between segments

s <- as.data.frame(table(domain = q$domain, judgement = q$judgement),
                   stringsAsFactors = FALSE)
s <- s[s$Freq > 0, ]
stopifnot(all(tapply(s$Freq, s$domain, sum) == n_std))
s$judgement <- factor(s$judgement, levels = JUDGEMENTS)
s <- s[order(s$domain, s$judgement), ]
s$pct  <- 100 * s$Freq / n_std
s$xmax <- ave(s$pct, s$domain, FUN = cumsum)
s$xmin <- s$xmax - s$pct
s$x0   <- ifelse(s$xmin > 0,   s$xmin + GAP, s$xmin)
s$x1   <- ifelse(s$xmax < 100, s$xmax - GAP, s$xmax)
s$y    <- Y_BAR[s$domain]

p_b <- ggplot(s) +
  geom_rect(aes(xmin = x0, xmax = x1, ymin = y - BAR_H, ymax = y + BAR_H,
                fill = judgement)) +
  lapply(JUDGEMENTS, function(j)
    geom_text(data = subset(s, judgement == j),
              aes(x = (xmin + xmax) / 2, y = y, label = Freq),
              colour = J_INK[[j]], fontface = "bold", size = TXT,
              family = BIST_FONT)) +
  annotate("text", x = -3, y = Y_BAR, label = DOMAIN_LABELS[names(Y_BAR)],
           hjust = 1, size = TXT, colour = BIST_BLACK, family = BIST_FONT) +
  annotate("text", x = -3, y = c(9.8, 3.7),
           label = c("Risk of bias", "Applicability concerns"), hjust = 1,
           fontface = "bold", size = TXT, colour = BIST_BLACK,
           family = BIST_FONT) +
  scale_fill_manual(values = J_FILL, breaks = JUDGEMENTS, labels = J_KEY,
                    name = NULL, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 100, 25),
                     labels = function(x) paste0(x, "%"),
                     expand = c(0, 0)) +
  coord_cartesian(xlim = c(-60, 100), ylim = c(0.45, 10.2), expand = FALSE,
                  clip = "off") +
  labs(title = "B. Judgements by domain",
       subtitle = paste0(AD_STYLE$label, " (", n_std, " studies)"),
       x = "Studies (numbers in bars are study counts)", y = NULL) +
  theme_bist() +
  theme(axis.text.y = element_blank(), axis.line.x = element_blank(),
        axis.title.x = element_text(hjust = 0.83, colour = BIST_BLACK),
        legend.position = "bottom", legend.justification = c(0.9, 0.5),
        legend.text = element_text(size = 10, colour = BIST_BLACK),
        legend.key.size = unit(10, "pt")) +
  annotate("segment", x = 0, xend = 100, y = 0.45, yend = 0.45,
           colour = BIST_BLACK, linewidth = 0.4)

# ---- Label style and composition (as Step 11) -------------------------------
label_theme <- theme(
  plot.title    = element_text(size = LABEL_SIZE, face = "bold",
                               colour = BIST_BLACK, hjust = 0,
                               margin = margin(b = 4)),
  plot.subtitle = element_text(colour = AD_STYLE$color, size = 11, hjust = 0,
                               margin = margin(b = 8)),
  plot.caption  = element_text(colour = BIST_GREY, size = 9, hjust = 0,
                               margin = margin(t = 8)),
  plot.title.position = "plot", plot.caption.position = "plot")

fig <- wrap_plots(p_a + label_theme, plot_spacer(), p_b + label_theme,
                  nrow = 1, widths = c(PANEL_W_A, GUTTER, PANEL_W_B))
design_w <- PANEL_W_A + GUTTER + PANEL_W_B
design_h <- PANEL_H

# ---- Save: TIFF at final size (uniform scaling) + vector PDF ----------------
base <- file.path(OUT_DIR, "Supplementary_Figure_S11_QUADAS2")
sc   <- FINAL_WIDTH / design_w
ragg::agg_tiff(paste0(base, ".tiff"), width = FINAL_WIDTH,
               height = design_h * sc, units = "in", res = RASTER_DPI,
               scaling = sc, compression = "lzw", background = "white")
print(fig)
invisible(grDevices::dev.off())
grDevices::cairo_pdf(paste0(base, ".pdf"), width = design_w, height = design_h)
print(fig)
invisible(grDevices::dev.off())
message(sprintf("  saved: %s.tiff  (%.2f x %.2f in at %d dpi; scale %.2f)",
                base, FINAL_WIDTH, design_h * sc, RASTER_DPI, sc))
