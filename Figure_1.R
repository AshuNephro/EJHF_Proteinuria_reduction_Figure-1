###############################################################################
# Figure 1: one-year change in proteinuria and hospitalization for heart failure
#
# Reproduces Figure 1 of the manuscript on change in proteinuria and heart
# failure (HF) hospitalization submitted to the European Journal of Heart Failure.
#
# Panels
#   A  Adjusted hazard ratio per halving of proteinuria
#   B  HF hospitalization by three categories of 1-year change in proteinuria
#   C  Exposure-response curve (restricted cubic spline)
#   D  Adjusted cumulative incidence of HF hospitalization by category
#   E  Robustness to measurement noise (regression to the mean)
#
# Usage: run from the repository folder. In RStudio, open Figure_1.Rproj and
# source this file; in a terminal, run
#   Rscript Figure_1.R
#
# Inputs (CSV files in the repository folder: summary results of the
# statistical models; no individual-level data)
#   fig1_estimates.csv          adjusted HRs: per-halving HF (A, E) and the
#                               three-category contrasts (B)
#   fig1_stats.csv              P for trend (B), P for nonlinearity (C)
#   three_category_results.csv  events, N, rates and unadjusted HRs (B)
#   hf_spline_curve_data.csv    spline vs no change: red_log2, HR, lo, hi (C)
#   panelD3_cif_curve_data.csv  standardized cumulative incidence (%) by three
#                               categories of change: years_from_landmark,
#                               HF_incidence_pct, category (D)
#   panelD3_cif_curve_CI.csv    cumulative incidence (%) with 95% CI by category,
#                               every 0.25 y: years_from_landmark, HF_incidence_pct,
#                               ci_low, ci_high, category (D: CI bars, table)
#   panelD3_cif_ci_table.csv    the same 5- and 10-year incidences as formatted
#                               text; used only to check the figure matches it (D)
#
#   Entered directly in this script (not in the CSV files): the all-cause death row in A
#   (HR, events, rate), HF events/N and rate in A, and the simulated pure-noise
#   HR in E.
#
# Outputs (output/)
#   Figure_1.pdf      vector, fonts embedded
#   Figure_1.tiff     line art, 1200 dpi, LZW compressed (only if make_tiff <- TRUE)
#   Figure_1.png      300 dpi preview
#   sessionInfo.txt   R and package versions used
#
# Figure specifications: sans-serif font (Arial); all text >= 8.5 pt at print
# size (180 mm wide; Arial cap height ~2.15 mm, journal minimum 2 mm); no
# red/green colour pairs; panel letters top-left.
#
# Packages: ggplot2 (>= 3.4), patchwork (>= 1.1), readr; ragg recommended for
# TIFF/PNG. Run in a UTF-8 session (the default on current R for Windows,
# macOS and Linux).
###############################################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(readr)
})
if (!isTRUE(l10n_info()[["UTF-8"]]))
  warning("R is not running in a UTF-8 locale; symbols such as \u2265 may not render.")

## ---- Settings ---------------------------------------------------------------
out_dir    <- "output"     # relative to the repository root
out_name   <- "Figure_1"
show_notes <- FALSE   # footnotes live in the figure legend; TRUE prints them in the figure

font     <- "Arial"   # journal: sans serif (Myriad Pro, Arial or Helvetica)
fig_w_mm <- 180       # print width; height is computed from the content
dpi_tiff <- 1200      # line art: 600 dpi minimum, 1200 dpi recommended
dpi_png  <- 300       # preview only
make_tiff <- FALSE    # TRUE also writes the 1200 dpi TIFF (large; needs ~1 GB free memory)

# Text sizes in points at print size (nothing below 8.5 pt)
pt <- list(title = 10.5, tag = 8.5, head = 8.5, body = 8.5,
           axis = 8.5, axis_title = 9, note = 8.5)
fs <- function(x) x / ggplot2::.pt   # points -> ggplot text size

lambda <- 0.55   # regression-dilution ratio used in panel E

# P for nonlinearity shown in panel C, as reported in the manuscript.
# fig1_stats.csv gives 0.25874 (0.259 when rounded); 0.258 is truncated.
p_nonlinearity <- "0.258"

## ---- Input files --------------------------------------------------------------
message("Reading data and building the figure ...")
if (!file.exists("fig1_estimates.csv"))
  stop("Run this script from the repository folder (open Figure_1.Rproj in RStudio, ",
       "or cd to the repository folder before running Rscript).")
fig1_estimates         <- read_csv("fig1_estimates.csv", show_col_types = FALSE)
fig1_stats             <- read_csv("fig1_stats.csv", show_col_types = FALSE)
three_category_results <- read_csv("three_category_results.csv", show_col_types = FALSE)
hf_spline_curve_data   <- read_csv("hf_spline_curve_data.csv", show_col_types = FALSE)
panelD3_cif_curve_data <- read_csv("panelD3_cif_curve_data.csv", show_col_types = FALSE)
panelD3_cif_curve_CI      <- read_csv("panelD3_cif_curve_CI.csv", show_col_types = FALSE)
panelD3_cif_ci_table      <- read_csv("panelD3_cif_ci_table.csv", show_col_types = FALSE)

# Vertical spacing (mm)
band_mm <- 6.5   # title band
axis_mm <- 5.5   # forest x-axis
line_mm <- 3.6   # one line of footnote text
gap_mm  <- if (show_notes) 2.5 else 4   # space between panel rows

# Colours: red/blue/grey (A, B), orange/sky blue/blue (D), blue/grey (E); no red/green pairs
col <- list(navy = "#12253A", cs = "#B02418", fg = "#2C5C8A", grey = "#7A7A7A",
            orange = "#D55E00", sky = "#56B4E9", blue = "#0072B2", dark = "#4D4D4D",
            band = "#F1F2F4", rule = "#BDBDBD", note = "#4A4A4A",
            ref = "#8C8C8C", grid = "#E6E6E6", ink = "#1A1A1A")

# Typographic characters (escaped so the script is encoding-safe)
ge <- "\u2265"; en <- "\u2013"; em <- "\u2014"; minus <- "\u2212"
lam <- "\u03bb"; approx <- "\u2248"

## ---- Helpers ----------------------------------------------------------------
fmt_ci <- function(est, lo, hi, d = 2)
  sprintf(paste0("%.", d, "f (%.", d, "f", en, "%.", d, "f)"), est, lo, hi)

# "0.82 (0.55-1.23)" -> data.frame(est, lo, hi); non-numeric entries give NA
parse_ci <- function(x) {
  m <- regmatches(x, regexec(
    "^\\s*([0-9.]+)\\s*\\(\\s*([0-9.]+)\\s*[-\u2013]\\s*([0-9.]+)\\s*\\)", x))
  v <- t(vapply(m, function(z) if (length(z) == 4) as.numeric(z[2:4]) else rep(NA_real_, 3),
                numeric(3)))
  data.frame(est = v[, 1], lo = v[, 2], hi = v[, 3])
}

# Per-row value of a style spec: a column name in `rows`, or a constant
pick <- function(spec, rows, default) {
  if (is.null(spec)) return(rep(default, nrow(rows)))
  if (length(spec) == 1 && spec %in% names(rows)) return(rows[[spec]])
  rep(spec, length.out = nrow(rows))
}

zero_margin <- theme(plot.margin = margin(0, 0, 0, 0))
no_margin   <- function(p) p + plot_annotation(theme = zero_margin)   # for patchworks
wrap0       <- function(p) wrap_elements(full = p) + zero_margin
spacer0     <- function() plot_spacer() + zero_margin

theme_block <- function()
  theme_void(base_family = font) + theme(plot.margin = margin(0, 0, 0, 0))

theme_plot <- function()
  theme_minimal(base_size = pt$axis, base_family = font) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = col$grid, linewidth = 0.35),
        axis.line  = element_line(colour = "grey30", linewidth = 0.4),
        axis.ticks = element_line(colour = "grey30", linewidth = 0.4),
        axis.ticks.length = unit(1.2, "mm"),
        axis.text  = element_text(size = pt$axis, colour = col$ink),
        axis.title = element_text(size = pt$axis_title, colour = "black"),
        axis.title.x = element_text(margin = margin(t = 2.5)),
        axis.title.y = element_text(margin = margin(r = 2.5)),
        legend.text  = element_text(size = pt$body, colour = col$ink),
        legend.title = element_blank(),
        plot.margin  = margin(3, 3, 1, 1, unit = "mm"))

# Dark title band with the panel letter top-left and an optional right-hand tag
header_band <- function(letter, title, tag = NULL, width_mm = fig_w_mm) {
  pad <- 2 / width_mm
  p <- ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = col$navy) +
    annotate("text", x = pad, y = 0.5, label = paste0(letter, "   ", title),
             hjust = 0, colour = "white", fontface = "bold",
             size = fs(pt$title), family = font)
  if (!is.null(tag))
    p <- p + annotate("text", x = 1 - pad, y = 0.5, label = tag, hjust = 1,
                      colour = "white", fontface = "italic",
                      size = fs(pt$tag), family = font)
  p + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_block()
}

# Footnote: returns the plot and its height in mm (0 when notes are hidden)
note_block <- function(txt, chars_per_line) {
  if (!show_notes) return(list(p = spacer0(), h = 0, hu = 0))
  lines <- strwrap(txt, chars_per_line)
  p <- ggplot() +
    annotate("text", x = 0.004, y = 1, label = paste(lines, collapse = "\n"),
             hjust = 0, vjust = 1, size = fs(pt$note), colour = col$note,
             family = font, lineheight = 1.0) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_block() + theme(plot.margin = margin(1.2, 0, 0, 0, unit = "mm"))
  # h = total height including the 1.2 mm top margin; hu = height to give patchwork
  h <- length(lines) * line_mm + 1.5
  list(p = p, h = h, hu = h - 1.2)
}

# Row shading and the rule under the column headers (rows sit at y = -1, -2, ...)
block_base <- function(rows) {
  bands <- rows[rows$shade, , drop = FALSE]
  p <- ggplot()
  if (nrow(bands))
    p <- p + geom_rect(data = bands, aes(xmin = -Inf, xmax = Inf,
                                         ymin = -y - 0.5, ymax = -y + 0.5),
                       fill = col$band, inherit.aes = FALSE)
  p + annotate("segment", x = -Inf, xend = Inf, y = -0.5, yend = -0.5,
               colour = col$rule, linewidth = 0.3)
}

# Text columns. Each spec: var, x (mm from block's left edge), hjust, header,
# optional face / colour (constant or a column of `rows`), dy (row units), pt
text_block <- function(rows, cols, width_mm, ylim, head_y) {
  p <- block_base(rows)
  for (cc in cols) {
    xx   <- cc$x / width_mm
    lab  <- rows[[cc$var]]
    keep <- !is.na(lab) & nzchar(lab)
    if (any(keep)) {
      d <- data.frame(x = xx,
                      y = -rows$y[keep] + (if (is.null(cc$dy)) 0 else cc$dy),
                      lab = lab[keep],
                      face = pick(cc$face, rows, "plain")[keep],
                      colr = pick(cc$colour, rows, col$ink)[keep])
      p <- p + geom_text(data = d, aes(x = x, y = y, label = lab,
                                       fontface = face, colour = colr),
                         hjust = cc$hjust, family = font,
                         size = fs(if (is.null(cc$pt)) pt$body else cc$pt))
    }
    if (!is.null(cc$header))
      p <- p + annotate("text", x = xx, y = head_y, label = cc$header,
                        hjust = cc$hjust, fontface = "bold", lineheight = 0.95,
                        size = fs(pt$head), family = font, colour = "black")
  }
  p + scale_colour_identity() +
    coord_cartesian(xlim = c(0, 1), ylim = ylim, expand = FALSE, clip = "off") +
    theme_block()
}

# Forest column on a log scale (drawn as log(HR) so shading can use -Inf/Inf)
forest_block <- function(rows, ylim, head_y, xlim, breaks, direction,
                         header = "Hazard ratio\n(log scale)") {
  n  <- max(rows$y)
  pe <- rows[!is.na(rows$est), , drop = FALSE]
  ci <- pe[!is.na(pe$lo), , drop = FALSE]
  p <- block_base(rows) +
    annotate("segment", x = 0, xend = 0, y = -n - 0.5, yend = -0.5,
             linetype = "22", colour = col$ref, linewidth = 0.45) +
    geom_segment(data = ci, aes(x = log(lo), xend = log(hi), y = -y, yend = -y,
                                colour = pcol), linewidth = 0.8) +
    geom_point(data = pe, aes(x = log(est), y = -y, colour = pcol, fill = pfill,
                              shape = pshape), size = 2.8, stroke = 0.9) +
    annotate("text", x = mean(log(xlim)), y = head_y, label = header,
             fontface = "bold", lineheight = 0.95, size = fs(pt$head),
             family = font, colour = "black")
  if (direction)
    p <- p +
      annotate("text", x = log(0.975), y = -n - 0.85, label = "Lower risk",
               hjust = 1, size = fs(pt$note), colour = col$note,
               fontface = "italic", family = font) +
      annotate("text", x = log(1.025), y = -n - 0.85, label = "Higher risk",
               hjust = 0, size = fs(pt$note), colour = col$note,
               fontface = "italic", family = font)
  p + scale_colour_identity() + scale_fill_identity() + scale_shape_identity() +
    scale_x_continuous(breaks = log(breaks), labels = sprintf("%.1f", breaks)) +
    coord_cartesian(xlim = log(xlim), ylim = ylim, expand = FALSE, clip = "off") +
    theme_block() +
    theme(axis.line.x  = element_line(colour = "grey30", linewidth = 0.4),
          axis.ticks.x = element_line(colour = "grey30", linewidth = 0.4),
          axis.ticks.length.x = unit(1.2, "mm"),
          axis.text.x  = element_text(size = pt$axis, colour = col$ink,
                                      margin = margin(t = 1.5), family = font))
}

# Table | forest | table, with title band above and footnote below.
# Same block widths in A, B and E so the three forest plots line up.
blocks_mm <- c(left = 89, forest = 44, right = 47)

forest_panel <- function(letter, title, tag, rows, left, right, xlim, breaks,
                         note, row_mm = 5, head_units = 1, direction = FALSE) {
  n      <- max(rows$y)
  bottom <- if (direction) 1.2 else 0.5
  ylim   <- c(-n - bottom, head_units)
  head_y <- (head_units - 0.5) / 2
  body <- text_block(rows, left, blocks_mm[["left"]], ylim, head_y) +
    forest_block(rows, ylim, head_y, xlim, breaks, direction) +
    text_block(rows, right, blocks_mm[["right"]], ylim, head_y) +
    plot_layout(widths = blocks_mm)
  nb     <- note_block(note, 128)
  body_h <- (n + bottom + head_units) * row_mm + axis_mm
  p <- no_margin(header_band(letter, title, tag) / body / nb$p +
    plot_layout(heights = unit(c(band_mm, 1, nb$hu), c("mm", "null", "mm"))))
  list(p = p, h = band_mm + body_h + nb$h)
}

## ---- Model output ------------------------------------------------------------
est  <- as.data.frame(fig1_estimates)
stat <- setNames(fig1_stats$value, fig1_stats$key)

# One row of fig1_estimates.csv, matched on model + term (+ label when needed)
get_est <- function(model, term, label = NULL) {
  r <- est[est$model == model & est$term == term &
             (if (is.null(label)) TRUE else est$label == label), ]
  if (nrow(r) != 1) stop("fig1_estimates.csv: expected 1 row for ", model, " / ", term)
  list(est = r$hr, lo = r$lo, hi = r$hi, p = r$p)
}
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

if (abs(as.numeric(p_nonlinearity) - stat[["nonlinearity_p"]]) >= 0.001)
  warning("p_nonlinearity (", p_nonlinearity, ") does not match fig1_stats.csv (",
          signif(stat[["nonlinearity_p"]], 5), ")")

hf_cs <- get_est("Cause-specific", "red", "HF hospitalisation")   # per halving
hf_fg <- get_est("Fine-Gray",      "red", "HF hospitalisation")

## ---- Panel A: HR per halving of proteinuria ---------------------------------
# HF rows from the model output; all-cause death (Cox), events and rates as in
# entered directly here (not in the CSV files)
death <- list(est = 0.88, lo = 0.82, hi = 0.95)
A <- data.frame(
  y      = 1:3,
  label  = c(paste0("HF hospitalization ", em, " Cause-specific"),
             paste0("HF hospitalization ", em, " Fine", en, "Gray"),
             paste0("All-cause death ", em, " Cox")),
  events = c("184 / 1559", "184 / 1559", "467 / 1559"),
  est    = c(hf_cs$est, hf_fg$est, death$est),
  lo     = c(hf_cs$lo,  hf_fg$lo,  death$lo),
  hi     = c(hf_cs$hi,  hf_fg$hi,  death$hi),
  rate   = c("11.2", "11.2", "25.6"),
  pcol   = c(col$cs, col$fg, col$grey),
  tcol   = c(col$cs, col$ink, col$ink),
  tface  = c("bold", "plain", "plain"),
  shade  = c(FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE)
A$pfill  <- A$pcol
A$pshape <- 23
A$hr     <- fmt_ci(A$est, A$lo, A$hi)

pA <- forest_panel(
  "A", "Adjusted Hazard Ratio per Halving of Proteinuria", "Stratified by clinical site",
  rows = A,
  left = list(
    list(var = "label",  x = 2,  hjust = 0,   header = "Outcome / model",
         face = "tface", colour = "tcol"),
    list(var = "events", x = 74, hjust = 0.5, header = "Events / N",
         face = "tface", colour = "tcol")),
  right = list(
    list(var = "hr",   x = 15, hjust = 0.5, header = "HR (95% CI)",
         face = "tface", colour = "tcol"),
    list(var = "rate", x = 39, hjust = 0.5, header = "Events/\n1000 PY",
         face = "tface", colour = "tcol")),
  xlim = c(0.68, 1.15), breaks = c(0.7, 0.8, 0.9, 1.0, 1.1),
  note = paste0("HR per halving of proteinuria, adjusted for baseline log2 proteinuria, ",
                "baseline eGFR, age, ",
                "sex, race, BMI, SBP, smoking, lipids, diabetes, medications, haemoglobin, ",
                "serum albumin and CVD history. Fine", en, "Gray: death as competing event; ",
                "all-cause death: Cox."))

## ---- Panel B: three categories of 1-year change ------------------------------
tc <- as.data.frame(three_category_results)
tc$label <- gsub(">=", ge, tc$category, fixed = TRUE)
rate  <- parse_ci(tc$rate_per_1000py)
unadj <- parse_ci(tc$hr_unadjusted)
is_ref <- grepl("reference", tc$hr_adj_cause_specific, ignore.case = TRUE)
# Adjusted HRs and P-values come from the model output (term = "cat3<category>")

b_row <- function(y, cat = "", model = "", events = "", rate = "", hr = "", p = "",
                  est = NA, lo = NA, hi = NA, pcol = col$grey, pfill = col$grey,
                  pshape = 23, tcol = col$ink, tface = "plain", shade = FALSE)
  data.frame(y, cat, model, events, rate, hr, p, est, lo, hi, pcol, pfill, pshape,
             tcol, tface, shade, stringsAsFactors = FALSE)

B <- list(); y <- 0
for (i in seq_len(nrow(tc))) {
  shade_i <- i %% 2 == 0   # shade alternate categories
  y <- y + 1
  B[[length(B) + 1]] <- b_row(
    y, cat = tc$label[i],
    events = sprintf("%s / %s", tc$events[i], tc$n[i]),
    rate   = fmt_ci(rate$est[i], rate$lo[i], rate$hi[i], d = 1),
    hr     = if (is_ref[i]) "1.00 (reference)" else "",
    est    = if (is_ref[i]) 1 else NA,
    pcol = "grey25", pfill = "white", tface = "bold", shade = shade_i)
  if (is_ref[i]) next
  cs_i <- get_est("Cause-specific", paste0("cat3", tc$category[i]))
  fg_i <- get_est("Fine-Gray",      paste0("cat3", tc$category[i]))
  models <- list(
    list("Unadjusted",                         unadj[i, ], "",
         col$grey, col$ink, "plain"),
    list("Adjusted, cause-specific",           cs_i, fmt_p(cs_i$p),
         col$cs,   col$cs,  "bold"),
    list(paste0("Adjusted, Fine", en, "Gray"), fg_i, fmt_p(fg_i$p),
         col$fg,   col$ink, "plain"))
  for (m in models) {
    y <- y + 1
    B[[length(B) + 1]] <- b_row(
      y, model = m[[1]], hr = fmt_ci(m[[2]]$est, m[[2]]$lo, m[[2]]$hi), p = m[[3]],
      est = m[[2]]$est, lo = m[[2]]$lo, hi = m[[2]]$hi,
      pcol = m[[4]], pfill = m[[4]], tcol = m[[5]], tface = m[[6]], shade = shade_i)
  }
}
B <- do.call(rbind, B)

pB <- forest_panel(
  "B", "HF Hospitalization by Category of Proteinuria Change", "Reference: increase",
  rows = B,
  left = list(
    list(var = "cat",    x = 2,  hjust = 0,   header = "Category / model", face = "bold"),
    list(var = "model",  x = 6,  hjust = 0,   face = "tface", colour = "tcol"),
    list(var = "events", x = 55, hjust = 0.5, header = "Events / N"),
    list(var = "rate",   x = 77, hjust = 0.5, header = "Rate/1000 PY\n(95% CI)")),
  right = list(
    list(var = "hr", x = 15, hjust = 0.5, header = "HR (95% CI)",
         face = "tface", colour = "tcol"),
    list(var = "p",  x = 39, hjust = 0.5, header = "P-value",
         face = "tface", colour = "tcol")),
  xlim = c(0.35, 1.55), breaks = c(0.5, 0.7, 1.0, 1.4),
  note = paste0("Change from baseline (visit 3) to year 1 (visit 5); P for trend = ",
                fmt_p(stat[["trend_p"]]), ". Rate = HF events per ",
                "1000 person-years; median follow-up 12.2", en, "12.8 years. Adjusted models ",
                "as in panel A, stratified by site; Fine", en, "Gray treats death as a ",
                "competing event."))

## ---- Panel C: exposure-response spline -------------------------------------
cd_rel  <- c(C = 1.1, gap = 0.03, D = 0.93)      # C wider: spline axis needs room
C_mm    <- fig_w_mm * cd_rel[["C"]] / sum(cd_rel)
D_mm    <- fig_w_mm * cd_rel[["D"]] / sum(cd_rel)
# Spline HR vs no change (CI anchored at 0); red_log2 = halvings of proteinuria
sp <- with(hf_spline_curve_data,
           data.frame(halvings = red_log2, hr = HR, lower = lo, upper = hi))
brk_pct <- c(300, 100, 0, -30, -75)
brk_lab <- c("+300%", "+100%\n(increase)", "0%",
             paste0(minus, "30%"), paste0(minus, "75%\n(reduction)"))

pC_plot <- ggplot(sp, aes(x = halvings)) +
  geom_hline(yintercept = 1, linetype = "22", colour = col$ref, linewidth = 0.45) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = col$fg, alpha = 0.20) +
  geom_line(aes(y = hr), colour = col$fg, linewidth = 1.1) +
  annotate("text", x = 0.75, y = 2.6, parse = TRUE, hjust = 0.5,
           label = paste0("italic(P)*' for nonlinearity = ", p_nonlinearity, "'"),
           size = fs(pt$body), family = font, colour = col$ink) +
  scale_x_continuous(breaks = -log2(1 + brk_pct / 100), labels = brk_lab) +
  scale_y_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 3),
                labels = c("0.50", "0.75", "1.00", "1.50", "2.00", "3.00")) +
  coord_cartesian(xlim = range(c(sp$halvings, -log2(1 + brk_pct / 100))),
                  ylim = c(0.45, 3.2)) +
  labs(x = "Change in proteinuria, baseline to 1 year",
       y = "Hazard ratio (log scale)") +
  theme_plot() + theme(plot.margin = margin(3, 6, 1, 1, unit = "mm"))

nC <- note_block(paste0("Restricted cubic spline; multivariable-adjusted HF ",
                        "cause-specific hazard vs no change (reference)."), 66)

## ---- Panel D: adjusted cumulative incidence ----------------------------------
# Standardized CIF (%) by the same three categories as panel B
d3_levels <- c("Increase (reference)", "Reduction <30%", "Reduction >=30%")
d3_labels <- c("Increase (reference)", "Reduction <30%", paste0("Reduction ", ge, "30%"))
cif <- with(panelD3_cif_curve_data,
            data.frame(years = years_from_landmark, cuminc_pct = HF_incidence_pct,
                       group = factor(category, levels = d3_levels, labels = d3_labels)))
if (anyNA(cif$group)) stop("panelD3_cif_curve_data.csv: unexpected category label")

# Adjusted cumulative incidence (95% CI) at 5 and 10 years
at_time <- function(df, tt) df[abs(df$years_from_landmark - tt) < 1e-6, ]
ci <- do.call(rbind, lapply(c(5, 10), function(tt) {
  r <- at_time(as.data.frame(panelD3_cif_curve_CI), tt)
  r <- r[match(d3_levels, r$category), ]
  data.frame(time = tt, category = d3_levels,
             risk_pct = r$HF_incidence_pct, risk_lo_pct = r$ci_low, risk_hi_pct = r$ci_high)
}))
if (anyNA(ci[, c("risk_pct", "risk_lo_pct", "risk_hi_pct")]))
  stop("Panel D: 5- or 10-year rows missing from panelD3_cif_curve_CI.csv (check times and labels)")
ci$group <- factor(ci$category, levels = d3_levels, labels = d3_labels)

# Checks: CI file reproduces the curve file, and both match the formatted table
for (i in seq_len(nrow(ci))) {
  d   <- cif[cif$group == ci$group[i], ]
  gap <- abs(d$cuminc_pct[which.min(abs(d$years - ci$time[i]))] - ci$risk_pct[i])
  if (gap > 0.01) warning(sprintf("Panel D: %s at %g y differs between curve files by %.2f",
                                  ci$category[i], ci$time[i], gap))
}
nums <- function(x) as.numeric(regmatches(x, gregexpr("-?[0-9]+\\.?[0-9]*", x))[[1]])
tab_chk <- as.data.frame(panelD3_cif_ci_table)
for (i in seq_len(nrow(ci))) {
  tr  <- tab_chk[tab_chk$Category == ci$category[i], ]
  ok  <- isTRUE(all.equal(nums(tr[[paste0("CIF_", ci$time[i], "y")]]),
                          round(c(ci$risk_pct[i], ci$risk_lo_pct[i], ci$risk_hi_pct[i]), 1)))
  if (!ok) warning("Panel D: figure values differ from panelD3_cif_ci_table.csv for ",
                   ci$category[i], " at ", ci$time[i], " y")
}

ci$x    <- ci$time + c(-0.22, 0, 0.22)[as.integer(ci$group)]   # side by side at 5 and 10 y
ci_bars <- ci
y_top   <- max(10.2, ci$risk_hi_pct + 0.4)

legend_inside <- if (utils::packageVersion("ggplot2") >= "3.5.0") {
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98))
} else {
  theme(legend.position = c(0.02, 0.98))
}

# CIF changes only at event times, so it is drawn as a step function
pD_plot <- ggplot(cif, aes(years, cuminc_pct, colour = group)) +
  geom_step(linewidth = 1.0, direction = "hv") +
  geom_errorbar(data = ci_bars, aes(x = x, ymin = risk_lo_pct, ymax = risk_hi_pct, colour = group),
                inherit.aes = FALSE, width = 0.2, linewidth = 0.55, show.legend = FALSE) +
  geom_point(data = ci, aes(x = x, y = risk_pct, colour = group), inherit.aes = FALSE,
             size = 1.7, show.legend = FALSE) +
  scale_colour_manual(values = c(col$orange, col$sky, col$blue),
                      labels = c("Increase", d3_labels[2:3])) +   # short: keeps legend clear of curves
  scale_x_continuous(breaks = seq(0, 10, 2)) +
  scale_y_continuous(breaks = seq(0, 20, 2.5), labels = function(x) sprintf("%.1f", x)) +
  coord_cartesian(xlim = c(0, 10.25), ylim = c(0, y_top)) +
  labs(x = "Years from 1-year landmark", y = "Adjusted incidence (%)") +
  theme_plot() + legend_inside +
  theme(legend.justification = c(0, 1), legend.key.width = unit(5, "mm"),
        legend.key.height = unit(3.6, "mm"),
        legend.background = element_rect(fill = "white", colour = NA),
        legend.margin = margin(1, 2, 1, 1))

# Table: adjusted cumulative incidence % (95% CI) at 5 and 10 years
fmt1 <- function(x) sprintf("%.1f", x)
cell_risk <- function(r) paste0(fmt1(r$risk_pct), " (", fmt1(r$risk_lo_pct), en,
                                fmt1(r$risk_hi_pct), ")")
get_ci <- function(k, tt) ci[ci$category == d3_levels[k] & ci$time == tt, ]

tab <- data.frame(y = 3:1, label = d3_labels, x = 1.5 / D_mm, stringsAsFactors = FALSE)
for (tt in c(5, 10))
  tab[[paste0("v", tt)]] <- sapply(1:3, function(k) cell_risk(get_ci(k, tt)))
col_x <- c(44, 69) / D_mm
cells <- data.frame(x = rep(col_x, each = 3), y = rep(tab$y, 2), lab = c(tab$v5, tab$v10))
table_mm <- 21

pD_table <- ggplot() +
  annotate("rect", xmin = 0, xmax = 1, ymin = 3.5, ymax = 5.3, fill = col$navy) +
  annotate("rect", xmin = 0, xmax = 1, ymin = 1.5, ymax = 2.5, fill = col$band) +
  annotate("text", x = 1.5 / D_mm, y = 4.4, label = "Category", hjust = 0,
           colour = "white", fontface = "bold", size = fs(pt$head), family = font) +
  annotate("text", x = col_x, y = 4.4, label = c("5 years\n% (95% CI)", "10 years\n% (95% CI)"),
           colour = "white", fontface = "bold", lineheight = 0.92,
           size = fs(pt$head), family = font) +
  geom_text(data = tab, aes(x = x, y = y, label = label), fontface = "bold", hjust = 0,
            size = fs(pt$body), family = font, colour = col$ink) +
  geom_text(data = cells, aes(x = x, y = y, label = lab),
            size = fs(pt$body), family = font, colour = col$ink) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.5, 5.3), expand = FALSE) +
  theme_block()

nD <- note_block(paste0("Landmark design; cause-specific Cox models standardized over the ",
                        "cohort covariates. Bars, 95% CI at 5 and 10 years."), 56)

# Row height: the spline plot gets ~64 mm; D's plot gets what its table leaves
row_CD_mm <- band_mm + 64 + max(nC$h, nD$h)
pC <- no_margin(
  header_band("C", paste0("Exposure", en, "Response: HF Hospitalization"), width_mm = C_mm) /
    wrap0(pC_plot) / nC$p +
    plot_layout(heights = unit(c(band_mm, 1, nC$hu), c("mm", "null", "mm"))))
pD <- no_margin(
  header_band("D", "Cumulative HF Hospitalization", width_mm = D_mm) /
    wrap0(pD_plot) / pD_table / nD$p +
    plot_layout(heights = unit(c(band_mm, 1, table_mm, nD$hu),
                               c("mm", "null", "mm", "mm"))))

## ---- Panel E: robustness to measurement noise --------------------------------
E <- data.frame(
  y     = 1:3,
  label = c("Observed association", "Corrected for regression dilution",
            paste0("Simulated pure noise (CV ", approx, " 40%)")),
  sub   = c("Per halving of UPCR, baseline to year 1",
            paste0("Measurement-error corrected (", lam, " = ", lambda, ")"),
            "Negative control, per halving"),
  # observed = model output; corrected = log HR and limits divided by lambda
  # (ignores uncertainty in lambda); pure noise entered directly here
  est = c(hf_cs$est, exp(log(hf_cs$est) / lambda), 1.00),
  lo  = c(hf_cs$lo,  exp(log(hf_cs$lo)  / lambda), 0.83),
  hi  = c(hf_cs$hi,  exp(log(hf_cs$hi)  / lambda), 1.24),
  pcol   = c(col$blue, col$blue, col$dark),
  pshape = c(23, 23, 22),
  pfill  = "white",
  shade  = c(FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE)
E$hr <- fmt_ci(E$est, E$lo, E$hi)

pE <- forest_panel(
  "E", "Robustness to Measurement Noise (Regression to the Mean)",
  "Outcome: HF hospitalization",
  rows = E,
  left = list(
    list(var = "label", x = 2, hjust = 0, header = "Exposure definition",
         face = "bold", dy = 0.22),
    list(var = "sub",   x = 2, hjust = 0, colour = col$note, dy = -0.24)),
  right = list(
    list(var = "hr", x = 15, hjust = 0.5, header = "HR (95% CI)",
         face = "bold", colour = "pcol")),
  xlim = c(0.55, 1.35), breaks = c(0.6, 0.8, 1.0, 1.3),
  row_mm = 7, head_units = 0.55, direction = TRUE,
  note = paste0("All estimates per halving of UPCR (1-year change, baseline [visit 3] to year 1 ",
                "[visit 5]), log2 scale. Correcting for measurement error strengthens the ",
                "association, whereas a spurious change generated from pure noise yields a null HR ",
                em, " the effect exceeds what regression to the mean can produce."))

## ---- Assemble ---------------------------------------------------------------
row_CD <- no_margin((wrap0(pC) | spacer0() | wrap0(pD)) +
  plot_layout(widths = unname(cd_rel)))

heights  <- c(pA$h, gap_mm, pB$h, gap_mm, row_CD_mm, gap_mm, pE$h, 2)   # 2 mm bottom margin
fig_h_mm <- sum(heights)

fig <- no_margin(wrap0(pA$p) / spacer0() /
  wrap0(pB$p) / spacer0() /
  wrap0(row_CD) / spacer0() /
  wrap0(pE$p) / spacer0() +
  plot_layout(heights = unit(heights, "mm")))

## ---- Export -----------------------------------------------------------------
# Files are written one at a time with a message first, so if R stops you can
# see which step it was: PNG (small), then PDF, then the optional large TIFF.
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
f    <- function(ext) file.path(out_dir, paste0(out_name, ".", ext))
w_in <- fig_w_mm / 25.4
h_in <- fig_h_mm / 25.4
use_ragg <- requireNamespace("ragg", quietly = TRUE)

message("Writing ", f("png"), " ...")
if (use_ragg) {
  ggsave(f("png"), fig, width = w_in, height = h_in, units = "in", dpi = dpi_png,
         device = ragg::agg_png, bg = "white")
} else {
  ggsave(f("png"), fig, width = w_in, height = h_in, units = "in", dpi = dpi_png,
         bg = "white")
}

# Record the R and package versions used, for reviewers and the code repository
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

# Vector PDF. On macOS the Quartz device writes it natively (Cairo-based
# cairo_pdf can crash RStudio on macOS); elsewhere cairo_pdf is used. Both embed
# the fonts and handle symbols such as >= and the en dash.
pdf_engine <- "auto"   # "auto", "quartz" (macOS), "cairo" or "base" (no special symbols)
if (pdf_engine == "auto")
  pdf_engine <- if (Sys.info()[["sysname"]] == "Darwin") "quartz" else
    if (capabilities("cairo")) "cairo" else "base"
pdf_device <- switch(pdf_engine,
  quartz = function(filename, width, height, bg = "white", ...)
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height, bg = bg),
  cairo  = grDevices::cairo_pdf,
  base   = grDevices::pdf)
message("Writing ", f("pdf"), " (", pdf_engine, ") ...")
ggsave(f("pdf"), fig, width = w_in, height = h_in, units = "in", device = pdf_device, bg = "white")

if (make_tiff) {
  message("Writing ", f("tiff"), " at ", dpi_tiff, " dpi (large; may take a minute) ...")
  if (use_ragg) {
    ggsave(f("tiff"), fig, width = w_in, height = h_in, units = "in", dpi = dpi_tiff,
           device = ragg::agg_tiff, compression = "lzw", bg = "white")
  } else {
    ggsave(f("tiff"), fig, width = w_in, height = h_in, units = "in", dpi = dpi_tiff,
           compression = "lzw", bg = "white")
  }
}

message(sprintf("Done: files written to %s (figure %.0f x %.0f mm)", out_dir, fig_w_mm, fig_h_mm))
