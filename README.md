# Figure 1: change in proteinuria and heart failure hospitalization

R code and summary data that reproduce Figure 1 of our manuscript on one-year
change in proteinuria and hospitalization for heart failure (HF), submitted to
the *European Journal of Heart Failure*.

![Figure 1](Figure_1.png)

Figure 1 is drawn programmatically in R from the output of the statistical
models. Every marker, curve and number in the figure is read from the CSV files
in this repository (or, for the few values listed below, entered in the
script); nothing is drawn by hand or by an image-generation tool.

## Reproduce the figure

1. Download this repository (**Code → Download ZIP**, then unzip) or clone it.
2. Install the R packages once:

   ```r
   install.packages(c("ggplot2", "patchwork", "readr", "ragg"))
   ```

3. Run the script from the repository folder:
   - **RStudio:** open `Figure_1.Rproj`, then open `Figure_1.R` and click **Source**.
   - **Terminal:** `Rscript Figure_1.R`

The script creates an `output` folder containing:

| File | Description |
|---|---|
| `Figure_1.pdf` | Vector figure, fonts embedded |
| `Figure_1.tiff` | 1200 dpi raster for journal submission (only if `make_tiff <- TRUE` at the top of `Figure_1.R`) |
| `Figure_1.png` | 300 dpi preview (the image above is a copy of this file) |
| `sessionInfo.txt` | R and package versions used |

## Files

| File | Content | Panel |
|---|---|---|
| `Figure_1.R` | Plotting script | All |
| `Figure_1.Rproj` | RStudio project (sets the working folder) | |
| `fig1_estimates.csv` | Adjusted hazard ratios (cause-specific Cox and Fine–Gray) | A, B, E |
| `fig1_stats.csv` | P for trend, P for nonlinearity | B, C |
| `three_category_results.csv` | Events, N, event rates and unadjusted HRs by category | B |
| `hf_spline_curve_data.csv` | Restricted cubic spline HR (95% CI) vs no change | C |
| `panelD3_cif_curve_data.csv` | Standardized cumulative incidence curves by category | D |
| `panelD3_cif_curve_CI.csv` | Cumulative incidence with 95% CI | D |
| `panelD3_cif_ci_table.csv` | 5- and 10-year results as formatted text (used as a check) | D |

The CSV files contain summary results of the statistical models only; no
individual-level data. Entered directly in `Figure_1.R`: the all-cause death row
in panel A (HR, events, rate), the HF events/N and rate in panel A, and the
simulated pure-noise estimate in panel E.

## Built-in checks

The script stops or warns if the inputs disagree: a 5- or 10-year cumulative
incidence that differs between the curve files or from the formatted table, a
P for nonlinearity that differs from the model output, or an unexpected
category label.

## AI assistance

The plotting code was written with the help of an AI assistant (Claude,
Anthropic). The authors performed all statistical analyses, checked every value
shown in the figure against the analysis output, and take full responsibility
for its content.
