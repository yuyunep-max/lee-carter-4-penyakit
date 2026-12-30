# Cause-specific mortality projection in West Kalimantan (Poisson log-bilinear Lee-Carter)

Code of Pratiwi, Rahmawati, and Febrisutisyanto, "Cause-Specific Mortality Projection in West Kalimantan Using a Poisson Log-Bilinear Lee-Carter Model".

## Contents
- `poisson_lc_4penyakit_revisi.R`  the complete analysis (base R only, no extra packages).
- `data_simulated.csv`  SIMULATED data with the same structure as the BPJS Kesehatan extract (columns `Penyebab`, `JK`, `Umur`, `Tahun`, `Jumlah_Kematian_D`, `Populasi_E`). Deaths were drawn from a Poisson distribution around the fitted values of the model, so they have the right size and age pattern but are NOT real counts. The exposure column is the one used in the paper.
- `results_main_analysis/`  aggregated output tables of the analysis on the real BPJS Kesehatan data (parameters, kappa_t, projections, validation, interval coverage, exposure checks).
- `LICENSE`  MIT License.

## Requirements
- R version 4.0 or later (tested with R 4.6.0).
- No additional packages are needed. The optional package `readxl` is used only if an Excel file of the original data is present, which is not the case in this repository.
- PNG output works with the standard R graphics devices (`png()`, with Cairo or X11).

## How to run the R script with the simulated dataset
1. Download or clone the repository and keep `poisson_lc_4penyakit_revisi.R` and `data_simulated.csv` in the same folder.
2. Open a terminal in that folder (or, in R or RStudio, set the working directory to it with `setwd("path/to/folder")`).
3. Run the script, from the terminal with

   ```
   Rscript poisson_lc_4penyakit_revisi.R
   ```

   or from an R session with

   ```r
   source("poisson_lc_4penyakit_revisi.R")
   ```

4. The script reads `data_simulated.csv`, fits the eight models (four causes, males and females), runs the validation, the simulations and the sensitivity analyses, and writes all tables and figures to the new folder `hasil_R/`. The messages printed in the console show the progress, and the last message reads `Grafik disimpan di hasil_R/` when the run is complete.

The default settings (20,000 simulations, 1,000 bootstrap refits, 4,000 simulations for the interval coverage) take about 3 minutes on an ordinary computer.

### Quick test
To check that everything works in a much shorter time (a few minutes at most), reduce the number of simulations before running the script.

```r
N_SIM <- 400; N_BOOT <- 50; N_SIM_COV <- 80
source("poisson_lc_4penyakit_revisi.R")
```

The script keeps these values because it only sets the defaults when the objects do not exist. With the reduced settings the simulation intervals are less stable, but all files and figures are produced.

### Expected output
After the run, `hasil_R/` contains the CSV tables listed below and the four figures of the article (`fig1_kematian_penyebab.png`, `fig2_residual.png`, `fig3_kappa_forecast.png`, `fig4_scenarios.png`). The file names are in Indonesian.

The simulated deaths differ from the real counts, so the numbers obtained from `data_simulated.csv` reproduce the workflow and the structure of the results but NOT the numbers reported in the paper. For the paper's numbers, see the tables in `results_main_analysis/`. To reproduce the paper, replace `data_simulated.csv` by the BPJS Kesehatan extract with the same columns, which is available from the authors on request subject to BPJS Kesehatan permission.

## Key output files
| File | Content |
|---|---|
| `parameter.csv` | alpha_x, beta_x, drift, sigma, dispersion ratio per combination |
| `kappa.csv` | estimated kappa_t (2016-2025) |
| `skenario_total.csv` | projections of total recorded deaths 2026-2030 for the base, RWD, and return scenarios |
| `validasi_tabel4.csv` | out-of-sample validation (MAPE, sMAPE, MASE, MAE, RMSE) |
| `simulasi_sumber_ketidakpastian.csv` | intervals when one source of uncertainty is added at a time to the baseline |
| `cakupan_interval.csv` | empirical coverage of the 95% intervals |
| `koreksi_eksposur.csv` | check of the male 16-60 exposure correction (divisors 1, 2, 2.66, 3.5 and zero weight) |
| `sensitivitas_2030.csv` | sensitivity analyses |
| `kewajaran.csv` | recorded deaths against national benchmarks |
| `fig1`-`fig4` | figures of the article |

## Notes
- Scenario labels: base = random walk without drift, RWD = random walk with drift (sensitivity), return = kappa_t returns to the 2016-2019 mean by 2030 (illustrative).
- The model describes recorded BPJS Kesehatan deaths, not total mortality.
- Comments inside the script are in Indonesian.

## License
Code released under the MIT License. The simulated data carry no restriction.
