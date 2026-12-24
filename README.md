# Climate Projections for Nairobi to 2100 (CORDEX-Africa)

[![CI](https://github.com/Eli-M-tech/nairobi-cordex-climate-projection/actions/workflows/ci.yml/badge.svg)](https://github.com/Eli-M-tech/nairobi-cordex-climate-projection/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
![R 4.3](https://img.shields.io/badge/R-4.3-276DC3.svg)

How could rainfall, heat, extremes and drought change in Nairobi by 2100? This R pipeline compares two CORDEX-Africa regional climate models with the weather station at Jomo Kenyatta International Airport (JKIA), corrects their bias, and derives trends, design rainfall and drought indices for 1951–2100 under RCP8.5.

![Annual mean temperature and trends for both models](docs/figures/05_annual_tas_window_trends.png)

## Key results

Change for 2070–2100 against 1976–2005:

| | RCA4 | REMO2009 |
|---|---|---|
| Mean temperature | +4.1 °C | +3.8 °C |
| Annual rainfall | +29 % | +48 % |
| 100-year daily rainfall (raw model ratio) | × 1.7 | × 2.9 |
| Days above 30 °C per year (bias-corrected) | 7 → 148 | 9 → 134 |

Limitations:

- **Rainfall bias is large.** REMO2009 simulates half the observed annual rainfall (−50 %); RCA4 is close on average (+6 %) but overestimates October–December by 44 %.
- **Bias correction helps temperature more than rainfall.** In years not used for calibration, the temperature error falls from 0.6–0.8 °C to about 0.3 °C. The rainfall error falls for REMO2009 (−44 % to +28 %) but grows for RCA4 (+20 % to +27 %).
- **Observations are sparse.** JKIA has 30 complete rainfall years between 1959 and 1997, so extreme return levels carry wide uncertainty.
- **The spread is underestimated.** Both models share one driving model (MPI-ESM-LR), one run and one scenario.

## Quick start

The daily series for the JKIA grid cell are included, so the 420 MB of NetCDF files are not needed. On Ubuntu 24.04:

```bash
sudo apt-get install r-base-core r-cran-testthat r-cran-openxlsx
git clone https://github.com/Eli-M-tech/nairobi-cordex-climate-projection.git
cd nairobi-cordex-climate-projection
Rscript run_all.R                 # about one minute; writes to output/
Rscript tests/check_results.R     # compares output/ with results/tables/
Rscript tests/testthat.R          # unit tests
```

On other systems, install R and run `install.packages(c("testthat", "openxlsx"))`. The analysis itself uses base R only; openxlsx is needed for the optional Excel export.

### Starting from the NetCDF files

This needs a free [Copernicus CDS](https://cds.climate.copernicus.eu/how-to-api) account and the R packages `ncdf4` and `PCICt` (`r-cran-ncdf4` and `r-cran-pcict` on Ubuntu).

```bash
pip install -r requirements.txt
python scripts/01_download_cordex_cds.py --dry-run    # list the 16 files
python scripts/01_download_cordex_cds.py
Rscript run_all.R                                     # now includes step 02
```

`CORDEX_RAW` and `CORDEX_OUTPUT` change the NetCDF and output folders.

## Methods

| Step | Script | Purpose |
|---|---|---|
| 01 | `01_download_cordex_cds.py` | Download RCA4 and REMO2009, AFR-44, historical and RCP8.5 |
| 02 | `02_extract_cordex.R` | Extract the grid cell nearest to JKIA |
| 03 | `03_prepare_observations.R` | Check the station record and apply WMO completeness rules |
| 04 | `04_validate_and_biascorrect.R` | Validate the models; quantile delta mapping |
| 05 | `05_means_trends.R` | Window means, Sen slopes and Mann-Kendall tests |
| 06 | `06_extremes_idf.R` | Annual maxima, GEV fits, return levels and IDF curves |
| 07 | `07_drought.R` | Low-rainfall minima, deficits, SPI and SPEI |
| 08 | `08_additional_outputs.R` | Additional tables and figures |
| 09 | `09_export_workbook.R` | All tables in one Excel workbook |

Site, periods and thresholds are set in `config.R`.

![Annual cycle of rainfall and temperature, models and observations](docs/figures/04_annual_cycle.png)

## Repository structure

```text
├── run_all.R, config.R
├── R/                   functions: NetCDF reading, quality control, statistics
├── scripts/             pipeline steps 01 to 09
├── data/
│   ├── obs/             JKIA station record
│   ├── processed/       daily model series at JKIA, 1951–2100
│   └── raw/             NetCDF files (not in git)
├── results/tables/      published tables, used as the reference in the tests
├── docs/figures/
└── tests/
```

## Data

- Station: GHCN-Daily, station KE000063740 (NOAA NCEI).
- Models: CORDEX-Africa AFR-44, SMHI-RCA4 and MPI-CSC-REMO2009 driven by MPI-M-MPI-ESM-LR (r1i1p1), from the Copernicus Climate Data Store.

The MIT licence covers the code. The data keep the terms of their providers.
