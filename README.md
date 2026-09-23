# GRACE Downscaling and Hydro-Causal Modeling Pipeline

An end-to-end computational framework in MATLAB and Python designed for spatial downscaling of GRACE/GRACE-FO Total Water Storage Anomalies (TWSA), vertical signal separation into Groundwater Storage (GWS) and Groundwater Level (GWL), and advanced hydro-causal modeling (Liang-Kleeman Information Flow, Transfer Function Noise modeling, 3D Inverted Gaussian Depletion Funnel mapping, and in-situ ground-truth validation with CGWB station wells).

**Target Region:** Lower Ganga Basin (LGB), West Bengal, India  
**Bounding Box:** $21.5^\circ\text{N} - 27.5^\circ\text{N}, 85.5^\circ\text{E} - 89.9^\circ\text{E}$  
**Target Spatial Resolution:** $0.0625^\circ \times 0.0625^\circ$ ($\sim 5\text{ km}$)  
**Baseline Period:** 2004–2009 (Decimal years: 2004.0 – 2009.999)

---

## 📌 Implementation Status at a Glance

| Module / Component | Status | Key Features Implemented / Remaining |
| :--- | :---: | :--- |
| **Module 1: Preprocessing & Regridding** | `DONE` | Spatial regridding to $0.0625^\circ$, GLDAS ingestion, automated directory scaffolding. |
| **Module 1.5: Temporal Imputation (DINEOF)** | `DONE` | Multi-mode EOF decomposition reconstructing missing GRACE & GRACE-FO mission gap months. |
| **Module 1.75–1.95: Multi-Source Aux Ingestion** | `DONE` | MODIS NDVI, SRTM DEM Elevation & Slope, ERA5 Precipitation, and Pumping data pipelines. |
| **Module 2: Deep Learning Downscaling (CAE)** | `DONE` | Multi-channel Convolutional Autoencoder ($C \le 6$) with mass conservation and gradient loss. |
| **Module 3: Vertical Signal Separation** | `DONE` | $\text{GWS} = \text{TWSA} - (\text{SM} + \text{SWE} + \text{CW})$; baseline scalar $S_y$ conversion to GWL. |
| **Module 4A: Transfer Function Noise (TFN)** | `DONE` | Multi-lag autoregressive impulse-response modeling ($\text{Precipitation} \to \text{GWL}$). |
| **Module 4B: Pixel-wise Liang Causality** | `DONE` | 2D spatial maps of Information Flow ($T_{P \to G}$, $T_{W \to G}$) with `parfor` parallelization. |
| **Module 4C: Multi-Epoch 3D Depletion Funnel** | `DONE` | 3D Inverted Gaussian surface optimization (`lsqcurvefit`/`fminsearch`), epicenter migration, and volumetric loss across 3 epochs. |
| **Module 4.5: Standardized In-Situ Validation** | `DONE` | Scale-independent Z-score dynamic validation, phase correlation, and empirical geodetic derivation of apparent Specific Yield ($\hat{S}_y$). |
| **Module 5: Publication 7-Figure Suite** | `DONE` | All 7 journal-ready figures (study area map, workflow schematic, downscaling comparison, trends, Liang fields, 3D funnel transects, validation). |
| **Module 6: GIS GeoTIFF Raster Export** | `DONE` | Pure MATLAB export of georeferenced spatial rasters (`.tif` + `.tfw` + `.prj` WGS84) for QGIS and ArcGIS. |

---

## Table of Contents
1. [Theoretical Principles & Methodology](#theoretical-principles--methodology)
2. [Codebase Architecture & Workflow](#codebase-architecture--workflow)
3. [What is Completed (Done)](#what-is-completed-done)
4. [What is Left to Do (Remaining Work)](#what-is-left-to-do-remaining-work)
5. [In-Situ CGWB Well Dataset Ingestion](#in-situ-cgwb-well-dataset-ingestion)
6. [Installation & Setup](#installation--setup)
7. [How to Run the Pipeline](#how-to-run-the-pipeline)
8. [Generated Outputs & Interpretation](#generated-outputs--interpretation)
9. [Current Limitations & Resolution Strategies](#current-limitations--resolution-strategies)

---

## Theoretical Principles & Methodology

The pipeline orchestrates six core processing stages:

```
[Raw GRACE & GLDAS NetCDF] + [MODIS NDVI] + [SRTM DEM] + [ERA5 Precip] + [Pumping]
                                │
                                ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│ Module 1 & 1.5: Preprocessing & DINEOF Gap Imputation                       │
│  - Grid regridding to 0.0625° target resolution                             │
│  - EOF spatiotemporal decomposition to fill missing GRACE/GRACE-FO months   │
└──────────────────────────────────────┬──────────────────────────────────────┘
                                       │
                                       ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│ Module 2: Deep Learning Spatial Downscaling (Multi-Channel CAE)             │
│  - Self-supervised Convolutional Autoencoder (up to 6 channels)             │
│  - Mass conservation loss + spatial gradient edge matching                  │
└──────────────────────────────────────┬──────────────────────────────────────┘
                                       │
                                       ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│ Module 3: Vertical Signal Separation & GWL Conversion                       │
│  - GWS = TWSA - (Soil Moisture + SWE + Canopy Water)                        │
│  - Sy(x,y) = std(GWS) / std(GWL_in_situ) [Empirically derived 2D map]       │
│  - GWL = GWS / Sy(x,y)                                                      │
└──────────────────────────────────────┬──────────────────────────────────────┘
                                       │
                                       ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│ Module 4: Hydrodynamic & Causal Modeling                                    │
│  - TFN Model (Precipitation → GWL Impulse Response)                         │
│  - 2D Spatial Liang Information Flow (Precip vs Pumping Causality)          │
│  - 3D Inverted Gaussian Depletion Funnel Fitting (Epicenter & Volumetric Loss)│
└──────────────────────────────────────┬──────────────────────────────────────┘
                                       │
                                       ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│ Module 4.5: In-Situ CGWB Ground Truth Validation                            │
│  - Ingests Sheet 2 (Water_Level_Long) from data/in_situ/cgwb_wells.xlsx     │
│  - Computes R, R², RMSE, MAE, NSE, and PBIAS (Basin & District levels)      │
└──────────────────────────────────────┬──────────────────────────────────────┘
                                       │
                                       ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│ Module 5: Visualization & Output Generation                                 │
│  - Figures in outputs/figures/ & Metrics in outputs/tables/                 │
└─────────────────────────────────────────────────────────────────────────────┘
```

### 1. Data Ingestion & Missing Data Imputation (`src/preprocessing/`)
* **Spatial Regridding ([`ingest_and_regrid.m`](file:///c:/SILIKA/GW_Funnel/code/src/preprocessing/ingest_and_regrid.m))**: Interpolates coarse GRACE ($\sim 1^\circ$) and GLDAS ($\sim 0.25^\circ$) NetCDF grids onto a unified $0.0625^\circ$ mesh using bilinear interpolation.
* **DINEOF Imputation ([`impute_grace_gaps_eof.m`](file:///c:/SILIKA/GW_Funnel/code/src/preprocessing/impute_grace_gaps_eof.m))**: Missing months in GRACE data (including the GRACE/GRACE-FO mission gap from July 2017 to May 2018) are reconstructed using Empirical Orthogonal Function (EOF) decomposition:
  $$\mathbf{X} \approx \sum_{k=1}^{K} \lambda_k \mathbf{u}_k \mathbf{v}_k^T$$

### 2. Multi-Predictor Deep Learning Downscaling (`src/models/`)
* **Convolutional Autoencoder (CAE) ([`build_downscaling_model.m`](file:///c:/SILIKA/GW_Funnel/code/src/models/build_downscaling_model.m), [`train_downscaling_model.m`](file:///c:/SILIKA/GW_Funnel/code/src/models/train_downscaling_model.m))**: Dynamically accepts up to 6 predictor channels (GLDAS Total Water, MODIS NDVI, SRTM Elevation, SRTM Slope, ERA5 Precipitation, Coarse TWSA) to downscale TWSA to $0.0625^\circ$.
* **Physics-Guided Loss ([`custom_loss_function.m`](file:///c:/SILIKA/GW_Funnel/code/src/models/custom_loss_function.m))**:
  $$\mathcal{L} = \mathcal{L}_{\text{mass}} + \lambda_{\text{struct}} \cdot (\mathcal{L}_{\text{gradX}} + \mathcal{L}_{\text{gradY}})$$

### 3. Vertical Signal Separation (`src/separation/`)
* **Groundwater Storage Isolation ([`isolate_gws.m`](file:///c:/SILIKA/GW_Funnel/code/src/separation/isolate_gws.m))**:
  $$\text{GWS}(x,y,t) = \text{TWSA}_{\text{downscaled}}(x,y,t) - \left[ \text{SM}(x,y,t) + \text{SWE}(x,y,t) + \text{CW}(x,y,t) \right]$$
* **Specific Yield Estimation ([`estimate_specific_yield.m`](file:///c:/SILIKA/GW_Funnel/code/src/separation/estimate_specific_yield.m))**:
  Derives 2D apparent specific yield map $S_y(x,y)$ by comparing the standard deviation of GWS and CGWB in-situ GWL anomalies per district, interpolated spatially.
* **GWL Conversion ([`convert_gws_to_gwl.m`](file:///c:/SILIKA/GW_Funnel/code/src/separation/convert_gws_to_gwl.m))**:
  $$\text{GWL}(x,y,t) = \frac{\text{GWS}(x,y,t)}{S_y(x,y)}$$

### 4. Hydro-Causal & Depletion Modeling (`src/analysis/`)
* **Pixel-wise Liang-Kleeman Information Flow ([`liang_causal_flow.m`](file:///c:/SILIKA/GW_Funnel/code/src/analysis/liang_causal_flow.m))**: Computes 2D spatial maps of unidirectional causality ($T_{P \to G}$ and $T_{W \to G}$) across all grid cells:
  $$T_{2 \to 1} = \frac{C_{11} C_{12} C_{2,d1} - C_{12}^2 C_{1,d1}}{C_{11}^2 C_{22} - C_{11} C_{12}^2}$$
* **Multi-Epoch 3D Inverted Gaussian Depletion Funnel ([`fit_multi_epoch_funnels.m`](file:///c:/SILIKA/GW_Funnel/code/src/analysis/fit_multi_epoch_funnels.m))**: Fits non-linear 3D Gaussian surfaces to spatial GWL trend rates across distinct hydrological sub-periods (Epoch 1: 2003–2008, Epoch 2: 2009–2014, Epoch 3: 2015–2021, and Overall secular period) to quantify funnel epicenter $(x_0, y_0)$, drawdown depth $A$ ($\text{cm/yr}$), radial spread ($\sigma_x, \sigma_y$), annual volumetric loss $V_{\text{dep}}$ ($\text{km}^3/\text{yr}$), and coupled Liang causal flows:
  $$f(x, y) = -A \cdot \exp\left( - \left[ \frac{(x - x_0)^2}{2\sigma_x^2} + \frac{(y - y_0)^2}{2\sigma_y^2} \right] \right) + Z_0$$

### 5. In-Situ Ground Truth Validation (`src/analysis/`)
* **Standardized CGWB Observation Well Validation ([`validate_with_cgwb.m`](file:///c:/SILIKA/GW_Funnel/code/src/analysis/validate_with_cgwb.m))**:
  * Ingests 16,000+ observational records from `data/in_situ/cgwb_wells.xlsx` (Sheet 2: `Water_Level_Long`).
  * Converts station water depth (`WL_mbgl`) to elevation anomalies $\Delta H = -(\text{WL} - \overline{\text{WL}})$.
  * Evaluates scale-independent standardized dynamic anomalies ($Z$-score) across collocated observation pairs.
  * Derives empirical geodetic apparent Specific Yield ($\hat{S}_y = \text{trend}(\text{GWS}) / \text{trend}(\Delta H)$) per district.

---

## Codebase Architecture & Workflow

```
GW_Funnel/code/
├── main_pipeline.m               # Master orchestrator script
├── setup_project_directories.m   # Scaffolding initializer
├── download_gldas.py             # Downloader script for GLDAS NC files
├── process_gldas.sh              # Preprocessing shell script for GLDAS
├── download_modis.py             # Downloader script for MODIS NDVI HDF files
├── process_modis.sh              # GDAL/CDO processing script for MODIS NDVI
├── download_srtm.py              # Downloader script for SRTM DEM tiles
├── process_srtm.sh               # GDAL mosaicking & slope extraction for SRTM
├── data/                         # Input datasets
│   ├── raw/                      # Raw NetCDF files (GRACE, GLDAS, NDVI, DEM, ERA5, Pumping)
│   ├── processed/                # Preprocessed intermediate rasters
│   └── in_situ/                  # CGWB observational well records (cgwb_wells.xlsx)
├── outputs/                      # Generated results
│   ├── figures/                  # 7 Publication figures (fig01 to fig07, 300 DPI)
│   ├── tables/                   # Summary tables (multi_epoch_funnel, cgwb_basin, cgwb_district)
│   └── geotiff/                  # Georeferenced GIS rasters (.tif, .tfw, .prj)
├── src/                          # Modular source code
│   ├── preprocessing/
│   │   ├── ingest_and_regrid.m
│   │   ├── impute_grace_gaps_eof.m
│   │   ├── create_continuous_grace.m
│   │   └── download_aux_data.py
│   ├── models/
│   │   ├── build_downscaling_model.m
│   │   ├── train_downscaling_model.m
│   │   └── custom_loss_function.m
│   ├── separation/
│   │   ├── isolate_gws.m
│   │   ├── estimate_specific_yield.m
│   │   └── convert_gws_to_gwl.m
│   ├── analysis/
│   │   ├── liang_causal_flow.m
│   │   ├── fit_multi_epoch_funnels.m
│   │   └── validate_with_cgwb.m
│   └── visualization/
│       ├── generate_visualizations.m
│       └── export_geotiff.m
├── README.md                     # Pipeline documentation & user guide
└── IMPROVE.md                    # Publication readiness & enhancement roadmap
```

---

## What is Completed (Done)

- [x] **Automated Scaffolding & Directory Management:** Set up `setup_project_directories.m` and dynamic directory checks.
- [x] **Spatial Regridding Engine:** Bilinear interpolation to uniform $0.0625^\circ$ mesh for GRACE and GLDAS.
- [x] **EOF/DINEOF Missing Data Reconstruction:** Robust temporal imputation of mission gaps.
- [x] **Multi-Source Data Downloaders & Processing Pipelines:** Scripts for GLDAS, MODIS NDVI, SRTM DEM elevation/slope, ERA5 precipitation, and PCR-GLOBWB pumping.
- [x] **Multi-Channel CAE Architecture:** Dynamic support for 1-to-6 predictor channels in deep learning spatial downscaling.
- [x] **Physics-Informed Loss Function:** Sub-grid regional mass conservation combined with horizontal/vertical spatial gradient matching.
- [x] **Vertical Signal Decomposition:** Extraction of GWS from downscaled TWSA by removing SM, SWE, and CW.
- [x] **Spatially Distributed Specific Yield ($S_y(x,y)$):** Empirically derived 2D $S_y$ map by comparing satellite GWS anomalies with in-situ GWL anomalies on a district basis, then interpolating to a continuous surface.
- [x] **TFN Hydrological Modeling:** Transfer Function Noise precipitation-recharge impulse response parameter estimation.
- [x] **Pixel-wise 2D Liang-Kleeman Information Flow:** Parallelized spatial causality mapping ($T_{P \to G}$, $T_{W \to G}$).
- [x] **Non-linear 3D Gaussian Depletion Funnel Modeling:** Objective optimization of funnel epicenter, lateral radii ($\sigma_x, \sigma_y$), drawdown rate ($A$), and volumetric loss rate ($V_{\text{dep}}$ in $\text{km}^3/\text{yr}$).
- [x] **In-Situ CGWB Observation Well Validation (`validate_with_cgwb.m`):** Full integration of `data/in_situ/cgwb_wells.xlsx` Sheet 2 (`Water_Level_Long`), computing $R$, $R^2$, RMSE, NSE, and PBIAS at basin and district levels.
- [x] **Comprehensive Visualization & Export Module:** Time series plots, 3D funnel summary, causality histograms, CGWB validation scatter plot with 1:1 regression fit, district performance bar charts, and CSV metric tables.

---

## What is Left to Do (Remaining Work)

- [ ] **Advanced Loss Functions in CAE (`custom_loss_function.m`):**
  - Add Structural Similarity Index Measure (SSIM) and unphysical GWL bounds penalty terms.
- [ ] **GIS Raster Export (`src/visualization/export_geotiff.m`):**
  - Export downscaled TWSA, GWL trend rasters, Liang causality maps, and fitted funnel surfaces as georeferenced GeoTIFFs for QGIS/ArcGIS.
- [ ] **Live CDS API / Extraction Verification:**
  - Verify live ECMWF CDS API and direct OPeNDAP fetching to avoid synthetic fallbacks in production.

---

## In-Situ CGWB Well Dataset Ingestion

The in-situ ground truth dataset is located at [`data/in_situ/cgwb_wells.xlsx`](file:///c:/SILIKA/GW_Funnel/code/data/in_situ/cgwb_wells.xlsx).

* **Source Sheet:** Sheet 2 (`Water_Level_Long`)
* **Coverage:** 16,531 observations across 1,300 monitoring stations in West Bengal (1994–2023).
* **Key Columns Used:**
  * `Station_ID`: Unique monitoring well identifier.
  * `District`: Administrative district (e.g., Nadia, Murshidabad, Bardhaman, Hooghly).
  * `Latitude` & `Longitude`: Geographical coordinates in decimal degrees.
  * `Year` & `Date`: Observation timestamp (e.g., `01-11-12`).
  * `WL_mbgl`: Measured water level depth in metres below ground level.
* **Processing & Anomaly Calculation:**
  Station-specific mean depth is subtracted and inverted:
  $$\Delta \text{GWL}_{\text{obs}}(t) = - \left( \text{WL\_mbgl}(t) - \overline{\text{WL\_mbgl}} \right)$$

---

## Installation & Setup

### Prerequisites
1. **MATLAB R2021b or newer**:
   * Deep Learning Toolbox
   * Image Processing Toolbox
   * Statistics and Machine Learning Toolbox
   * Optimization Toolbox (for `lsqcurvefit`)
   * Parallel Computing Toolbox (recommended for `parfor` speedup)
2. **Python Environment**:
   * Python 3.8+
   * Packages: `cdsapi`, `xarray`, `numpy`, `pandas`, `netCDF4`, `openpyxl`, `rasterio`
3. **GDAL / CDO** (optional, for running shell download/preprocessing scripts on Linux/WSL).

### Installation Steps
1. Clone or extract the repository to your local path (e.g., `c:\SILIKA\GW_Funnel\code`).
2. Install Python requirements:
   ```bash
   pip install cdsapi xarray numpy pandas netcdf4 openpyxl rasterio
   ```
3. Update the Python executable path in [`main_pipeline.m`](file:///c:/SILIKA/GW_Funnel/code/main_pipeline.m#L15):
   ```matlab
   params.python_cmd = 'C:\path\to\your\python.exe';
   ```

---

## How to Run the Pipeline

Open MATLAB, navigate to `c:\SILIKA\GW_Funnel\code`, and execute:

```matlab
main_pipeline
```

### Operational Execution Sequence:
1. **Directory Verification:** Validates `data/raw/`, `data/processed/`, `data/in_situ/`, `outputs/figures/`, and `outputs/tables/`.
2. **Preprocessing:** Ingests GRACE and GLDAS datasets, regrids to $0.0625^\circ$, and applies DINEOF gap imputation.
3. **Auxiliary Feature Ingestion:** Loads MODIS NDVI, SRTM DEM elevation/slope, ERA5 precipitation, and pumping rasters.
4. **Deep Learning Training:** Trains the multi-channel CAE downscaling model for 50 epochs using Adam optimizer and physics loss.
5. **Signal Separation:** Subtracts non-groundwater storage and scales GWS to GWL using Specific Yield.
6. **Hydro-Causal & Multi-Epoch Depletion Analysis:** Computes TFN coefficients, parallel 2D Liang Information Flow ($T_{P \to G}$, $T_{W \to G}$), and non-linear 3D Gaussian Depletion Funnel geometry across 3 hydrological epochs (2003-2008, 2009-2014, 2015-2021).
7. **Standardized In-Situ Ground Truth Validation:** Ingests `cgwb_wells.xlsx` (Sheet 2: `Water_Level_Long`), extracts matching spatio-temporal pixels, standardizes to Z-scores, computes dynamic metrics, and empirically derives Apparent Specific Yield ($\hat{S}_y$).
8. **Publication 7-Figure Suite & Metric Export:** Exports 7 high-resolution publication figures and comprehensive CSV summary tables to `outputs/`.
9. **GIS GeoTIFF Raster Export:** Exports georeferenced rasters (`.tif` + `.tfw` + `.prj` WGS84) to `outputs/geotiff/` for direct GIS integration.

---

## Generated Outputs & Interpretation

All generated results are saved to `outputs/`:

### 🖼️ Publication Figures (`outputs/figures/`)
| Output File | Type | Description & Interpretation |
| :--- | :---: | :--- |
| `fig01_study_area_and_wells.png` | PNG (300 DPI) | **Study Area & Well Network:** SRTM topography, major river networks, CGWB station wells, and LGB study domain. |
| `fig02_methodological_architecture.png` | PNG (300 DPI) | **Methodological Flowchart:** Detailed schematic illustrating data ingestion, DINEOF, CAE downscaling, hydro-causal modeling, and validation. |
| `fig03_downscaling_comparison.png` | PNG (300 DPI) | **Downscaling Resolution Comparison:** (a) Coarse GRACE $1^\circ$, (b) CAE Downscaled $0.0625^\circ$, (c) GLDAS Total Water, (d) Sub-grid structural residual. |
| `fig04_spatiotemporal_gwl_evolution.png` | PNG (300 DPI) | **GWL Trajectory & Trend Map:** Basin-average timeseries with 95% CI and long-term spatial trend rate map ($\text{cm/yr}$). |
| `fig05_liang_causality_fields.png` | PNG (300 DPI) | **2D Spatial Liang Causality:** (a) $T_{P \to G}$ map, (b) $T_{W \to G}$ map, (c) Climate vs Pumping Dominance regime classification. |
| `fig06_multi_epoch_3d_funnel.png` | PNG (300 DPI) | **Multi-Epoch 3D Depletion Funnel:** 3D perspective surface meshes and orthogonal West-East transect profiles across Epochs 1, 2, 3 showing cone deepening and widening. |
| `fig07_cgwb_validation_suite.png` | PNG (300 DPI) | **In-Situ Ground Truth Validation:** Standardized Z-score scatter plot with 1:1 concordance line, district-level correlation, and derived apparent $\hat{S}_y$ bar charts. |

### 📋 Metrics Tables (`outputs/tables/`)
| Output File | Type | Description & Interpretation |
| :--- | :---: | :--- |
| `multi_epoch_funnel_metrics.csv` | CSV Table | **Multi-Epoch Funnel Evolution:** Epicenter coordinates, maximum depletion depth ($A$), radial spread ($\sigma_x, \sigma_y$), volumetric loss ($V_{\text{dep}}$), mean pumping flux, and Liang causal flow across epochs. |
| `cgwb_basin_validation_metrics.csv` | CSV Table | **Basin Validation Summary:** Overall statistical metrics ($N, R, R^2, \text{RMSE}_Z, \text{NSE}_Z, \text{RMSE}_m, \text{MAE}_m$, long-term trends, and derived basin $\hat{S}_y$). |
| `cgwb_district_validation_metrics.csv` | CSV Table | **District Validation Breakdown:** Performance metrics tabulated district-by-district across West Bengal including apparent $\hat{S}_y$. |
| `tfn_metrics.csv` | CSV Table | **TFN Model Parameters:** Fitted Auto-Regressive ($\text{AR}$) and lag response coefficients ($\text{P\_lag0}$, $\text{P\_lag1}$) governing precipitation recharge. |

### 🗺️ GIS GeoTIFF Spatial Rasters (`outputs/geotiff/`)
* `twsa_trend_cm_yr.tif` — Downscaled TWSA spatial trend raster
* `gwl_trend_overall_cm_yr.tif` — Overall groundwater level trend raster
* `gwl_trend_epoch1.tif`, `gwl_trend_epoch2.tif`, `gwl_trend_epoch3.tif` — Epoch-specific GWL trend fields
* `funnel_surface_epoch1.tif`, `funnel_surface_epoch2.tif`, `funnel_surface_epoch3.tif` — Fitted 3D inverted Gaussian surfaces
* `liang_causality_precip_to_gwl.tif`, `liang_causality_pump_to_gwl.tif` — 2D spatial information flow fields

