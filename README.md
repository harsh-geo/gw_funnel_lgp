# GRACE Downscaling and Hydro-Causal Modeling Pipeline

An end-to-end computational framework in MATLAB and Python designed for spatial downscaling of GRACE/GRACE-FO Total Water Storage Anomalies (TWSA), vertical signal separation into Groundwater Storage (GWS) and Groundwater Level (GWL), and advanced hydro-causal modeling (Liang-Kleeman Information Flow, Transfer Function Noise modeling, and 3D Inverted Gaussian Depletion Funnel mapping).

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
| **Module 4C: 3D Depletion Funnel Optimization** | `DONE` | Non-linear 3D Inverted Gaussian surface optimization (`lsqcurvefit`/`fminsearch`) & volumetric loss ($\text{km}^3/\text{yr}$). |
| **Module 5: Visualization & Export Suite** | `IN PROGRESS` | Baseline plots & tables generated; full 7-figure publication package & GeoTIFF export in progress. |
| **Module 6: In-Situ CGWB Well Validation** | `TODO` | Ingestion of CGWB well observations, point-to-grid validation ($R^2$, RMSE, NSE, PBIAS). |
| **Lithological 2D Specific Yield ($S_y(x,y)$)** | `TODO` | Spatially distributed hydrogeological zonation map replacement for scalar $S_y = 0.1$. |

---

## Table of Contents
1. [Theoretical Principles & Methodology](#theoretical-principles--methodology)
2. [Codebase Architecture & Workflow](#codebase-architecture--workflow)
3. [What is Completed (Done)](#what-is-completed-done)
4. [What is Left to Do (Remaining Work)](#what-is-left-to-do-remaining-work)
5. [Installation & Setup](#installation--setup)
6. [How to Run the Pipeline](#how-to-run-the-pipeline)
7. [Generated Outputs & Interpretation](#generated-outputs--interpretation)
8. [Current Limitations & Resolution Strategies](#current-limitations--resolution-strategies)

---

## Theoretical Principles & Methodology

The pipeline orchestrates five core processing stages:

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
│  - GWL = GWS / Specific Yield (Sy)                                          │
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
│ Module 5: Visualization, Validation & Output Generation                     │
│  - Figures in outputs/figures/ & Metrics in outputs/tables/                 │
│  - (Planned) In-situ CGWB well validation & GeoTIFF GIS rasters             │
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
  * $\mathcal{L}_{\text{mass}}$ enforces sub-grid conservation against coarse observations.
  * $\mathcal{L}_{\text{grad}}$ aligns spatial gradient textures with high-resolution land surface proxies.

### 3. Vertical Signal Separation (`src/separation/`)
* **Groundwater Storage Isolation ([`isolate_gws.m`](file:///c:/SILIKA/GW_Funnel/code/src/separation/isolate_gws.m))**:
  $$\text{GWS}(x,y,t) = \text{TWSA}_{\text{downscaled}}(x,y,t) - \left[ \text{SM}(x,y,t) + \text{SWE}(x,y,t) + \text{CW}(x,y,t) \right]$$
* **GWL Conversion ([`convert_gws_to_gwl.m`](file:///c:/SILIKA/GW_Funnel/code/src/separation/convert_gws_to_gwl.m))**:
  $$\text{GWL}(x,y,t) = \frac{\text{GWS}(x,y,t)}{S_y(x,y)}$$

### 4. Hydro-Causal & Depletion Modeling (`src/analysis/`)
* **Transfer Function Noise (TFN) ([`fit_tfn_model.m`](file:///c:/SILIKA/GW_Funnel/code/src/analysis/fit_tfn_model.m))**: Quantifies precipitation-recharge impulse response:
  $$\text{GWL}(t) = a \cdot \text{GWL}(t-1) + b \cdot P(t) + c \cdot P(t-1) + \epsilon(t)$$
* **Pixel-wise Liang-Kleeman Information Flow ([`liang_causal_flow.m`](file:///c:/SILIKA/GW_Funnel/code/src/analysis/liang_causal_flow.m))**: Computes 2D spatial maps of unidirectional causality ($T_{P \to G}$ and $T_{W \to G}$) across all grid cells using `parfor`:
  $$T_{2 \to 1} = \frac{C_{11} C_{12} C_{2,d1} - C_{12}^2 C_{1,d1}}{C_{11}^2 C_{22} - C_{11} C_{12}^2}$$
* **3D Inverted Gaussian Depletion Funnel ([`fit_3d_funnel.m`](file:///c:/SILIKA/GW_Funnel/code/src/analysis/fit_3d_funnel.m))**: Fits a non-linear 3D Gaussian surface to spatial GWL trend rates ($\beta(x,y)$) to estimate funnel epicenter $(x_0, y_0)$, drawdown depth $A$ ($\text{cm/yr}$), radial spread ($\sigma_x, \sigma_y$), and annual volumetric loss $V_{\text{dep}}$ ($\text{km}^3/\text{yr}$):
  $$f(x, y) = -A \cdot \exp\left( - \left[ \frac{(x - x_0)^2}{2\sigma_x^2} + \frac{(y - y_0)^2}{2\sigma_y^2} \right] \right) + Z_0$$

---

## Codebase Architecture & Workflow

```
GW_Funnel/code/
├── main_pipeline.m               # Master orchestrator script
├── setup_project_directories.m   # Initializes data/ and outputs/ scaffolding
├── download_gldas.py             # Downloader script for GLDAS NC files
├── process_gldas.sh              # Preprocessing shell script for GLDAS
├── download_modis.py             # Downloader script for MODIS NDVI HDF files
├── process_modis.sh              # GDAL/CDO processing script for MODIS NDVI
├── download_srtm.py              # Downloader script for SRTM DEM tiles
├── process_srtm.sh               # GDAL mosaicking & slope extraction for SRTM
├── data/                         # Input datasets
│   ├── raw/                      # Raw NetCDF files (GRACE, GLDAS, NDVI, DEM, ERA5, Pumping)
│   ├── processed/                # Preprocessed intermediate rasters
│   └── in_situ/                  # (Target) CGWB monitoring well records
├── outputs/                      # Generated results
│   ├── figures/                  # Plots (mean_gwl_timeseries, funnel_params_map, causal_links_summary)
│   └── tables/                   # Summary tables (tfn_metrics.csv)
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
│   │   └── convert_gws_to_gwl.m
│   ├── analysis/
│   │   ├── fit_tfn_model.m
│   │   ├── liang_causal_flow.m
│   │   └── fit_3d_funnel.m
│   └── visualization/
│       └── generate_visualizations.m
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
- [x] **TFN Hydrological Modeling:** Transfer Function Noise precipitation-recharge impulse response parameter estimation.
- [x] **Pixel-wise 2D Liang-Kleeman Information Flow:** Parallelized spatial causality mapping ($T_{P \to G}$, $T_{W \to G}$).
- [x] **Non-linear 3D Gaussian Depletion Funnel Modeling:** Objective optimization of funnel epicenter, lateral radii ($\sigma_x, \sigma_y$), drawdown rate ($A$), and volumetric loss rate ($V_{\text{dep}}$ in $\text{km}^3/\text{yr}$).
- [x] **Baseline Visualization & Export Module:** Time series plots, summary maps, causality histograms, and CSV metric tables.

---

## What is Left to Do (Remaining Work)

- [ ] **In-Situ CGWB Well Validation Module (`src/analysis/validate_with_cgwb.m`):**
  - Place observation well hydrographs in `data/in_situ/cgwb_wells.csv`.
  - Implement point-to-pixel extraction and calculate validation metrics ($R^2$, RMSE, NSE, PBIAS) across districts.
- [ ] **Spatially Distributed Specific Yield ($S_y(x,y)$):**
  - Replace the scalar $S_y = 0.1$ default with a 2D hydrogeological/lithological raster map ($0.03 - 0.18$) matching West Bengal aquifer formations.
- [ ] **Advanced Loss Functions in CAE (`custom_loss_function.m`):**
  - Add Structural Similarity Index Measure (SSIM) and unphysical GWL bounds penalty terms.
- [ ] **Full 7-Figure Publication Visualization Package (`generate_visualizations.m`):**
  - Fig 1: Study area map with SRTM DEM hillshade and CGWB well network.
  - Fig 2: Vectorized methodological workflow diagram.
  - Fig 3: Downscaling comparison multi-panel (Coarse GRACE vs Downscaled vs GLDAS vs Residual).
  - Fig 4: GWL trend map, EOF Mode-1/PC-1, and seasonal decomposition.
  - Fig 5: 2D Spatial raster heatmaps of $T_{P \to G}(x,y)$ vs $T_{W \to G}(x,y)$ with Climate vs Pumping Dominance zonation.
  - Fig 6: 3D Surface mesh and transect cross-sections ($A-A', B-B'$) of the Gaussian Depletion Funnel.
  - Fig 7: CGWB well validation scatter plots, hydrographs, and Taylor diagram.
- [ ] **GIS Raster Export (`src/visualization/export_geotiff.m`):**
  - Export downscaled TWSA, GWL trend rasters, Liang causality maps, and fitted funnel surfaces as georeferenced GeoTIFFs for QGIS/ArcGIS.
- [ ] **Live CDS API / Extraction Verification:**
  - Verify live ECMWF CDS API and direct OPeNDAP fetching to avoid synthetic fallbacks in production.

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
   * Packages: `cdsapi`, `xarray`, `numpy`, `pandas`, `netCDF4`, `rasterio`
3. **GDAL / CDO** (optional, for running shell download/preprocessing scripts on Linux/WSL).

### Installation Steps
1. Clone or extract the repository to your local path (e.g., `c:\SILIKA\GW_Funnel\code`).
2. Install Python requirements:
   ```bash
   pip install cdsapi xarray numpy pandas netcdf4 rasterio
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
1. **Directory Verification:** Validates `data/raw/`, `data/processed/`, `outputs/figures/`, and `outputs/tables/`.
2. **Preprocessing:** Ingests GRACE and GLDAS datasets, regrids to $0.0625^\circ$, and applies DINEOF gap imputation.
3. **Auxiliary Feature Ingestion:** Loads MODIS NDVI, SRTM DEM elevation/slope, ERA5 precipitation, and pumping rasters.
4. **Deep Learning Training:** Trains the multi-channel CAE downscaling model for 50 epochs using Adam optimizer and physics loss.
5. **Signal Separation:** Subtracts non-groundwater storage and scales GWS to GWL using Specific Yield.
6. **Hydro-Causal & Depletion Analysis:** Computes TFN coefficients, parallel 2D Liang Information Flow ($T_{P \to G}$, $T_{W \to G}$), and non-linear 3D Gaussian Depletion Funnel geometry.
7. **Visualization & Metric Export:** Exports output figures and CSV metric tables to `outputs/`.

---

## Generated Outputs & Interpretation

All generated results are saved to `outputs/`:

| Output File | Type | Description & Interpretation |
| :--- | :---: | :--- |
| `outputs/figures/mean_gwl_timeseries.png` | PNG Plot | **Regional GWL Anomaly Time Series:** Shows basin-average groundwater level trajectory over the baseline and analytical period. Upward/downward slopes indicate net recharge or persistent extraction. |
| `outputs/figures/funnel_params_map.png` | PNG Plot | **Depletion Funnel Summary Map:** Displays spatial trend values, epicenter coordinates, and maximum annual depletion rate ($\text{cm/year}$). |
| `outputs/figures/causal_links_summary.png` | PNG Plot | **Information Flow Distribution Histogram:** Visualizes the distribution of $T_{P \to G}$ (Precipitation $\to$ GWL) causality across the domain. Values $> 0$ indicate positive causal influence. |
| `outputs/tables/tfn_metrics.csv` | CSV Table | **TFN Model Parameters:** Contains fitted Auto-Regressive ($\text{AR}$) and lag response coefficients ($\text{P\_lag0}$, $\text{P\_lag1}$) governing precipitation recharge. |

---

## Current Limitations & Resolution Strategies

| Issue / Limitation | Current State | Planned Resolution |
| :--- | :--- | :--- |
| **1. Scalar Specific Yield ($S_y = 0.1$)** | Homogeneous $S_y$ over-simplifies complex multi-layered alluvial hydrogeology. | Ingest a 2D spatially distributed lithology/hydrogeological $S_y$ map derived from CGWB borehole logs. |
| **2. Lack of In-situ Well Benchmarking** | Satellite GWL is validated only against mass balance constraints. | Incorporate `validate_with_cgwb.m` with CGWB station monitoring well hydrographs. |
| **3. Auxiliary Data Fallback** | Synthetic fallback arrays generated when external APIs or files are missing. | Set up local credentials (`.cdsapirc`) and use permanent archived NetCDF files in `data/raw/`. |
| **4. GIS Export Format** | Results are saved as MATLAB figures and CSV tables. | Implement `export_geotiff.m` for seamless integration into QGIS and ArcGIS. |

