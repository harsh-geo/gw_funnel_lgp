# GRACE Downscaling and Hydro-Causal Modeling Pipeline

An end-to-end framework in MATLAB and Python designed for spatial downscaling of GRACE/GRACE-FO Total Water Storage Anomalies (TWSA), vertical signal separation into Groundwater Storage (GWS) and Groundwater Level (GWL), and advanced hydro-causal modeling (Liang Information Flow, Transfer Function Noise modeling, and 3D Depletion Funnel mapping).

**Target Region:** Lower Ganga Basin (LGB), West Bengal, India  
**Bounding Box:** $21.5^\circ\text{N} - 27.5^\circ\text{N}, 85.5^\circ\text{E} - 89.9^\circ\text{E}$  
**Target Spatial Resolution:** $0.0625^\circ \times 0.0625^\circ$ ($\sim 5\text{ km}$)  
**Baseline Period:** 2004–2009 (Decimal years: 2004.0 – 2009.999)

---

## Table of Contents
1. [Theoretical Principles & Methodology](#theoretical-principles--methodology)
2. [Codebase Architecture & Workflow](#codebase-architecture--workflow)
3. [Installation & Setup](#installation--setup)
4. [How to Run the Pipeline](#how-to-run-the-pipeline)
5. [Generated Outputs & Interpretation](#generated-outputs--interpretation)
6. [Current Shortcomings & Resolution Strategies](#current-shortcomings--resolution-strategies)

---

## Theoretical Principles & Methodology

The pipeline orchestrates five main modules:

```
[Raw GRACE & GLDAS NetCDF] 
           │
           ▼
┌──────────────────────────────────────────────────────────┐
│ Module 1 & 1.5: Preprocessing & DINEOF Gap Imputation    │
│  - Grid regridding to 0.0625° target resolution          │
│  - EOF decomposition to fill missing GRACE months        │
└──────────────────────────┬───────────────────────────────┘
                           │
                           ▼
┌──────────────────────────────────────────────────────────┐
│ Module 2: Deep Learning Spatial Downscaling (CAE)        │
│  - Self-supervised Convolutional Autoencoder             │
│  - Mass conservation loss + structural gradient guidance │
└──────────────────────────┬───────────────────────────────┘
                           │
                           ▼
┌──────────────────────────────────────────────────────────┐
│ Module 3: Vertical Signal Separation & Conversion        │
│  - GWS = TWSA - (Soil Moisture + SWE + Canopy Water)     │
│  - GWL = GWS / Specific Yield (Sy)                       │
└──────────────────────────┬───────────────────────────────┘
                           │
                           ▼
┌──────────────────────────────────────────────────────────┐
│ Module 4: Hydrodynamic & Causal Modeling                 │
│  - TFN Model (Precipitation → GWL Response)              │
│  - Liang Information Flow (Precip vs Pumping Causality)   │
│  - 3D Depletion Funnel Mapping                           │
└──────────────────────────┬───────────────────────────────┘
                           │
                           ▼
┌──────────────────────────────────────────────────────────┐
│ Module 5: Visualization & Output Generation             │
│  - PNG figures in outputs/figures/                       │
│  - CSV tables in outputs/tables/                         │
└──────────────────────────────────────────────────────────┘
```

### 1. Data Ingestion & Missing Data Imputation (`src/preprocessing/`)
* **Spatial Regridding (`ingest_and_regrid.m`)**: Interpolates coarse GRACE ($\sim 1^\circ$) and GLDAS ($\sim 0.25^\circ$) NetCDF grids onto a unified $0.0625^\circ$ mesh using bilinear interpolation.
* **DINEOF Imputation (`impute_grace_gaps_eof.m`)**: Missing months in GRACE data (e.g., gap between GRACE and GRACE-FO from July 2017 to May 2018) are reconstructed using Empirical Orthogonal Function (EOF) spatiotemporal decomposition:
  $$\mathbf{X} \approx \sum_{k=1}^{K} \lambda_k \mathbf{u}_k \mathbf{v}_k^T$$

### 2. Deep Learning Downscaling (`src/models/`)
* **Convolutional Autoencoder (CAE) (`build_downscaling_model.m`, `train_downscaling_model.m`)**: High-resolution spatial structural patterns from GLDAS land surface models are mapped to downscale coarse TWSA signals.
* **Custom Loss Function (`custom_loss_function.m`)**: Combines regional mass balance conservation with fine-scale spatial gradient matching:
  $$\mathcal{L} = \mathcal{L}_{\text{mass}} + \lambda_{\text{struct}} \cdot (\mathcal{L}_{\text{gradX}} + \mathcal{L}_{\text{gradY}})$$
  * $\mathcal{L}_{\text{mass}}$ ensures spatial average of downscaled pixels matches original coarse GRACE values.
  * $\mathcal{L}_{\text{struct}}$ matches horizontal/vertical spatial edges of downscaled TWSA with fine-scale hydrological proxies.

### 3. Vertical Signal Separation (`src/separation/`)
* **Groundwater Storage Isolation (`isolate_gws.m`)**:
  $$\text{GWS}(x,y,t) = \text{TWSA}_{\text{downscaled}}(x,y,t) - \text{GLDAS}_{\text{TotalWater}}(x,y,t)$$
  where $\text{GLDAS}_{\text{TotalWater}} = \text{Soil Moisture} + \text{Snow Water Equivalent} + \text{Canopy Water}$.
* **GWL Conversion (`convert_gws_to_gwl.m`)**:
  $$\text{GWL}(x,y,t) = \frac{\text{GWS}(x,y,t)}{S_y(x,y)}$$
  where $S_y$ is the Specific Yield of the unconfined/semi-confined aquifer system.

### 4. Hydro-Causal & Depletion Modeling (`src/analysis/`)
* **Transfer Function Noise (TFN) Model (`fit_tfn_model.m`)**: Models precipitation-driven recharge dynamics:
  $$\text{GWL}(t) = a \cdot \text{GWL}(t-1) + b \cdot P(t) + c \cdot P(t-1) + \epsilon(t)$$
* **Liang-Kleeman Information Flow (`liang_causal_flow.m`)**: Quantifies unidirectional causality (in nats per unit time) from Precipitation ($P \to \text{GWL}$) and Pumping ($W \to \text{GWL}$):
  $$T_{2 \to 1} = \frac{C_{11} C_{12} C_{2,d1} - C_{12}^2 C_{1,d1}}{C_{11}^2 C_{22} - C_{11} C_{12}^2}$$
  where $C_{ij}$ are covariance elements and $d1$ denotes Euler forward differences.
* **3D Depletion Funnel Mapping (`fit_3d_funnel.m`)**: Evaluates temporal linear trend slopes $\beta(x,y)$ across all pixels to identify spatial centers of maximum groundwater drawdown.

---

## Codebase Architecture & Workflow

```
GW_Funnel/code/
├── main_pipeline.m               # Master orchestrator script
├── setup_project_directories.m   # Initializes data/ and outputs/ directories
├── download_gldas.py             # Downloader script for GLDAS NC files
├── process_gldas.sh              # Shell script for GLDAS preprocessing
├── download_modis.py             # Downloader script for MODIS NDVI HDF files
├── process_modis.sh              # Shell script for MODIS NDVI GDAL preprocessing
├── download_srtm.py              # Downloader script for SRTM DEM tiles
├── process_srtm.sh               # Shell script for SRTM mosaicking & slope processing
├── data/                         # Input raw NetCDF files & processed arrays
│   ├── raw/
│   └── processed/
├── outputs/                      # Generated figures & CSV metric tables
│   ├── figures/
│   └── tables/
└── src/                          # Modular MATLAB & Python source files
    ├── preprocessing/
    │   ├── ingest_and_regrid.m
    │   ├── impute_grace_gaps_eof.m
    │   ├── create_continuous_grace.m
    │   └── download_aux_data.py
    ├── models/
    │   ├── build_downscaling_model.m
    │   ├── train_downscaling_model.m
    │   └── custom_loss_function.m
    ├── separation/
    │   ├── isolate_gws.m
    │   └── convert_gws_to_gwl.m
    ├── analysis/
    │   ├── fit_tfn_model.m
    │   ├── liang_causal_flow.m
    │   └── fit_3d_funnel.m
    └── visualization/
        └── generate_visualizations.m
```

---

## Installation & Setup

### Prerequisites
1. **MATLAB R2021b or newer**:
   * Deep Learning Toolbox
   * Image Processing Toolbox
   * Statistics and Machine Learning Toolbox
   * Parallel Computing Toolbox (recommended)
2. **Python Environment**:
   * Python 3.8+
   * Packages: `cdsapi`, `xarray`, `numpy`, `pandas`, `netCDF4`

### Installation Steps
1. Clone or extract the repository to your local path (e.g., `C:\SILIKA\GW_Funnel\code`).
2. Install Python requirements:
   ```bash
   pip install cdsapi xarray numpy pandas netcdf4
   ```
3. Update Python executable path in `main_pipeline.m` (line 15):
   ```matlab
   params.python_cmd = 'C:\path\to\your\python.exe';
   ```

---

## How to Run the Pipeline

Open MATLAB, navigate to `c:\SILIKA\GW_Funnel\code`, and execute:

```matlab
main_pipeline
```

### Operational Steps Executed:
1. **Directory Setup:** Initializes `data/raw/`, `data/processed/`, `outputs/figures/`, and `outputs/tables/`.
2. **Preprocessing:** Loads GRACE and GLDAS datasets, regrids to $0.0625^\circ$, and imputes temporal gaps using EOF.
3. **Deep Learning:** Constructs and trains the CAE downscaling model for 50 epochs using Adam optimizer.
4. **Signal Separation:** Subtracts non-groundwater storage components and converts GWS to GWL.
5. **Auxiliary Data Fetching:** Runs `download_aux_data.py` to retrieve ERA5 precipitation and PCR-GLOBWB pumping datasets (or generates synthetic fallbacks if APIs are unreachable).
6. **Hydro-Causal Analysis:** Calculates TFN coefficients, Liang Information Flow ($T_{P \to G}$ and $T_{W \to G}$), and depletion funnel coordinates.
7. **Visualization:** Saves output plots and summary metric tables in `outputs/`.

---

## Generated Outputs & Interpretation

All results are automatically exported to `outputs/`:

| Output File | Type | Description & Interpretation |
| :--- | :--- | :--- |
| `outputs/figures/mean_gwl_timeseries.png` | PNG Plot | **Regional GWL Anomaly Time Series:** Shows basin-average groundwater level trajectory over the baseline and analytical period. Upward/downward slopes indicate net recharge or persistent extraction. |
| `outputs/figures/funnel_params_map.png` | PNG Plot | **Depletion Funnel Summary Map:** Displays spatial trend values and highlights the grid index corresponding to maximum localized groundwater depletion rate ($\text{cm/month}$). |
| `outputs/figures/causal_links_summary.png` | PNG Plot | **Information Flow Distribution Histogram:** Visualizes the distribution of $T_{P \to G}$ (Precipitation $\to$ GWL) causality across the domain. Values $> 0$ indicate positive causal influence. |
| `outputs/tables/tfn_metrics.csv` | CSV Table | **TFN Model Parameters:** Contains fitted Auto-Regressive ($\text{AR}$) and lag response coefficients ($\text{P\_lag0}$, $\text{P\_lag1}$) governing precipitation recharge. |

---

## Current Shortcomings & Resolution Strategies

| Issue / Shortcoming | Impact | Resolution Strategy |
| :--- | :--- | :--- |
| **1. 1D Spatial Averaging in Causality & TFN** | `liang_causal_flow.m` and `fit_tfn_model.m` collapse 3D grids into single 1D basin averages, losing spatial micro-patterns. | Implement spatial 2D matrix loops (using `parfor`) to generate pixel-wise 2D maps of $T_{P \to G}(x,y)$ and $T_{W \to G}(x,y)$. |
| **2. Scalar Specific Yield Assumption ($S_y = 0.1$)** | Assuming homogeneous $S_y$ over-simplifies complex alluvial hydrogeology in West Bengal. | Ingest a 2D spatially distributed lithology/hydrogeological $S_y$ map derived from CGWB well logs. |
| **3. Single-Predictor Downscaling** | CAE input currently uses only GLDAS total water as a structural guide. | Stack multi-spectral predictors into input tensor: $SM$, $SWE$, $CW$, ERA5 Precipitation, MODIS NDVI, and SRTM DEM. |
| **4. Simplified Funnel Center Metric** | `fit_3d_funnel.m` simply selects the single grid cell with minimum trend. | Fit an explicit 3D Inverted Gaussian Surface ($z(x,y) = -A \exp(-\dots)$) using non-linear least squares optimization (`lsqcurvefit`). |
| **5. Synthetic Aux Data Fallback** | If `cdsapi` is unconfigured, synthetic dummy data is generated for ERA5/Pumping. | Set up CDS API keys (`.cdsapirc`) and configure direct OPeNDAP links for real observations. |
