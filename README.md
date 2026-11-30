# UConn MODFLOW Lab

**Author:** Lijing Wang (lijing.wang@uconn.edu), University of Connecticut

Co-authored with Claude ;)

A progressive series of Jupyter notebooks for MODFLOW 6 groundwater modeling with FloPy. It has two parts: a **toy model** (a 3-layer box with a flat land surface) to learn the workflow, and a **real model** of the UConn Forest (Fenton River) catchment, from a simple layered version up to a data-driven steady-state and transient model.

* **ERTH 4735, Introduction to Groundwater Hydrology:** notebooks 00 to 02 (toy model) and `UConn_Forest/05a` (simple layered Fenton model).
* **ERTH 4750, Machine Learning and Numerical Modeling for Hydrology:** notebooks 00 and `UConn_Forest/03` to `06` (data-driven model).

---

## Notebooks

**Setup**

| # | Notebook | Key concepts |
|---|---|---|
| 00 | `00_MODFLOW_Installation` | Compile mf6 from source with `mfpymake`; save to Google Drive |

**Part 1: Toy model (3 layers, flat land surface)**

| # | Notebook | Key concepts |
|---|---|---|
| 01 | `01_Toy_Steady_State` | Structured grid, CHD, RCH, FloPy basics |
| 02 | `02_Toy_Calibration` | Manual calibration against observed water tables |

**Part 2: UConn Forest (Fenton River watershed)**

| # | Notebook | Key concepts |
|---|---|---|
| 03 | `UConn_Forest/03_Steady_State_Simple_Layers` | Real DEM, 3 uniform layers (soil, till, bedrock), stream drains, calibration to one well, recharge scenario |
| 04 | `UConn_Forest/04_Model_Input_Data_Prep` | USGS 3DEP DEM, NHDPlus, SSURGO, GLHYMPS, SoilGrids BDTICM |
| 05 | `UConn_Forest/05_Baseflow_Separation` | Eckhardt (2008) recursive filter, BFI, USGS NWIS download, recharge |
| 06 | `UConn_Forest/06_Steady_State_MODFLOW` | Spatially variable K and Sy, DRN surface drain, Newton solver |
| 07 | `UConn_Forest/07_Transient_MODFLOW` | STO, UZF unsaturated zone ET, monthly stress periods, ATS |

---

## Repository Structure

```
UConn_MODFLOW_Lab/
├── 00_MODFLOW_Installation.ipynb       # Install and compile MODFLOW 6
├── 01_Toy_Steady_State.ipynb           # Part 1: toy model, flat surface, 3 layers
├── 02_Toy_Calibration.ipynb            # Part 1: calibration concepts
└── UConn_Forest/                       # Part 2: real watershed
    ├── 03_Steady_State_Simple_Layers.ipynb  # Simple 3-layer model on the real DEM
    ├── fenton_modflow.py               # Helper code used by 03
    ├── 04_Model_Input_Data_Prep.ipynb  # Download all spatial inputs
    ├── 05_Baseflow_Separation.ipynb    # Eckhardt baseflow filter and recharge
    ├── 06_Steady_State_MODFLOW.ipynb   # Data-driven steady-state model
    ├── 07_Transient_MODFLOW.ipynb      # Monthly transient model with UZF
    ├── UConn_Forest_boundary.shp       # Watershed boundary (+ .shx .dbf .prj .cpg .qmd)
    ├── pumping_well.shp                # Hypothetical pumping well (+ .shx .dbf .prj .cpg)
    ├── HBV_inputs_UConn_Forest/        # Climate data (P, T, PET)
    │   ├── inputPrecipTemp.csv         # Daily precipitation and temperature
    │   └── inputMonthlyTempEvap.csv    # Monthly mean T and PET
    └── model_inputs/                   # Pre-processed 10 m rasters and vectors
        ├── dem_10m.tif                 # USGS 3DEP DEM (UTM Zone 18N)
        ├── soil_ksat.tif               # Saturated K [m/s], SSURGO
        ├── soil_Sy.tif                 # Specific yield, SSURGO
        ├── soil_porosity.tif           # Total porosity, SSURGO
        ├── soil_depth_m.tif            # Soil profile depth [m], SSURGO
        ├── depth_to_bedrock_m.tif      # Depth to bedrock [m], SoilGrids BDTICM
        ├── regolith_glhymps.shp        # Regolith K and porosity, GLHYMPS
        ├── soil_ssurgo.shp             # SSURGO soil polygons
        ├── soil_ssurgo_table.csv       # SSURGO map unit properties
        └── streams_nhd.shp             # NHDPlus V2 stream network
```

---


## Getting Started on Google Colab

### 1. Install MODFLOW 6 (one-time)
Run **`00_MODFLOW_Installation.ipynb`** to compile `mf6` and save it to your Google Drive at `/content/drive/MyDrive/mf6`.

### 2. Clone this repository into Google Drive
Open a Colab notebook, mount your Drive, then clone directly into it:

```python
from google.colab import drive
drive.mount('/content/drive')
```

```bash
!git clone https://github.com/lijingwang/UConn_MODFLOW_Lab \
    /content/drive/MyDrive/MODFLOW_Lab
```

This places all notebooks and small data files at:
```
/content/drive/MyDrive/MODFLOW_Lab/UConn_Forest/
```


### 3. Download large data files separately (not in this repo)
Two datasets are too large for GitHub and must be downloaded and placed manually inside `UConn_Forest/`:

| Dataset | Target path (in Drive) | Size | Download |
|---|---|---|---|
| GLHYMPS 2.0 | `UConn_Forest/GLHYMPS/GLHYMPS.shp` | **~6.6 GB** | [Scholars Portal Dataverse](https://doi.org/10.5683/SP2/TTJNIU) |
| SoilGrids BDTICM | `UConn_Forest/SoilGrids/BDTICM_M_250m_ll.tif` | **~7.9 GB** | [BNU GlobalChange](http://globalchange.bnu.edu.cn/research/dtb.jsp) |

> **Tip:** These are global datasets. Download them once to your local machine, then upload to Google Drive if you use Google Colab to run MODFLOW(https://www.google.com/drive/download/). 


If you would like to access the predownloaded datasets GLHYMPS.shp or BDTICM_M_250m_ll.tif I prepared, you can go to [this Google Drive folder](https://drive.google.com/drive/folders/1Q9vK35vvwKqqdtFd7s6tAXwKMx_j7zKf?usp=sharing), download them and uplaod to your Google Drive folder. 


### 4. Run notebooks in order
Each notebook begins with a **Google Colab setup cell** that mounts your Drive and sets the working directory automatically. Run that cell first, then proceed in order: 00, 01, 02, 03 for ERTH 4735, and 00, 04, 05, 06, 07 for ERTH 4750.

---

## Dependencies

All notebooks install required packages at runtime. Key packages:

```
flopy          # MODFLOW 6 Python interface
rasterio       # raster I/O
rioxarray      # xarray + rasterio
geopandas      # vector I/O
sfrmaker       # streamflow routing package builder
py3dep         # USGS 3DEP DEM download
pynhd          # NHDPlus stream network download
dataretrieval  # USGS NWIS data download
baseflow       # Eckhardt baseflow filter
```

---

## What Is Excluded from This Repository

The following are **not** tracked by git (see `.gitignore`):

- `GLHYMPS/` and `SoilGrids/`: large raw data files (download separately)
- `ERTH4750_SS_DataDriven/` and `ERTH4750_TR_DataDriven/`: binary model output (`.hds`, `.cbc`, etc.)
- `mf6` executable: compiled separately in notebook 00

---

## References

- Gleeson et al. (2014); Huscroft et al. (2018): GLHYMPS 2.0 global hydrogeology
- Eckhardt (2008): recursive digital filter for baseflow separation
- Niswonger et al. (2011): MODFLOW-NWT unsaturated zone flow package (UZF)
- Langevin et al. (2017): MODFLOW 6 documentation
- USGS 3DEP: [https://www.usgs.gov/3d-elevation-program](https://www.usgs.gov/3d-elevation-program)
- SSURGO: [https://www.nrcs.usda.gov/resources/data-and-reports/ssurgo](https://www.nrcs.usda.gov/resources/data-and-reports/ssurgo)
