# Greater Kafue Ecosystem Connectivity Analysis

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

**Author:** Gift Mulenga  
**Institution:** Copperbelt University, Department of Plant and Environmental Sciences  
**Date:** 2024-2025

## Overview

This repository contains analytical workflows for assessing landscape connectivity in the Greater Kafue Ecosystem (GKE), Zambia. The analysis supports research on habitat fragmentation and conservation planning across Kafue National Park and nine surrounding Game Management Areas (GMAs).

## Research Context

The Greater Kafue Ecosystem spans approximately 66,000 km² and represents one of Africa's largest contiguous protected area complexes. This analytical framework examines:

- **Temporal changes in landscape connectivity** (1984-2024)
- **Corridor identification** using circuit theory
- **Habitat patch importance** for connectivity maintenance
- **Fragmentation metrics** aligned with FRAGSTATS methodology

## Repository Structure

```
gke_connectivity_analysis/
│
├── notebooks/
│   ├── 01_circuitscape_connectivity_analysis.ipynb   # Main Circuitscape workflow
│   ├── 02_convert_asc_to_tif.ipynb                   # ASC to GeoTIFF conversion
│   ├── 03_align_rasters.ipynb                        # Raster alignment utility
│   ├── 04_connectivity_visualization.ipynb           # Visualization and analysis
│   └── 05_conefor_iic_analysis.ipynb                 # IIC connectivity metrics
│
├── scripts/
│   ├── 01_run_circuitscape_90m.jl                    # Julia Circuitscape runner
│   └── 07_fragmentation_analysis.R                   # R fragmentation metrics
│
└── README.md
```

## Analysis Workflow

### 1. Circuit-Theory Connectivity Analysis

The Circuitscape analysis models wildlife movement potential using electrical circuit theory:

1. **Resistance Surface Creation** - Land cover classes are assigned resistance values based on species movement ecology
2. **Source/Target Definition** - Kafue National Park serves as the current source; GMA boundaries as ground nodes
3. **Current Flow Modeling** - Circuitscape calculates current density across the landscape
4. **Pinch-Point Identification** - High current density areas indicate critical movement bottlenecks

### 2. Graph-Theory Connectivity Analysis (Conefor/IIC)

The Integral Index of Connectivity (IIC) analysis provides complementary metrics:

- **dIIC Fractionation** - Decomposes patch importance into intra-patch, flux, and connector components
- **varIIC by GMA** - Quantifies connectivity contribution by management unit
- **Multi-distance Analysis** - Tests connectivity at 500m, 1000m, and 2000m dispersal thresholds

### 3. Landscape Fragmentation Analysis

FRAGSTATS-equivalent metrics computed in R:

- Number of Patches (NP) and Patch Density (PD)
- Mean Patch Area and Largest Patch Index (LPI)
- Edge Density and Total Edge
- Effective Mesh Size (MESH) and Aggregation Index (AI)

## Software Requirements

### Python Environment
```bash
pip install numpy rasterio geopandas matplotlib scipy pandas shapely joblib
```

### Julia (for Circuitscape)
1. Install Julia from https://julialang.org/downloads/ (version 1.10+)
2. Install Circuitscape:
```julia
using Pkg
Pkg.add("Circuitscape")
```

### R Environment
```r
install.packages(c("landscapemetrics", "terra", "sf", "dplyr", 
                   "tidyr", "ggplot2", "readr", "Kendall", "broom"))
```

## Usage

### Quick Start

1. **Configure paths** in each notebook/script to match your data locations
2. **Run Circuitscape analysis**:
   ```bash
   jupyter notebook notebooks/01_circuitscape_connectivity_analysis.ipynb
   ```
3. **Convert outputs** (if ASC format):
   ```bash
   jupyter notebook notebooks/02_convert_asc_to_tif.ipynb
   ```
4. **Align rasters** for temporal comparison:
   ```bash
   jupyter notebook notebooks/03_align_rasters.ipynb
   ```
5. **Visualize and analyze** results:
   ```bash
   jupyter notebook notebooks/04_connectivity_visualization.ipynb
   ```

### Running Julia Circuitscape Directly

For large rasters (90m resolution), run Circuitscape in Julia directly:

```powershell
cd "path/to/output/connectivity_analysis"
julia scripts/01_run_circuitscape_90m.jl
```

### Running R Fragmentation Analysis

```r
source("scripts/07_fragmentation_analysis.R")
```

## Input Data Requirements

| Data | Format | Description |
|------|--------|-------------|
| Land cover classification | GeoTIFF | Multi-class raster (30m or 90m resolution) |
| KNP boundary | Shapefile | Kafue National Park polygon |
| GMA boundaries | Shapefile | Game Management Area polygons |

### Land Cover Classes

| Class | Description | Resistance Value |
|-------|-------------|------------------|
| 1 | Forest | 1 (lowest) |
| 2 | Grassland/Wetland | 2 |
| 3 | Cropland | 50 |
| 4 | Built-up | 100 |
| 5 | Bare land | 30 |
| 6 | Water | 500 (highest) |

## Key Outputs

### Circuitscape Outputs
- `*_cum_curmap.tif` - Cumulative current density map
- `*_voltmap.tif` - Voltage map
- Pinch-point CSV with coordinates and current ratios

### IIC/Conefor Outputs
- Patch-level dIIC fractions
- GMA-level varIIC statistics
- Component analysis summaries

### Fragmentation Outputs
- Class-level metrics by year
- Natural habitat trend analysis
- GMA comparison tables
- Publication-ready figures

## Citation

If you use this code in your research, please cite:

```
Mulenga, G. (2025). Habitat Loss and Conservation Planning in the Greater Kafue 
Ecosystem: A Multi-Method Connectivity Analysis. MSc Thesis, Copperbelt University.
```

## References

- McRae, B.H., et al. (2008). Using circuit theory to model connectivity in ecology. *Ecology*, 89(10), 2712-2724.
- Saura, S., & Pascual-Hortal, L. (2007). A new habitat availability index to integrate connectivity in landscape conservation planning. *Landscape Ecology*, 22(6), 889-903.
- McGarigal, K., & Marks, B.J. (1995). FRAGSTATS: spatial pattern analysis program for quantifying landscape structure. *USDA Forest Service General Technical Report PNW-GTR-351*.

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contact

Gift Mulenga  
Department of Plant and Environmental Sciences  
Copperbelt University, Zambia
