# Hydrogeology Portfolio — Ghana Groundwater Systems
### MODFLOW Contaminant Plume Modelling · Hydrogeochemical Analysis · Irrigation Quality Assessment

**Joexy1286**  

 [Reservoir Geology Portfolio](https://github.com/Joexy1286/reservoir-geology-portfolio) · [CO₂ Mineralisation Portfolio](https://github.com/Joexy1286/co2-mineralisation-phreeqc)

---

## Overview

This repository presents two interconnected groundwater studies conducted in Ghana, combining field hydrogeology, numerical modelling, and hydrogeochemical analysis. The work underpins two peer-reviewed publications and demonstrates a complete applied hydrogeology workflow from field data collection through to water quality assessment and groundwater resource management recommendations.

**Publications:**
1. Hydrogeochemical evaluation of groundwater quality in Voltaian aquifers, Kintampo South District, Ghana → [doi.org/10.1016/j.hydres.2024.09.001](https://doi.org/10.1016/j.hydres.2024.09.001)
2. Groundwater quality, pollution sources, and health risk assessment, Atiwa West, Ghana → [doi.org/10.1016/j.jafrearsci.2026.106029](https://doi.org/10.1016/j.jafrearsci.2026.106029)

---

## Study Areas

### Study 1 — Atiwa West Mining District (MODFLOW Plume Modelling)
A contaminant plume evolution study using MODFLOW groundwater flow modelling across a 56-well network (44 domestic wells + 12 monitoring boreholes) in a mining-dominated catchment in Ghana. The model simulates groundwater abstraction and contaminant transport over 3-year time steps (365, 730, 1095 days) to assess plume migration risk to domestic water sources.

### Study 2 — Kintampo South District (Hydrogeochemistry)
Hydrogeochemical characterisation of 22 groundwater samples from the Voltaian sedimentary aquifer system in the Bono East Region. The study applies Piper diagram classification, multivariate statistics (PCA, cluster analysis, Spearman correlation), PHREEQC mineral saturation modelling, and irrigation quality indices (SAR, Na%, MR, Wilcox).

---

## Workflow

```
STUDY 1 — MODFLOW PLUME MODELLING
Field survey → GPS coordinates → Borehole logging → Pumping tests
       │
       ▼
MODFLOW input: 56 wells, pumping rates (m³/s), time periods (365–1095 days)
       │
       ▼
IDW interpolation → Contaminant plume mapping → 3-year temporal evolution
       │
       ▼
Risk assessment: plume extent, abstraction volumes, vulnerable well identification

STUDY 2 — HYDROGEOCHEMISTRY
Field sampling (22 boreholes) → Lab analysis (major ions, EC, pH, TDS)
       │
       ▼
Piper diagram → Water type classification (Na-HCO₃-Cl, K-SO₄-HCO₃)
       │
       ▼
PCA + Hierarchical cluster analysis → Hydrochemical controls identification
       │
       ▼
Spearman correlation matrix → Ion source attribution
       │
       ▼
PHREEQC → Mineral saturation indices
       │
       ▼
Irrigation indices: SAR, Na%, MR, Wilcox → Water management recommendations
```

---

## Key Results

### MODFLOW Plume Analysis
| Parameter | Value |
|---|---|
| Total wells | 56 (44 HDW domestic + 12 MBH monitoring) |
| Simulation period | 1–3 years (365–1095 days) |
| Peak pumping rate | 3.41 m³/s (MBH 12) |
| Total abstraction Year 1 | ~56.6 m³/s aggregate |
| Plume expansion | Progressive southward migration over 3 years |
| Well depth range | 0.3–8.1 m (shallow unconfined aquifer) |

### Hydrogeochemistry — Kintampo South
| Parameter | Range | Mean | WHO Limit |
|---|---|---|---|
| pH | 5.11–8.21 | 5.74 | 6.5–8.5 |
| EC (µS/cm) | 9.27–173.98 | 47.83 | 2500 |
| TDS (mg/L) | 9.08–170.50 | 46.87 | 500 |
| K⁺ (mg/L) | 0.2–61.0 | 6.32 | 200 |
| HCO₃⁻ (mg/L) | 2.0–237.8 | 27.76 | — |
| SAR | 1.4–14.8 | — | <10 = excellent |
| Magnesium Ratio | 9.6–98.6% | 64.5% | <50% = suitable |

**Dominant water types:** Na-HCO₃-Cl and K-SO₄-HCO₃  
**Primary controls:** Silicate weathering, atmospheric precipitation, ion exchange, agricultural inputs  
**Irrigation suitability:** Mostly excellent–good for SAR; 64% unsuitable by MR criterion

---

## Figures

### Figure 1 — MODFLOW Contaminant Plume Evolution
*Three time steps showing progressive plume migration and abstraction intensity*

![MODFLOW plume](figures/01_modflow_plume_evolution.png)

**Reading the figure:** Each panel shows spatial distribution of pumping intensity across the well network, colour-coded from low (yellow) to high (red) relative concentration. Domestic wells (HDW, circles) and monitoring boreholes (MBH, triangles) are plotted with size proportional to pumping rate. The dashed red polygon marks the convex hull of the high-abstraction zone — the primary plume influence area — which expands measurably from Year 1 to Year 3.

---

### Figure 2 — Piper Diagram
*Hydrogeochemical facies classification of 22 groundwater samples, Kintampo South*

![Piper diagram](figures/02_piper_diagram.png)

**Reading the figure:** Three clusters are identified by hierarchical cluster analysis and projected onto the standard Piper trilinear diagram. Cation triangle (left) shows K⁺+Na⁺ dominance. Anion triangle (right) shows HCO₃⁻ dominance with variable SO₄²⁻. Diamond (centre) classifies samples into Na-HCO₃-Cl and K-SO₄-HCO₃ water types — consistent with silicate weathering in the Voltaian formation and agricultural inputs.

---

### Figure 3 — Multivariate Statistical Analysis
*PCA biplot and Spearman correlation matrix*

![Multivariate statistics](figures/03_multivariate_statistics.png)

**Reading the figure:**
- **PCA biplot (left):** PC1 (38.3% variance) is loaded by EC, TDS, K⁺, Mg²⁺, HCO₃⁻, F⁻ — indicating mineral dissolution control. PC2 (20.3% variance) loads on pH and SO₄²⁻ — indicating agricultural and volcanic inputs. Clusters separate clearly along PC1.
- **Spearman correlation (right):** Strong correlations (r ≥ 0.70) annotated. EC–TDS (r≈1.00), K⁺–Mg²⁺ (r=0.93), K⁺–HCO₃⁻ (r=0.88) confirm mineral dissolution as the primary hydrochemical driver.

---

### Figure 4 — Irrigation Quality & Pumping Analysis
*Wilcox diagram, SAR, Magnesium Ratio, pumping evolution, and depth-rate relationship*

![Irrigation and pumping](figures/04_irrigation_pumping_analysis.png)

**Reading the figure:**
- **Wilcox diagram (top left):** Majority of samples plot in excellent–good zone (EC < 250 µS/cm, Na% < 60%), indicating general suitability for irrigation.
- **SAR (top centre):** All samples < 10 — classified as excellent for irrigation by Richards (1954).
- **Magnesium Ratio (top right):** 36% of samples suitable (MR < 50%); 64% unsuitable — elevated Mg²⁺ from dolomite dissolution limits irrigation applicability in portions of the district.
- **Pumping evolution (bottom left):** Total HDW abstraction doubles from Year 1 to Year 2 and triples by Year 3, indicating progressive aquifer stress in the mining district.
- **Depth vs rate (bottom right):** No strong depth-rate correlation in shallow domestic wells (0.3–8.1 m) — pumping is demand-driven rather than depth-limited.

---

## Methods

### MODFLOW Simulation Parameters
| Parameter | Value |
|---|---|
| Well network | 56 wells (HDW + MBH) |
| Time steps | 365 / 730 / 1095 days |
| Pumping input | m³/s per well (field-measured) |
| Spatial interpolation | Inverse Distance Weighting (IDW) |
| Coordinate system | WGS84 (Lat/Lon decimal degrees) |

### Hydrogeochemical Methods
| Method | Application |
|---|---|
| Piper diagram | Water type classification |
| Gibbs diagram | Hydrogeochemical mechanism identification |
| PCA (varimax rotation) | Variance decomposition, source attribution |
| Hierarchical cluster analysis | Sample grouping |
| Spearman correlation | Ion relationship quantification |
| PHREEQC | Mineral saturation indices |
| SAR, Na%, MR, Wilcox | Irrigation suitability assessment |

---

## Repository Structure

```
hydrogeology-portfolio/
├── README.md
├── figures/
│   ├── 01_modflow_plume_evolution.png    # 3-year plume temporal evolution
│   ├── 02_piper_diagram.png              # Hydrogeochemical facies
│   ├── 03_multivariate_statistics.png    # PCA biplot + Spearman correlation
│   └── 04_irrigation_pumping_analysis.png # Irrigation indices + pumping
├── scripts/
│   └── build_portfolio.py               # Full Python workflow
└── data/
    ├── One_Year.xlsx                     # MODFLOW Year 1 pumping data
    ├── Two_Years.xlsx                    # MODFLOW Year 2 pumping data
    ├── Three_Years.xlsx                  # MODFLOW Year 3 pumping data
    └── hydrogeochemistry_summary.csv     # Computed statistics
```

---

## Dependencies

```bash
pip install numpy pandas matplotlib scipy scikit-learn openpyxl
```

---

## Field Context

This work was conducted during professional practice as a Hydrogeologist at **CSIR–Water Research Institute, Accra** and through consulting work with **Magtran Consulting Company, Tamale**, both operating under Community Water and Sanitation Agency (CWSA) mandates. Field activities included borehole supervision, geophysical surveys (ERT, EM), pumping tests, and water quality sampling across 12 communities in northern and southern Ghana.

---

## Related Repositories

- [reservoir-geology-portfolio](https://github.com/Joexy1286/reservoir-geology-portfolio) — Petrophysical well log analysis and CCS storage assessment (Norwegian North Sea analogue)
- [co2-mineralisation-phreeqc](https://github.com/Joexy1286/co2-mineralisation-phreeqc) — PHREEQC reactive transport modelling of CO₂ mineralisation in basalt systems (MSc thesis)
- [tunnel-geotechnical-feasibility](https://github.com/Joexy1286/tunnel-geotechnical-feasibility) — Geological-geotechnical feasibility study, Kornelimünster–Friesenrath, NRW

---

*Hydrogeochemical data parameterised from published research. MODFLOW pumping data from field survey. All analysis reproducible from this repository.*
