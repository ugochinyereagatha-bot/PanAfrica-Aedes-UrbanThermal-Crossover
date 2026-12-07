# PanAfrica-Aedes-UrbanThermal-Crossover
Reproducible R pipeline for Aedes aegypti urban-thermal vectorial capacity (AVCI), Malaria-to-Aedes thermal crossover, counterfactual attribution, routine YFV shielding thresholds, and CMIP6 projections across 39 Sub-Saharan African countries (2000–2060).

# Pan-African Aedes aegypti Urban–Thermal Expansion, Malaria-to-Aedes Crossover & Multi-Model Forecasting (2000–2060)

[![License: MIT](https://shields.io)](LICENSE)
[![Language: R](https://shields.io)](https://r-project.org)

## Overview
This repository contains the complete, reproducible R statistical, biophysical, and counterfactual modeling pipeline for:

> **Okafor, U. A. (2026).** *Urban Thermal Expansion, Malaria-to-Aedes Ecological Crossover, Routine Immunization Shielding, and Mechanistic–Machine Learning Forecasting of Aedes aegypti Arbovirus Epidemics Across Sub-Saharan Africa (2000–2060).* Department of Climate Change and Education (WASCAL), University of The Gambia.

## Repository Contents
* `PanAfrica_Aedes_UrbanThermal_Pipeline.R` — Self-contained R script that programmatically retrieves WHO Global Health Observatory (`GHO`) *Aedes* arbovirus surveillance (`WHS3_50`) and routine Yellow Fever Vaccine (`YFV`) immunization coverage (`VACCINECOVERAGE_YFV`), World Bank urban population trajectories (`SP.URB.TOTL.IN.ZS`), and daily NASA POWER satellite meteorology (`1999–2024`), computes the biophysical *Aedes aegypti* Urban–Thermal Vectorial Capacity Index (`AVCI`) and Malaria-to-*Aedes* Thermal Crossover Ratio, estimates bivariate tensor-product surfaces and counterfactual warming/urbanization attributions, benchmarks five forecasting models on a polar Taylor diagram, and generates CMIP6 multi-scenario projections (`SSP1-2.6`, `SSP2-4.5`, `SSP5-8.5`) and 2050 adaptation priority rankings (`Tables 1–6`, `Supplementary Table S1`, and `Figures 1–9`).

## Open Data Sources
1. **WHO Global Health Observatory (GHO) API:** Indicators `WHS3_50` (reported yellow fever cases) and `VACCINECOVERAGE_YFV` (routine infant YFV immunization coverage, %).
2. **World Bank World Development Indicators (WDI) API:** Indicator `SP.URB.TOTL.IN.ZS` (urban population share, %).
3. **NASA POWER Daily Satellite Reanalysis:** Retrieved via `nasapower` (`T2M`, `PRECTOTCORR`, `GWETROOT`).
4. **GADM & WorldClim v2.1 / CMIP6:** Spatial boundaries via `geodata` and mid-century SSP projections.

## Citation & Contact
**Dr. Ugochinyere Agatha Okafor, PhD**  
Department of Climate Change and Education (WASCAL), University of The Gambia, Kanifing, The Gambia  
ORCID: [0009-0007-7788-6929](https://orcid.org) | Email: ugochinyereagatha@gmail.com

