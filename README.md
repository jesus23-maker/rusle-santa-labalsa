# Soil erosion in the Santa River basin upstream of La Balsa (Peru): USLE/RUSLE in Google Earth Engine

Code and derived data for the manuscript *"Formulation uncertainty, paraglacial terrain and mining legacies in water erosion of a deglaciating high-Andean basin: the Santa River upstream of La Balsa (Áncash, Peru)"* (Jesús Aranda, D. R., under review in *Journal of Hydrology: Regional Studies*, manuscript EJRH-D-26-05500, revision 1 submitted 14 December 2026).

Version 1.2 accompanies revision 1 of the manuscript. Concept DOI (always resolves to the latest version): https://doi.org/10.5281/zenodo.23901546

## Contents

| Path | Description |
| --- | --- |
| `notebook/RUSLE_Santa_LaBalsa.ipynb` | Google Colab notebook. Delineates the basin, computes R (4 equations), K, LS (3 formulations), C and P in Google Earth Engine, runs the sensitivity matrix, elevation-belt and deglaciated-terrain analyses, sediment yield and the CHIRPS–gauge comparison. |
| `data/layers/*.png` | Georeferenced RGBA layers exported from Earth Engine (EPSG:4326; bounds in `meta.json`): erosion classes (USLE, RUSLE, RUSLE-MB, RUSLE 2017), hotspots (P90), glaciers 1987–1991 and 2023–2024, deglaciated terrain, R, K, LS, C and drainage network. |
| `data/layers/meta.json` | Layer bounds, P90 threshold, basin polygon, outlet and the mining-legacy records with RUSLE metrics in a 500 m buffer. |
| `scripts/01_decode_layers.py` | Converts the class and hotspot layers into arrays. |
| `scripts/02_permutation_test.py` | Permutation tests (basin-wide and 2–10 km block displacement of former mining units; 5,000 replicates each). |
| `scripts/03b_permutation_stratified.py` | Third permutation test, each site against a random pixel of its own elevation–slope stratum (5,000 replicates). Needs `results/dem_grid.npz`. |
| `scripts/04_dem_grid.py` | Downloads Copernicus GLO-90 tiles and computes elevation and slope on the layer grid. |
| `scripts/05_chirps_monthly.py` | Reads monthly CHIRPS (1995–2024) over the basin from the public cloud-optimised GeoTIFFs. |
| `scripts/06_annual_rusle.py` | Annual RUSLE soil loss by hydrological year (September–August) from year-specific R₄. |
| `scripts/07_validation_santa.py` | Validation against measured annual loads at Santa station (Morera, 2010): r, ρ, PBIAS, NSE, erosivity exponent. |
| `scripts/08_connectivity_index.py`, `09_sdr_connectivity_eval.py` | Index of connectivity (Borselli et al., 2008; Cavalli et al., 2013) and connectivity-based delivery ratio (Vigiak et al., 2012; InVEST defaults). |
| `scripts/10_loocv_montecarlo.py` | Leave-one-out cross-validation and Monte Carlo uncertainty analysis. |
| `scripts/11_labalsa_outlet_load.py` | Outlet load at La Balsa for 1975–1980 from operator concentrations and discharges. |
| `scripts/12_figure5.py` | Figure 5 (validation). |
| `notebook/earth_engine_annual_rusle.py` | Earth Engine version of the annual calculation, pixel by pixel at 30 m. |
| `data/external/*.csv` | Public data compiled for the study (see `FUENTES.md`). |
| `scripts/03_figures.py` | Reproduces the study-area, factor, model and mining-legacy maps (see figure correspondence below). |
| `scripts/14_uncertainty_partition_and_bootstrap.py` | **New in v1.2.** Fisher confidence interval of the annual correlation, bootstrap (20,000 resamples) and leave-one-out of the yield–erosivity exponent, and Monte Carlo partition (200,000 draws) of yield uncertainty into formulation, parameter and input-data components (Table 11 of the revised manuscript). Output: `results/uncertainty_and_exponent.json`. |
| `results/Figure2_methodology_flowchart.png` | **New in v1.2.** Study-design flowchart (Figure 2 of the revised manuscript). |
| `results/perm_results.json` | Output of the permutation tests. |

## How to run

1. Open the notebook in Google Colab, set `PROJECT_ID` to your Earth Engine project and run all cells (an Earth Engine account is required).
2. For the statistical test and figures (no Earth Engine needed):

```bash
pip install numpy pillow matplotlib scipy rasterio pyproj pysheds
python scripts/01_decode_layers.py
python scripts/02_permutation_test.py
python scripts/03_figures.py
python scripts/04_dem_grid.py
python scripts/03b_permutation_stratified.py
# validation (needs rasterio, scipy, pyproj, pysheds)
python scripts/05_chirps_monthly.py
python scripts/06_annual_rusle.py
python scripts/07_validation_santa.py
python scripts/08_connectivity_index.py
python scripts/09_sdr_connectivity_eval.py
python scripts/10_loocv_montecarlo.py
python scripts/11_labalsa_outlet_load.py
python scripts/12_figure5.py
python scripts/14_uncertainty_partition_and_bootstrap.py   # v1.2, needs numpy and scipy only
```

All scripts are run from the repository root.

Random seed: 20261030. Results may differ in the third decimal if the seed is changed.

## Figure correspondence with the revised manuscript (R1)

| File in `results/` | Figure in R1 |
| --- | --- |
| `Figure1_study_area.png` | Figure 1 |
| `Figure2_methodology_flowchart.png` | Figure 2 (new) |
| `Figure2_factors.png` | Figure 3 |
| `Figure3_models.png` | Figure 4 |
| `Figure5_validation.png` | Figure 5 |
| `Figure4_mining_legacies.png` | Figure 6 |

File names are kept from v1.1 so that earlier links do not break.

## Version history

- **1.2.0 (14 December 2026)** – revision 1: uncertainty partition and bootstrap script (14), its results, study-design flowchart, figure correspondence table.
- **1.1.0 (31 October 2026)** – independent validation (Santa station 2002–2009, La Balsa 1975–1980), connectivity-based SDR, Monte Carlo, stratified permutation test.
- **1.0.0** – initial release.

## Data sources

CHIRPS (Funk et al., 2015), SoilGrids 2.0 (Poggio et al., 2021), NASADEM (NASA JPL, 2020), MERIT Hydro (Yamazaki et al., 2019), HydroBASINS (Lehner and Grill, 2013), Sentinel-2 and Landsat 5 (ESA/USGS), ESA WorldCover v200 (Zanaga et al., 2022) and the national inventory of mining legacies (MINEM, via INGEMMET Geocatmin, accessed 9 October 2026). Only location and classification attributes of the mining legacies are redistributed here.

## License

Code: MIT. Derived data: CC BY 4.0.

## Citation

See `CITATION.cff`.
