# Figure 2 — Environment

Independent, unassembled panels for the frozen final panel: 1,505 chickens, 84 environmental groups and 34 spatial blocks. Each group has equal weight; the 1,505 chickens are not treated as independent climate observations. Group representative points are not actual sampling GPS coordinates. Climate maps depict climate variables, not ecological suitability.

## Panels and captions

- **A** (`A_bio3`, `A_bio15`, `A_bio18`, `A_wind`, `A_srad`): WorldClim 2.1, 1970–2000, 5 arc-minute climate surfaces and 84 representative points, on a common geographic longitude/latitude extent. Colour scales are clipped at the global 2nd and 98th percentiles for readability; the extended colourbar indicates values beyond the endpoints. Thin boundaries show Chinese provinces where available. BIO3 is isothermality (index); BIO15 precipitation seasonality (CV, %); BIO18 precipitation of the warmest quarter (mm); WIND annual mean wind speed (m/s); SRAD annual mean solar radiation (W/m²).
- **B** (`B_raincloud`): Group-level observations, half-density, box and whiskers for each variable on its original scale. Points are horizontally jittered for visibility; each point is one of 84 groups.
- **C** (`C_pearson`): Lower-triangular Pearson correlations across equally weighted groups. Spearman correlations are supplied as data only.
- **D** (`D_vif`): Variance inflation factors for the five climate variables only, from the frozen group summary. The dashed line marks VIF = 5.
- **E** (`E_extremes`): Three lowest and three highest environmental groups for each variable. This describes environmental gradients without selection-signal analysis or significance inference. No reliable group-to-breed or region names were available in the permitted input files.

Each output is provided as a 600 dpi PNG and a PDF. The map style and provincial boundary data are adapted from [Figures/fig2_environment](https://github.com/issacjohn9955-max/Figures/tree/main/fig2_environment); map colour and representative-point styling also draw on Yuan et al. (2026), DOI: 10.24272/j.issn.2095-8137.2025.592, Figure 2.

## Data and reproducibility

Input tables are `final_panel/groups.tsv`, `environment_dictionary.tsv`, `environment_group_summary.tsv`, `environment_correlations.tsv`, and `climate_validation.json`. Point sampling follows `tests/check_climate.py`; the existing `figures/shared/core.py` environment function was consulted. Raw rasters are external and are not included. WIND is the arithmetic mean of the 12 monthly rasters; SRAD is the arithmetic mean of the 12 monthly rasters divided by 86.4. NoData cells are masked; monthly means require all 12 months. `validation/raster_validation.json` records a fresh comparison of all five extracted values for all 84 groups, with an absolute tolerance of 1e-4. If input rasters are missing, their paths are written to `validation/missing_rasters.txt` and available maps and other panels still render; full five-variable raster validation requires all inputs.

From the repository root, with Python packages numpy, pandas, scipy, Pillow and matplotlib installed:

```bash
python3 figures/fig2/scripts/plot_fig2.py --rasters /path/to/worldclim-5m-tiffs --out runs/fig2
```

Derived group values, extremes and Pearson/Spearman matrices are in `data/`. The province GeoJSON comes from the reference figure library. The map uses longitude/latitude coordinates; its global extent includes all representative points and does not represent equal areas.

[Source and output checksums](validation/SHA256SUMS) · [Climate extraction validation](validation/raster_validation.json) · [All exports](../../figures_current/fig2/)
