# Physiological Synchrony Digitization & Quantification

**[View the Live Rendered Quarto Report (HTML + Figures)](https://nnneeeaaalll.github.io/physiological-synchrony-digitization-quantification/)**

| Recording Context (Panel A) | Digitized Windows (Panels B & C) |
| :---: | :---: |
| [![Full temperature recording overview showing windows B and C](Temperature_Overview_Panel_A.png)](https://nnneeeaaalll.github.io/physiological-synchrony-digitization-quantification/) | [![Source temperature traces for Day (B) and Night (C)](source_traces_BC.png)](https://nnneeeaaalll.github.io/physiological-synchrony-digitization-quantification/) |

[![Day and night surrogate null distributions](figure1_panel_DE.png)](https://nnneeeaaalll.github.io/physiological-synchrony-digitization-quantification/)

## Overview
An end-to-end, occlusion-aware pipeline for recovering overlapping physiological time series from raster figure panels and testing inter-subject synchrony against phase-randomized spectral surrogates:

1. **Trace Digitization:** Separates overlapping traces from `source_traces_BC.png` (extracted from the Day and Night windows marked in `Temperature_Overview_Panel_A.png`) using an occlusion-aware foreground prior and vertical trajectory tracking.
2. **Preprocessing & Detrending:** Normalizes and detrends extracted time series prior to cross-correlation and coherence analysis.
3. **Surrogate Significance Testing:** Evaluates empirical synchrony against an ensemble of FFT phase-randomized surrogates (N = 1,000), summarizing effect strength via normalized significance ratios (AS = R / R<sub>99.9%</sub>).

## Background & Data Provenance
This pipeline demonstrates the analysis workflow on a **figure-level replication** of physiological temperature traces from an unpublished study (`Temperature_Overview_Panel_A.png` and `source_traces_BC.png`). Because the input here is a rasterized summary plot rather than raw sensor data, minor differences relative to the original raw-data metrics are expected due to pixel quantization and finite stroke thickness during overlapping intervals.

## Repository Contents
* `Temperature_Overview_Panel_A.png` — Panel A from the source figure, showing the full recording and the windows marked B and C.
* `source_traces_BC.png` — Zoomed source figure panel (windows B and C) used for reproducible trace extraction.
* `figure1_panel_DE.png` — Output surrogate null histograms and observed synchrony metrics for Day (D) and Night (E) windows.
* `physiological_synchrony_end_to_end3.py` — Updated standalone Python script.
* `physiological_synchrony_end_to_end.qmd` — Primary Quarto source document combining narrative, extraction code, diagnostic plots, and surrogate testing.
* `physiological_synchrony_end_to_end.ipynb` — Executed Jupyter Notebook with saved inline outputs.
* `index.html` — Self-contained rendered HTML report served via GitHub Pages.

## Reproduction
```bash
pip install -r requirements.txt
quarto render physiological_synchrony_end_to_end.qmd --to html --embed-resources -o index.html
