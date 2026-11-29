# Physiological Synchrony Digitization & Quantification

**[View the Live Rendered Quarto Report (HTML + Figures)](https://nnneeeaaalll.github.io/physiological-synchrony-digitization-quantification/)**

[![Digitized traces and spectral surrogate synchrony analysis](Code_Generated_Image.png)](https://nnneeeaaalll.github.io/physiological-synchrony-digitization-quantification/)

## Overview
An end-to-end, occlusion-aware pipeline for recovering overlapping physiological time series from raster figure panels and testing inter-subject synchrony against phase-randomized spectral surrogates:

1. **Trace Digitization:** Separates overlapping traces from `Code_Generated_Image.png` using an occlusion-aware foreground prior and vertical trajectory tracking.
2. **Preprocessing & Detrending:** Normalizes and detrends extracted time series prior to cross-correlation and coherence analysis.
3. **Surrogate Significance Testing:** Evaluates empirical synchrony against an ensemble of FFT phase-randomized surrogates, summarizing effect strength via normalized significance ratios.

## Background & Data Provenance
This pipeline demonstrates the analysis workflow on a **figure-level replication** of physiological temperature traces from an unpublished study (`souorce_traces_BC.png`). Because the input here is a rasterized summary plot rather than raw sensor data, minor differences relative to the original raw-data metrics are expected due to pixel quantization and finite stroke thickness during overlapping intervals.

## Repository Contents
* `Temperature_Overview_Panel_A.png` — Panel A from the source figure, showing the windows marked B and C.
* `physiological_synchrony_end_to_end3.py` — Updated standalone Python script.
* `physiological_synchrony_end_to_end.qmd` — Primary Quarto source document combining narrative, extraction code, diagnostic plots, and surrogate testing.
* `physiological_synchrony_end_to_end.ipynb` — Executed Jupyter Notebook with saved inline outputs.
* `source_traces_BC.png` — Source figure image used for reproducible extraction.
* `index.html` — Self-contained rendered HTML report served via GitHub Pages.

## Reproduction
```bash
pip install -r requirements.txt
quarto render physiological_synchrony_end_to_end.qmd
