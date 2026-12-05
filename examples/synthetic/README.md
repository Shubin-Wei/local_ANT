# Synthetic Example

[中文](README.zh.md) | English

Synthetic datasets generated from **known velocity models and noise sources** are run through `lant` and compared directly against the ground truth in three step-by-step notebooks:

| Step | Notebook | What it covers | Key result |
|---|---|---|---|
| **1** | [01_waveforms_and_dispersion.ipynb](01_waveforms_and_dispersion.ipynb) | **A. Waveforms & dispersion**: array/source setup & 1-D true models → simulated raw records → cross-correlations → F-J picking → comparison with modal theory | Phase velocities within **1.6 %** across 1–14 Hz |
| **2** | [02_3d_inversion_and_resolution.ipynb](02_3d_inversion_and_resolution.ipynb) | **B. 3-D inversion & resolution**: basin, dipping fault & buried body + spikes → blind `lant inv` slices/sections & `lant checker` | All three structures recovered in place; 1 km checkerboard correlation **0.89–0.99** |
| **3** | [03_1d_vs_3d_reference.ipynb](03_1d_vs_3d_reference.ipynb) | **C. 1-D vs 3-D reference**: cross-correlations through the 3-D structure comparing 1-D F-J reference against 3-D model iteration | Cycle-skipped pairs drop from **14.9 %** to **0.2 %** |

## Directory layout

```text
examples/synthetic/
├── 01_waveforms_and_dispersion.ipynb      # English step-by-step notebooks (Chinese: *.zh.ipynb)
├── 02_3d_inversion_and_resolution.ipynb
├── 03_1d_vs_3d_reference.ipynb
├── scripts/                               # Standalone CLI scripts & tables (models.txt, modes_*.csv, make_*.py, compare.py)
└── figures/                               # Pre-generated comparison figures
```

The synthetic waveforms (~1.7 GB per model) are not stored in git; run the commands in the notebooks to reproduce everything locally.
