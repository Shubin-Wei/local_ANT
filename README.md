# local_ANT

**Ambient-noise surface-wave tomography for dense arrays: from continuous records to a 3-D shear-velocity model.**

[![tests](https://github.com/Shubin-Wei/local_ANT/actions/workflows/tests.yml/badge.svg)](https://github.com/Shubin-Wei/local_ANT/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/python-3.11%20%7C%203.12%20%7C%203.13-blue)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

[中文](README.zh.md) | English

lant (`local_ANT`) is a command-line tool for high-frequency ambient-noise imaging with dense (nodal) arrays, areal or linear. It takes continuous vertical-component records and a station table, and gives Rayleigh-wave phase and group velocities between station pairs and a 3-D Vs model. The steps are run one at a time; each writes the settings it used, the values it derived (with their rules), a log and figures to check before the next step.

## Steps

| Command | What it does | Main references | Results |
|---|---|---|---|
| `lant clean` | cuts the records into UTC days per station; removes the median and, if given, the instrument response; low-pass and decimation | Bensen et al. (2007) | `1_clean` |
| `lant cc` | segments (those with gaps, or with peaks above `cc.max_over_std` × the robust standard deviation 1.4826 MAD of the station-day, left out), cross-coherence of every station pair, linear stack; noise-direction figure | Bensen et al. (2007); Seats et al. (2012); Xu et al. (2021); Stehly et al. (2006) | `2_cc` |
| `lant disp` | reference curve (array F-J spectrum, a 1-D model or a curve file); two-station phase and group velocities of the symmetric component (or, with `disp.branch: stronger`, of each pair's stronger branch) with jackknife errors and quality control | Wang et al. (2019); Levshin & Ritzwoller (2001); Lin et al. (2008) | `3_disp` |
| `lant inv` | 1-D starting model; direct 3-D inversion of the phase and/or group travel times with ray tracing | Fang et al. (2015) (the method of DSurfTomo) | `4_inv` |
| `lant checker` | checkerboard resolution test | Rawlinson & Spakman (2016) | `5_checker_*` |

## Install

Linux, with conda (or mamba) and git:

```bash
git clone https://github.com/Shubin-Wei/local_ANT.git
cd local_ANT
conda env create -f environment.yml
conda activate lant
lant check
```

GMT through PyGMT (both installed by the environment) draws the maps; without them everything else works.

## Quick start

You need:

- continuous records in any format ObsPy reads (miniSEED, SAC, ...), in any folder layout;
- a station table with a header line, `network station longitude latitude elevation` (the network column may be left out; optional `start end` columns for instruments moved during the survey), or StationXML; the names must be those in the record headers;
- the slowest and fastest Rayleigh phase velocity you expect in the area (km/s).

```bash
lant init -o my.yaml --raw /data/raw --stations stations.txt --out /data/out --velocity 0.3 3.0   # a line: --array line
# read my.yaml (lant init wrote suggested values and their rules into it; examples/example.yaml is one), then:
lant clean -c my.yaml     # check 1_clean/figures
lant cc    -c my.yaml     # check 2_cc/figures, noise_direction.png among them
lant disp  -c my.yaml     # check 3_disp/figures/fj_reference.png above all
lant inv   -c my.yaml
lant checker -c my.yaml --size 2
```

What to look at after each step, and what an odd figure of real data usually means: [tutorial](docs/tutorial.md).

## Results

```
OUT/<step>/figures/   the figures to check
OUT/<step>/params.yaml  settings used, values derived and their rules
OUT/<step>/log.txt    everything printed, ending with the key numbers
OUT/<step>/data/      the results:
  1_clean   days/*.h5 (cleaned station-days), stations_used.csv, availability.csv, record_index.csv
  2_cc      stack.h5, days/*.h5 (sub-stacks)
  3_disp    dispersion.csv, measurements.h5, reference.csv, median_vs_reference.csv, fj.h5, reference_input_*
  4_inv     vs_model.csv, start_model.csv, start_fit.csv, residuals.csv, dsurftomo/
  5_checker recovery.csv, dsurftomo/
```

Large arrays are HDF5, everything else CSV; `lant export-sac` writes the stacked correlations as SAC files. `4_inv/data/dsurftomo/` is a project in DSurfTomo's format.

## Synthetic example

Synthetic datasets generated from **known velocity models and noise sources** are run through `lant` and compared directly against the ground truth:

| Part | What it validates | Key result |
|---|---|---|
| **A. Waveforms & dispersion** | 100 stations, 24 h continuous noise (higher modes, 0.5×RMS local noise, 50×RMS glitches & gaps) via `clean → cc → disp` | Phase velocities within **1.6 %** of theory across 1–14 Hz |
| **B. 3-D inversion** | Travel times through a 3-D basin, dipping fault zone & buried body via `lant inv` | All three structures recovered in place |
| **C. Strong heterogeneity** | Cross-correlations through the 3-D structure: 1-D vs 3-D reference | Cycle-skipped pairs drop from **14.9 %** to **0.2 %** |

![Experimental setup: array, noise sources, and true 1-D models](examples/synthetic/figures/setup.png)

*Experimental setup: 100 stations inside a 3R noise-source disk (left) and the two true 1-D Vs models (right).*

![Measured and theoretical dispersion](examples/synthetic/figures/dispersion.png)

*Part A: measured phase (blue) and group (red) velocity medians compared with theoretical fundamental modes.*

![True and recovered model](examples/synthetic/figures/structures_slices.png)

*Part B: true 3-D structures (top) vs `lant inv` recovery (bottom); dashed lines mark the true anomalies.*

Step-by-step illustrated notebooks (setup, simulated raw waveforms, cross-correlations, F-J picking, vertical sections, spike/checkerboard tests, and 1-D vs 3-D reference comparison): [Synthetic example index](examples/synthetic/README.md)
([01 Waveforms & dispersion](examples/synthetic/01_waveforms_and_dispersion.ipynb) · [02 3-D inversion & resolution](examples/synthetic/02_3d_inversion_and_resolution.ipynb) · [03 1-D vs 3-D reference](examples/synthetic/03_1d_vs_3d_reference.ipynb)).

## Documentation

- [Tutorial](docs/tutorial.md): how to run each step and what to check
- [Methods](docs/methods.md): principles, formulas, sources and limits
- [Parameters](docs/parameters.md): every setting, its default and its basis
- [Synthetic example (Notebooks)](examples/synthetic/README.md): step-by-step setup, raw waveforms, cross-correlations and 3-D recovery
- [History](docs/history.md)

## Citation

Please cite the methods you use (listed in [methods](docs/methods.md)), in particular Fang et al. (2015) for the 3-D inversion, and this software ([CITATION.cff](CITATION.cff)).

## License

MIT. The inversion (`lant/inversion/dsurf_*.py`) is a Python port of DSurfTomo (Fang et al. 2015; MIT licence).
