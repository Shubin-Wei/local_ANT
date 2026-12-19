# local_ANT

**Ambient-noise surface-wave tomography for dense arrays: from continuous records to a 3-D shear-velocity model.**

[![tests](https://github.com/Shubin-Wei/local_ANT/actions/workflows/tests.yml/badge.svg)](https://github.com/Shubin-Wei/local_ANT/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/python-3.11%20%7C%203.12%20%7C%203.13-blue)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

[中文](README.zh.md) | English

lant (`local_ANT`) is a command-line tool for high-frequency ambient-noise imaging with dense (nodal) arrays, areal or linear. It takes continuous vertical-component records and a station table, and gives Rayleigh-wave phase and group velocities between station pairs and a 3-D Vs model. The steps are run one at a time; each writes the settings it used, the values it derived (with their rules), a log and figures to check before the next step.

## Steps

![local_ANT workflow](docs/figures/workflow.png)

*What each step does, on the synthetic areal example ([examples](examples/README.md)). Top: one station pair from its records to its dispersion curves (true curves red). Bottom: all pairs to the 3-D model and a 2.5 km checkerboard (1 km depth; the model is the example's part with structures).*

| Command | What it does | Main references | Results |
|---|---|---|---|
| `lant clean` | cuts the records into UTC days per station; removes the median and, if given, the instrument response; low-pass and decimation | Bensen et al. (2007) | `1_clean` |
| `lant cc` | segments (those with gaps, or with a detrended peak above `cc.max_over_std` × the median segment RMS of the station-day, left out), spectral whitening (cross-coherence, weak bins by the running mean over 11 frequency bins), correlation of every station pair, robust stack; noise-direction figure | Bensen et al. (2007); Seats et al. (2012); Xu et al. (2021); Stehly et al. (2006) | `2_cc` |
| `lant disp` | reference curve (array F-J spectrum, a 1-D model or a curve file); two-station phase and group velocities of the symmetric component (or, with `disp.branch: stronger`, of each pair's stronger branch) with jackknife errors and quality control | Wang et al. (2019); Levshin & Ritzwoller (2001); Lin et al. (2008) | `3_disp` |
| `lant inv` | 1-D starting model; direct 3-D inversion of the phase and/or group travel times with ray tracing | Fang et al. (2015) (the method of DSurfTomo) | `4_inv` |
| `lant checker` | checkerboard resolution test | Rawlinson & Spakman (2016) | `5_checker_<size>km` |

## Install

Linux, with conda (or mamba) and git:

```bash
git clone https://github.com/Shubin-Wei/local_ANT.git
cd local_ANT
conda env create -f environment.yml
conda activate lant
lant check
```

GMT through PyGMT (both installed by the environment; with pip, the extra `.[maps]` and a GMT library) draws the maps; without them everything else works.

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
lant lcurve -c my.yaml    # choose inv.weight for this array, then lant inv again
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
  5_checker_<size>km  model.csv, recovery.csv
```

With `--flip-depth`, the checkerboard folder has an additional `_flip<depth>km` suffix. Large arrays are HDF5, everything else CSV; `lant export-sac` writes the stacked correlations as SAC files. `4_inv/data/dsurftomo/` is a project in DSurfTomo's format.

## Examples

Two synthetic examples, an areal array and a line, each run by one command from data with a known answer
([examples](examples/README.md)): part 1 simulates 48 h of noise records over a layered model and runs
`clean → cc → disp`; part 2 computes the correlations through a model with a basin, a dipping fault zone and a buried
pluton and runs `disp → inv → checker`. The accuracy on these and one more synthetic set, value by value against the
truth: [methods, section 9](docs/methods.md#9-accuracy-on-synthetic-data).

![Correlations of the areal example](examples/areal/figures/3_correlations.png)

*Areal example, part 1 (`lant cc`): correlations against distance in two bands with the true group arrival, and
empirical vs. theoretical waveforms at five distances (Pearson `r`).*

![Measured against true dispersion](examples/areal/figures/4_dispersion.png)

*Areal example: measured phase and group velocities against the true ones (part 1 with pair median, F-J reference
and L1 band; part 2 every pair and frequency with `±10 %` lines).*

![True and recovered model](examples/areal/figures/5_inversion.png)

*Areal example, part 2: true and recovered Vs perturbation at three depths (true anomaly outlines dashed; `r` and slope
above each `lant` panel), and the recovered 2.5 km checkerboard at the same depths (input cells outlined).*

## Documentation

- [Tutorial](docs/tutorial.md): how to run each step and what to check
- [Methods](docs/methods.md): principles, formulas, sources and limits
- [Parameters](docs/parameters.md): every setting, its default and its basis
- [Examples](examples/README.md): the two synthetic examples and their five figures
- [Releases](https://github.com/Shubin-Wei/local_ANT/releases): what changed in each version

## Citation

Please cite the methods you use (listed in [methods](docs/methods.md)), in particular Fang et al. (2015) for the 3-D inversion, and this software ([CITATION.cff](CITATION.cff)).

## License

MIT. The inversion (`lant/inversion/dsurf_*.py`) is a Python port of DSurfTomo (Fang et al. 2015; MIT licence), including its fast-marching travel times from FMST (Rawlinson & Sambridge 2005) and surfdisp96 of Computer Programs in Seismology (Herrmann 2013; MIT licence); their notices are in [LICENSE](LICENSE).
