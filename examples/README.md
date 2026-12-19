# Examples

[中文](README.zh.md) | English

Two synthetic examples, an areal array (`areal/`, 100 stations: a 10 × 10 grid 1.5 km apart, each node moved at
random) and a line (`line/`, 81 stations 0.20 km apart), each run by one command from data with a known answer to the
five figures in its `figures/`:

```bash
bash areal/run.sh /path/to/work_areal 8     # a new folder (about 2 GB) and the number of cores
bash line/run.sh  /path/to/work_line  8
```

Each run also writes `score.txt` in the work folder: the accuracy of the measurements (and, for part 2, of the
inversion and the checkerboard) against the known answer, computed by `scripts/score.py`; the table of
[methods, section 9](../docs/methods.md) is made of these numbers.

`example.yaml` is an annotated configuration, the one the README and the tutorial refer to.

## Two parts

Each example has two parts, because records of noise can be computed exactly only for a model whose velocity
changes with depth alone:

- **Part 1, the layered model** (velocity changing with depth only, `scripts/models.txt`, down to 3.2 km): 48 h of
  vertical noise records from point sources spread uniformly over a disk three times the array radius
  (`scripts/make_waveforms.py`; local noise, glitches, gaps and a station without records added), then
  `lant init`, `clean`, `cc`, `disp`. It shows the steps from raw records to dispersion curves, against the true
  curves.
- **Part 2, the model with structures** (`scripts/model3d.py`: a basin 30 % slower down to 0.6 km, a dipping fault
  zone 20 % slower down to 1.8 km, a buried pluton 15 % faster at 0.6–1.6 km): records through it would need a 3-D
  wavefield simulation, so the correlations of the same pairs are computed from theory (`scripts/make_ccfs.py`, noise
  from all directions), then `lant disp`, `inv`, `checker --size 2.5`. It shows the inversion against the true model.

The settings that differ from the suggestions of `lant init` are in `settings.yaml` (areal: `inv.weight: 1.0` at the
corner of `lant lcurve`, `disp.fj_points` left at `null`; line: `disp.fj_points: [[0.45, 2.6], [2.0, 1.4]]` on the
fundamental ridge of `3_disp/figures/fj_reference.png` and `inv.weight: 0.1` at the corner of `lant lcurve`).

## The five figures (`figures/`, written by `scripts/chain_figures.py`)

| Figure | What it shows |
|---|---|
| `1_setup.png` | (a) the noise sources of the first hour of part 1 and the disk they come from; (b) the stations on the structures of part 2 |
| `2_raw_records.png` | part 1: 48 h of a raw record, 30 s of stations along the array, amplitude spectra |
| `3_correlations.png` | part 1 (`lant cc`) against distance in two bands with the true group arrival, and empirical vs. theoretical waveforms at five distances (Pearson `r`) |
| `4_dispersion.png` | measured against true: part 1 every pair's `c` and `U` with the true fundamental mode; part 2 the measured against the true value of every pair and frequency |
| `5_inversion.png` | part 2: true and recovered Vs perturbation (with true anomaly outlines and `r`, slope) and the recovered 2.5 km checkerboard with its input cells outlined |
| `workflow.png` | areal only: what each step does, one station pair (top) and all pairs (bottom) (the figure of the main README) |

The step folders in the work folder keep lant's own figures and logs (tutorial).

Run times with 8 cores: about 40 min for the areal array, 20 min for the line.
