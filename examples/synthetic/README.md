# Synthetic example

[中文](README.zh.md) | English

Data made from known models, run through lant, and compared with the truth. The example has three parts:

- **A. Measurement**: continuous noise records over two 1-D models, through `lant clean`, `cc` and `disp`; the measured phase and group velocities are compared with the theoretical dispersion of the models.
- **B. Inversion**: phase travel times through a 3-D model, along the paths and at the periods measured in part A, inverted with `lant inv`; the recovered model is compared with the true one. A spike test and `lant checker` show the resolution.
- **C. Measurement where the pairs differ**: correlations of the same array across part B's 3-D structures, measured with `lant disp` and compared pair by pair with the truth: what a 1-D reference does when the pairs differ by tens of percent, and what a 3-D one does.

The data are not in the repository; the scripts here make them (about 1.7 GB per model).

## Files

| File | Content |
|---|---|
| `models.txt` | the two 1-D models (`layered`, `lvl`) |
| `modes.py`, `modes_<model>.csv` | Rayleigh modes of the models (phase and group velocity, excitation), computed with Computer Programs in Seismology (Herrmann 2013); `modes.py` remakes the tables if CPS is installed |
| `make_waveforms.py` | part A: the noise records |
| `make_3d_data.py` | part B: the 3-D model and its travel times |
| `pava.py`, `make_ccfs.py` | part C: the phase-velocity maps of the 3-D model and the correlations through them |
| `compare.py` | the figures below |

## A. Measurement

**Data.** 100 stations, 10 × 10 nodes 0.55 km apart, each moved at random by up to 0.18 km (about 5 × 5 km; one station without records). One day at 50 Hz. Point sources with white random source time functions, uniformly over a disk three times the array radius, inside the array too (not within 25 m of a station), 60 new sources every 100 s, as in Herrmann's CPS tutorial on high-frequency noise. Each source gives every station the sum of the Rayleigh modes of the model (fundamental and higher modes with their excitation, Hankel function of the distance) with attenuation Q = 50. On top: independent noise at every station (half the rms of the wavefield), six 2 s glitches of 50 times the rms, two gaps.

| Model | Vs from the surface down (km/s; layer thickness in km) |
|---|---|
| `layered` | 0.90 (0.05), 1.40 (0.10), 2.00 (0.15), 2.50 (0.25), 2.85 (0.40), 3.15 (0.60), 3.40 |
| `lvl` | 0.90 (0.05), 1.40 (0.10), 2.20 (0.15), **1.70 (0.20)**, 2.85 (0.40), 3.15 (0.60), 3.40 |

**Run** (here for `layered`; `DATA` is any folder, e.g. `data/`; about 16 min on 16 cores for the records, 2 min for clean, cc and disp):

```bash
cd examples/synthetic
python make_waveforms.py layered DATA/layered --cores 8
lant init -o DATA/layered/config.yaml --raw DATA/layered/raw --stations DATA/layered/stations.txt \
          --out DATA/layered/output --velocity 0.8 3.0
# in config.yaml: plots.relief: null (the coordinates are made up)
lant clean -c DATA/layered/config.yaml
lant cc    -c DATA/layered/config.yaml
lant disp  -c DATA/layered/config.yaml
```

**The reference curve.** In `3_disp/figures/fj_reference.png` the strongest ridge between 2 and 3 Hz (`lvl`: 2.7–4 Hz) is the first higher mode, above the fundamental. The automatic picks (largest value at each frequency) jump to it, and the automatic reference there is far too fast; the robust smoothing does not remove a whole band of such picks. As the tutorial says, the reference must follow the fundamental mode, the slowest ridge. We read one point on it from the figure, 1.1 km/s at 7 Hz, and gave it in the configuration:

```yaml
disp:
  fj_points: [[7.0, 1.1]]
```

then ran `lant disp` again: lant follows the ridge from this point to both ends of the band, as EGFAnalysisTimeFreq does after a click. The reference is then within 4.2 % (`layered`) and 6.9 % (`lvl`) of the theory from 0.8 to 14 Hz.

![F-J spectrum of the layered model](figures/fj_layered.png)

*F-J spectrum of `layered`: the ridge followed from the guide point (red cross; circles), the reference (black) and the median of the measured phase velocities (diamonds). The ridge above it between 2 and 3 Hz is the first higher mode.*

![Correlations of the layered model, 2-20 Hz](figures/ccf_layered.png)

*Correlations of `layered` against distance, 2–20 Hz (0.05–0.5 s), image and traces averaged in 0.5 km distance bins (`2_cc/figures`).*

**Result.**

![Measured and theoretical dispersion](figures/dispersion.png)

*Phase (blue) and group (red) velocities: the theoretical fundamental mode (lines) and the median and 16–84 % range of the accepted values at each frequency (circles and bars); the first higher mode dashed. Below: deviation of the median from the theory.*

| Model | Phase velocity | Group velocity |
|---|---|---|
| `layered` | 1.4–14 Hz (57 766 values): median deviation −0.2 %, all within 1.3 % | 3.2–12 Hz (19 448 values): median +1.5 %, up to +6.9 % near the minimum of the group velocity (8 Hz) |
| `lvl` | 1.0–14 Hz (72 235 values): median −0.2 %, all within 1.6 % | 1.3–12 Hz (29 613 values): median +4.0 %; 4.8–7 Hz within 3.0 %, near the minimum (7.5–9 Hz) up to +6.5 %; 1.3–4.5 Hz up to 12.1 %: the theoretical group velocity changes faster there than the Gaussian filters (α = 5) resolve |

Frequencies with at least 10 pairs.

## B. Inversion

**True model.** The `layered` model with, in the upper 0.6 km that the data resolve (about half the longest wavelength):

- a sedimentary basin, a bowl 1.5 km in radius and 0.12 km deep, Vs 30 % lower;
- a fault zone 0.3 km wide, striking N30°E, dipping 60° to the south-east, down to 0.6 km, Vs 15 % lower;
- a buried body at 0.35 km depth (1.8 × 1.4 × 0.24 km), Vs 10 % higher.

The spike test (`--model spikes`) has five isolated anomalies of ±10 % at 0.06, 0.2 and 0.4 km.

**Data.** For every pair and period of part A, the travel time through the true model: surfdisp96 on every column and fast-marching ray tracing (lant's forward calculation) on a grid twice as fine as the inversion grid, plus Gaussian noise with the jackknife error of the measurement in part A, as in the synthetic tests of Fang et al. (2015) and Rawlinson & Spakman (2016).

```bash
python make_3d_data.py DATA/layered/config.yaml DATA/structures            # 1 min
lant inv -c DATA/structures/config.yaml                                     # 4 min on 12 cores
python compare.py model figures/structures DATA/structures
python make_3d_data.py DATA/layered/config.yaml DATA/spikes --model spikes
lant inv -c DATA/spikes/config.yaml
python compare.py model figures/spikes DATA/spikes 0.06,0.2,0.4,0.6
lant checker -c DATA/layered/config.yaml --size 1                           # on the inversion of part A (also 0.5)
```

lant inv derives everything itself (starting model from the average curve, depth nodes, grid); nothing of the true model is given to it.

**Result.** Vs perturbation from the median of each depth, true (above) and recovered (below), in km from the centre of the array; the dashed lines on the recovered model outline the true anomalies (±5 %):

![Structures: true and recovered](figures/structures_slices.png)

![Structures: sections A-A' and B-B'](figures/structures_sections.png)

Correlation of the recovered with the true perturbation at the inversion nodes: 0.88–0.94 down to 0.08 km, 0.83 at 0.1 km, 0.65–0.74 at 0.15–0.2 km, 0.60 at 0.3 km and 0.53 at 0.4 km; the recovered amplitude falls from 73–85 % near the surface to 34 % at 0.3 km and 28 % at 0.4 km (`figures/structures_recovery.csv`). The basin and the fault zone are recovered where they are; the buried body appears at its place but weaker.

![Spike test](figures/spikes_slices.png)

![Checkerboard, 1 km cells](figures/checker_1km.png)

*`lant checker --size 1`: correlation 0.97–0.99 down to 0.1 km, 0.93 at 0.3 km, 0.89 at 0.5 km; with 0.5 km cells 0.94–0.96 down to 0.1 km, 0.84 at 0.3 km, 0.76 at 0.5 km.*

## C. Measurement where the pairs differ

**Data.** The pairs, lags and band of part A (`layered`), across part B's structures. The fundamental mode alone (the higher modes are part A's test): at every column of a 50 m grid its phase velocity by surfdisp96, scaling part A's fundamental mode; a pair's phase travel time is the slowness integrated along the straight line between its stations (path-average approximation, Woodhouse & Dziewonski 1984), and its correlation the 2-D diffuse-field correlation J0(2πfT(f)) (Aki 1957) with independent noise in three sub-stacks. The truth of every pair is therefore known exactly. At 5 Hz the pairs crossing the basin are up to 30 % slower than the average.

```bash
python make_ccfs.py DATA/layered/config.yaml DATA/C              # 30 s
lant disp -c DATA/C/config.yaml                                   # pass 1: F-J reference (guide point of part A)
lant inv  -c DATA/C/config.yaml
cp DATA/C/output/4_inv/vs_model.csv DATA/C/ref_3d.csv             # pass 2: in a copy of the configuration,
#   disp.reference: model, disp.reference_file: DATA/C/ref_3d.csv, output_dir elsewhere; then lant disp, lant inv
#   passes 3 and 4 the same, each with the vs_model.csv of the pass before
python compare.py pairs figures/heterogeneous.png DATA/C "1-D reference (F-J)=DATA/C/output" "3-D reference, pass 4=..."
```

![Per-pair error and selection bias](figures/heterogeneous.png)

*(a) c / c_true − 1 of every accepted pair: median (line) and 16–84 % (band). (b) How much faster the accepted pairs are than all pairs at least two wavelengths long (median true velocity of the accepted / of all − 1).*

| | 1-D reference (F-J) | 3-D reference, pass 2 | 3-D reference, pass 4 |
|---|---|---|---|
| accepted phase velocities | 125 027 | 125 463 | 119 911 |
| per-pair error, median at each frequency | within 1.1 % | within 1.1 % | within 0.9 % |
| accepted pairs more than 5 % too fast (one cycle), largest share at a frequency | 14.9 % (3.8 Hz) | 4.2 % (3.4 Hz) | 0.2 % |
| selection bias, largest | 7.6 % | 7.1 % | 7.3 % |

- With the 1-D reference the accepted pairs are biased towards the average: above 5 Hz the slow pairs (those crossing the basin) are rejected, by the group window centred on the reference group velocity, by the noise window that then holds their arrival, and by the cycle count. Where the reference group velocity is far above theirs, their arrival lies outside the group window; the group times taken inside it are early, and some of these pairs are off by one cycle.
- With the 3-D model of the pass before as each pair's reference, the share of accepted pairs off by a cycle falls from 14.9 % to 4.2 % (pass 2) and 0.2 % (pass 4); the selection bias changes little (7.1–7.3 %).
- What remains of the bias: where the basin makes the dispersion steep (3.2–3.8 Hz), the envelope maximum of the wide filter (α = 5) belongs to a lower frequency and comes before the group window of the slow pairs (no arrival); their curves restart above this band, where the path is longer than 5 wavelengths, and the cycle count is not taken there (`cycle_ambiguous`). The closer the references come to the truth, the more often this happens, hence fewer values in pass 4 than in pass 2, but all on the right cycle.

## What this example does and does not show

- Part A is the test of the measurement: the records are made with modal summation of CPS's modes, independently of lant's processing, and the theory is exact.
- Part B uses lant's own forward calculation to make the data. A finer grid and noise reduce the "inverse crime" but do not remove it: the true model is still seen through the same ray and 1-D-column approximations. Part B shows what the data coverage and the regularisation can resolve, not the accuracy of those approximations.
- Part C makes the correlations directly (path-average phase, J0), without noise sources: it tests the measurement and its selection of pairs against an exact per-pair truth, not the step from noise to correlation or effects beyond the path average.
- Surface waves see a smoothed version of the layers: the 1-D inversions of part A return the layered models as gradients, and the low-velocity layer of `lvl` is not recovered.
