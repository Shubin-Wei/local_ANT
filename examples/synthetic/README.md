# Synthetic Example: From Known Models to Recovered Results

[中文](README.zh.md) | English

Real field data have no ground truth. This benchmark defines **known subsurface velocity models and noise sources**, synthesizes test datasets, runs them through `lant`, and compares every stage against the truth to show **how accurate the measurements are, what 3-D structures can be recovered, and where the physical limits lie**.

The example has three parts:

| Part | What it tests | True model | Synthetic input | Key figures |
|---|---|---|---|---|
| **A. Measurement** | `clean → cc → disp` dispersion accuracy | Two 1-D models (`layered`, `lvl`) | 24 h continuous vertical noise waveforms (50 Hz) | [setup.png](figures/setup.png), [waveforms.png](figures/waveforms.png), [dispersion.png](figures/dispersion.png) |
| **B. 3-D Inversion** | `inv` recovery & `checker` resolution | 3-D model (basin, fault, buried body) + spikes | Noisy travel times along Part A's pairs and periods | [structures_slices.png](figures/structures_slices.png), [structures_sections.png](figures/structures_sections.png), [spikes_slices.png](figures/spikes_slices.png), [checker_1km.png](figures/checker_1km.png) |
| **C. Strong Heterogeneity** | 1-D vs 3-D reference when pairs differ strongly | Part B's 3-D structure | Synthetic CCFs through the 3-D structure (known pair truth) | [heterogeneous.png](figures/heterogeneous.png) |

The synthetic waveforms are not stored in git; the scripts here reproduce everything (about 1.7 GB per model).

---

## 1. Experimental Setup: Array, Noise Sources & True 1-D Models (Part A)

![Array, noise sources, and true 1-D models](figures/setup.png)

*(a) Array and noise-source geometry: 100 stations (97 complete, 2 with gaps, 1 with no records) inside a disk of radius 3R (≈10.6 km) populated with point sources (orange: 60 simultaneous sources in one 100 s window; grey: 5 windows). (b) True 1-D Vs models (`layered` solid blue, `lvl` dashed red) and `lant inv`'s 1-D starting model inverted from `layered` (dotted black).*

### Station Layout & True 1-D Models

- **Array**: `10 × 10` grid with `0.55 km` nominal spacing and up to `±0.18 km` random perturbation (~`5 × 5 km` around `105°E, 35°N`). One station (`S091`) has no records and two (`S008`, `S043`) have multi-hour gaps to test `lant clean`.
- **1-D models** (`models.txt`): `layered` increases monotonically with depth; `lvl` inserts a low-velocity layer (`Vs = 1.70 km/s`) at `0.30–0.50 km` beneath a faster cap.

| Model | Vs from surface down (km/s; layer thickness in km, last layer is half-space) |
|---|---|
| `layered` | 0.90 (0.05), 1.40 (0.10), 2.00 (0.15), 2.50 (0.25), 2.85 (0.40), 3.15 (0.60), 3.40 |
| `lvl` | 0.90 (0.05), 1.40 (0.10), 2.20 (0.15), **1.70 (0.20)**, 2.85 (0.40), 3.15 (0.60), 3.40 |

### How the Raw Noise Records Are Simulated (`make_waveforms.py`)

Following standard high-frequency ambient-noise wavefield simulations (Herrmann's CPS tutorial; Tsai 2009; Yao & van der Hilst 2009):

1. **Modal dispersion & excitation**: Computer Programs in Seismology (Herrmann 2013) computes phase velocities, group velocities, and surface vertical excitation `AR` for all Rayleigh modes (fundamental + higher modes; saved in `modes_*.csv`).
2. **Random point sources**: Every `100 s`, `60` vertical point forces with independent `0.2–22 Hz` white-noise source time functions are placed uniformly inside a disk of radius `3R` (`≈10.6 km`, including inside the array at least `25 m` away from any station).
3. **Frequency-domain summation & attenuation**: For each source–station distance `r`, all modes are summed using excitation `AR`, 2-D cylindrical spreading $H_0^{(2)}(k_m r)$, and attenuation $\exp(-\pi f r / (Q U_m))$ with $Q = 50$, transformed back to time, and overlap-added into continuous 24 h records at `50 Hz`.
4. **Realistic field artifacts**: Independent local noise (`0.5×RMS`) is added to every station; `6` random stations receive `2 s` amplitude bursts (`50×RMS`); `S008` and `S043` receive data gaps (`3.0–5.5 h` and `13.0–13.4 h`); `S091` is omitted.

---

## 2. What the Simulated Raw Records Look Like

![Simulated raw waveforms](figures/waveforms.png)

*(a) 24-hour raw record for `S008`: the `2.5 h` gap (`3.0–5.5 UTC`) is preserved as `NaN` by `lant clean` without zero-filling. (b) 10-minute window around a `50×RMS` glitch at `S007`: the `2 s` burst exceeds `lant cc`'s `±10×RMS` threshold (red dashed lines) and is automatically rejected. (c) 15-second continuous noise snippet across `S001–S005`.*

---

## 3. Emergent Cross-Correlations & F-J Reference Picking

After `lant clean` and `lant cc` (segment rejection, spectral whitening, linear stacking), coherent symmetric Rayleigh wave moveouts emerge from the random noise:

![Cross-correlations for layered, 2–20 Hz](figures/ccf_layered.png)

*Stacked cross-correlations for `layered` (`2–20 Hz`, `0.05–0.5 s`, `2_cc/figures/`) binned every `0.5 km`.*

In `lant disp`, the array's F-J spectrum reveals the dispersion ridges:

![F-J spectrum for layered](figures/fj_layered.png)

*F-J spectrum for `layered` (`3_disp/figures/fj_reference.png`): the 1st higher mode is stronger than the fundamental mode at `2–3 Hz`. A single guide point (`disp.fj_points: [[7.0, 1.1]]`, red cross) locks picking (circles) onto the fundamental-mode ridge across the band, producing the reference curve (black line) that matches the accepted pair medians (purple diamonds).*

---

## 4. Measured vs Theoretical Dispersion (Part A Results)

![Measured vs theoretical dispersion](figures/dispersion.png)

*Top: theoretical fundamental mode (solid lines: blue = phase, red = group) and `lant disp` medians with 16–84 % error bars (circles); dashed grey = 1st higher mode. Bottom: median deviation from theory (frequencies with ≥ 10 pairs).*

| Model | Phase velocity | Group velocity |
|---|---|---|
| `layered` | 1.4–14 Hz (57,766 values): median −0.2 %, all within **1.3 %** | 3.2–12 Hz (19,448 values): median +1.5 %, up to +6.9 % near the 8 Hz group-velocity minimum |
| `lvl` | 1.0–14 Hz (72,235 values): median −0.2 %, all within **1.6 %** | 1.3–12 Hz (29,613 values): median +4.0 %; within 3.0 % at 4.8–7 Hz, up to 12.1 % at 1.3–4.5 Hz where group velocity bends too steeply for an α = 5 Gaussian filter |

---

## 5. 3-D Inversion: True Model vs Recovered Result (Part B)

### True 3-D Models (`make_3d_data.py`)

Three anomalies are placed in the upper `0.6 km` (≈ half the longest wavelength) of the `layered` background:

| Anomaly | Geometry & location | Vs perturbation |
|---|---|---|
| **Sedimentary basin** | Bowl, radius `1.5 km`, centre depth `0.12 km` (SW) | **−30 %** |
| **Dipping fault zone** | `0.3 km` wide, strike `N30°E`, dip `60° SE` to `0.6 km` | **−15 %** |
| **Buried body** | Ellipsoid centred at `0.35 km` depth (`1.8 × 1.4 × 0.24 km`, NE) | **+10 %** |

A separate **spike test** (`--model spikes`) places five isolated `±10 %` anomalies at `0.06`, `0.2`, and `0.4 km`. Travel times are computed on a twice-finer grid along Part A's pairs and periods with Gaussian noise matching Part A's jackknife errors (Fang et al. 2015; Rawlinson & Spakman 2016). `lant inv` receives no prior information about the true model.

### Depth Slices & Sections

![Structures: true vs recovered](figures/structures_slices.png)

*Vs perturbation relative to each depth's median: top (`a–d`) = true model, bottom (`e–h`) = `lant inv` recovery; dashed lines outline the true `±5 %` anomalies.*

![Structures: A–A′ and B–B′ sections](figures/structures_sections.png)

*Vertical sections along A–A′ and B–B′: true model (top) vs recovered model (bottom).*

- **Quantitative recovery** (`figures/structures_recovery.csv`): correlation between recovered and true perturbations at covered nodes is **0.88–0.94** above `0.08 km`, **0.83** at `0.1 km`, **0.65–0.74** at `0.15–0.2 km`, **0.60** at `0.3 km`, and **0.53** at `0.4 km`; recovered amplitude decreases from **73–85 %** near the surface to **34 %** at `0.3 km` and **28 %** at `0.4 km`. Both the basin and dipping fault zone are recovered in place; the deeper buried body is located correctly with damped amplitude.

### Spike & Checkerboard Tests

![Spike test](figures/spikes_slices.png)

![Checkerboard test, 1 km cells](figures/checker_1km.png)

*`lant checker --size 1` (1 km cells): correlation **0.97–0.99** above `0.1 km`, **0.93** at `0.3 km`, **0.89** at `0.5 km`; for `0.5 km` cells: **0.94–0.96** above `0.1 km`, **0.84** at `0.3 km`, **0.76** at `0.5 km`.*

---

## 6. Strongly Heterogeneous Medium: 1-D vs 3-D Reference (Part C)

When lateral velocity variations are large (paths across the basin are up to **30 %** slower than the array average at `5 Hz`), a single 1-D reference curve can cause cycle skipping on slow paths. Part C synthesizes cross-correlations directly through Part B's 3-D model (path-averaged phase slowness + $J_0(2\pi f T(f))$ with 3 noisy sub-stacks per pair) and compares a **1-D F-J reference** against iterating with **`lant inv`'s 3-D model**:

![Per-pair error and selection bias](figures/heterogeneous.png)

*(a) Per-pair phase-velocity error `c / c_true − 1` (median line and 16–84 % band). (b) Selection bias: median true velocity of accepted pairs relative to all pairs ≥ 2 wavelengths.*

| Metric | 1-D reference (F-J) | 3-D reference (pass 2) | 3-D reference (pass 4) |
|---|---:|---:|---:|
| Accepted phase velocities | 125,027 | 125,463 | 119,911 |
| Per-pair median error | ≤ 1.1 % | ≤ 1.1 % | ≤ 0.9 % |
| Pairs > 5 % fast (cycle-skipped, peak single freq.) | **14.9 %** (3.8 Hz) | **4.2 %** (3.4 Hz) | **0.2 %** |
| Maximum selection bias | 7.6 % | 7.1 % | 7.3 % |

- **3-D reference eliminates cycle skipping**: the grey hump near `3–4 Hz` in (a) comes from cycle-skipped slow pairs (up to `14.9 %`); using the 3-D model along each path reduces this to **`0.2 %`** by pass 4.
- **High-frequency selection bias**: above `5 Hz`, accepted pairs remain ~`7 %` faster than the full population because on steep dispersion segments (`3.2–3.8 Hz`) the wide filter envelope (`α = 5`) pulls group arrivals ahead of the slow-path window; when those curves restart at higher frequencies, paths already exceed 5 wavelengths (`cycle_ambiguous`).

---

## 7. Reproducing This Example & Scope

### Files

| File | Purpose |
|---|---|
| `models.txt` | Two 1-D background models (`layered`, `lvl`) |
| `modes.py`, `modes_<model>.csv` | Rayleigh-wave phase/group velocities and excitation `AR` from CPS |
| `make_waveforms.py` | Generates Part A 24 h continuous noise records (miniSEED) |
| `make_3d_data.py` | Generates Part B 3-D structure/spike models and travel times |
| `pava.py`, `make_ccfs.py` | Generates Part C 3-D phase-velocity maps and synthetic CCFs |
| `compare.py` | Generates all benchmark figures (`setup`, `waveforms`, `dispersion`, `model`, `pairs`) |

### Commands

```bash
cd examples/synthetic

# A. Continuous noise waveforms & lant processing (~16 min generation on 16 cores, ~2 min processing)
python make_waveforms.py layered DATA/layered --cores 8
lant init -o DATA/layered/config.yaml --raw DATA/layered/raw --stations DATA/layered/stations.txt \
          --out DATA/layered/output --velocity 0.8 3.0
# In DATA/layered/config.yaml: set plots.relief: null and disp.fj_points: [[7.0, 1.1]]
lant clean -c DATA/layered/config.yaml
lant cc    -c DATA/layered/config.yaml
lant disp  -c DATA/layered/config.yaml
lant inv   -c DATA/layered/config.yaml
python compare.py setup      figures/setup.png DATA/layered/output/4_inv/start_model.csv
python compare.py waveforms  figures/waveforms.png DATA/layered/raw
python compare.py dispersion figures/dispersion.png DATA/layered/config.yaml DATA/lvl/config.yaml

# B. 3-D structures, spikes, and checkerboard
python make_3d_data.py DATA/layered/config.yaml DATA/structures
lant inv -c DATA/structures/config.yaml
python compare.py model figures/structures DATA/structures
python make_3d_data.py DATA/layered/config.yaml DATA/spikes --model spikes
lant inv -c DATA/spikes/config.yaml
python compare.py model figures/spikes DATA/spikes 0.06,0.2,0.4,0.6
lant checker -c DATA/layered/config.yaml --size 1

# C. Strong lateral heterogeneity (1-D vs 3-D reference)
python make_ccfs.py DATA/layered/config.yaml DATA/C
lant disp -c DATA/C/config.yaml
lant inv  -c DATA/C/config.yaml
# Iterate disp.reference: model with disp.reference_file pointing to the previous 4_inv/vs_model.csv
python compare.py pairs figures/heterogeneous.png DATA/C "1-D reference (F-J)=DATA/C/output" "3-D reference, pass 4=..."
```

### What This Example Shows and Does Not Show

- **Part A** independently validates measurement (`clean → cc → disp`) against exact CPS modal theory.
- **Part B** uses `lant`'s own forward solver on a twice-finer grid with noise to reduce inverse crime; it tests **data coverage and regularization**, not the ray-theory approximation itself.
- **Part C** synthesizes CCFs directly via path-averaged phase slowness to isolate **reference-curve cycle skipping and QC selection bias**.
- Surface waves naturally smooth sharp layer steps into gradients (Fig. 1b); the thin low-velocity layer in `lvl` is not recovered as a sharp step without prior constraints.
