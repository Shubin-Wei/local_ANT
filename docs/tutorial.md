# Tutorial: from records to a 3-D model

[中文](tutorial.zh.md) | English

Run each step in order and inspect its results before continuing. In the commands below, `raw` is your waveform folder, `stations.txt` your station table, and `output` the folder for results. Use a new output directory for a new project.

Every step has a folder with `figures/` (quality checks), `data/` (results and inputs to the next step), `log.txt` (progress and warnings), and `params.yaml` (settings, derived values, versions, dependencies and completion status).

## 0. Prepare inputs and configuration

- Continuous vertical-component recordings in any format ObsPy reads (e.g. miniSEED or SAC), in any folder layout.
- A station table (CSV or whitespace separated) with column names, or StationXML. For example:

  ```text
  network station longitude latitude elevation
  XX S001 10.12345 0.12345 0
  ```

  Use the network and station codes in the record headers. The network column is optional. For instruments moved during the survey, add columns `start` and `end` (UTC date or ISO date-time, empty for an open end) and one row per location. A repeated code becomes `XX.S001@1`, `@2`, etc., in time order.
- The expected slowest and fastest Rayleigh **phase** velocities in km/s, estimated from your site's geology or prior measurements.

```bash
lant init -o my.yaml --raw raw --stations stations.txt --out output --velocity 0.8 2.5 --cores 2
```

Replace the velocity bounds for your site. For a line array set `data.array: line` (or use the init option `--array line`). The default `areal` is for 2-D arrays.

Open `my.yaml` before proceeding.

- **REQUIRED:** confirm input/output paths and velocity range. The example command supplies these.
- **REVIEW:** verify channel and array geometry, dates and instrument response. Supply response metadata for mixed instruments. Check the estimated cleaned data size and target frequency band. If you reduce `clean.fs_hz`, keep every raw rate an integer multiple of it and `cc.fmax_hz` at most 0.4 times it. The suggested upper frequency is a sampling limit. Check `cc.maxlag_s`, `cc.segment_s` and `cc.substack_hours`: jackknife errors require at least three usable sub-stacks per pair.
- **ADVANCED:** keep the processing defaults for a first run. Revisit the reference, inversion band, Vp/Vs and model grid when inspecting subsequent results. `--cores 2` also writes `cores: 2` into the configuration for later steps. Without `--cores`, the file keeps `cores: auto`. Set `cores` to a suitable value for your machine; set `plots.relief: null` for maps without online relief.

The init log shows the selected deployment (the consecutive days with the most station-days), the number of stations with records on each UTC day, the suggested values and the rule for each. The daily counts and sub-stack availability are estimates from record headers, before quality screening. A station with only part of a day of records still counts for that day.

To use N consecutive UTC days, look for a stretch of N days with high daily station counts and edit `data.start_date` and `data.end_date` in `my.yaml`. Both dates are inclusive, so set the end date N − 1 days after the start date. For example, `2026-01-10` through `2026-01-14` selects five days. Check `cc.substack_hours` again for the shorter interval and make sure enough overlapping data remain for at least three usable sub-stacks per pair. After cleaning, check the actual hours in `availability.csv`. For a complete generated configuration see [example.yaml](../examples/example.yaml). [Parameters](parameters.md) explains each field.

## 1. Clean the recordings

```bash
lant clean -c my.yaml
```

Records are matched to the station table, put on a UTC day grid, cleaned and low-pass filtered. Gaps remain gaps. If response metadata is supplied, the instrumental response is removed to ground velocity.

| Inspect in `output/1_clean/` | What to look for and how to respond |
|---|---|
| `figures/stations.png` | Stations should occupy the expected locations. Correct coordinates, codes or the channel pattern if stations are missing or misplaced. |
| `data/availability.csv`, `log.txt` | Check hours of valid data and station matching. If progress stalls for a minute, the log lists the UTC dates and stations currently being read. Investigate missing days, wrong clocks, unreadable files or multiple sensors. Adjust dates or exclude persistently bad stations as needed. |

The cleaned daily HDF5 arrays in `data/days/` and `data/stations_used.csv` are the inputs of the correlation step.

## 2. Cross-correlate and stack

```bash
lant cc -c my.yaml
```

Each gap-free segment is detrended and screened by its peak relative to the station-day median segment RMS (default threshold 20). The retained segments are tapered, spectrally whitened and correlated. Sub-stacks preserve temporal information for uncertainty estimates.

| Inspect in `output/2_cc/` | What to look for and how to respond |
|---|---|
| `figures/ccf_sections.png` | In each frequency band, coherent arrivals should move away from zero lag with distance, broadly between the two velocity guides. Note how far they remain visible for the F-J distance limit. Repeated vertical stripes can indicate narrowband interference; check spectral-line warnings in the log and set `cc.notch_hz` to confirmed lines. Weak far-offset signal in the high bands is common. |
| `figures/ccf_time_*.png` | Check the stack, sub-stacks and cumulative SNR for the example pairs. On the stack trace, grey shading marks the signal windows between the arrivals at the fastest and slowest expected velocities on both branches. Blue shading marks the visible late-lag noise windows, starting two periods of the band's lowest frequency after the slowest arrival. The SNR uses the symmetric component and the noise standard deviation from that start (capped at 0.85 × `cc.maxlag_s`) to the full maximum lag. Stable timing and increasing SNR support repeatability. Investigate anomalous days, clock errors or broken sensors before excluding stations or trimming deployment dates. |
| `figures/noise_direction.png` | The roses show median branch SNR by direction of energy travel (sources are on the opposite side). A marked lobe indicates possible directional bias. Missing panels can occur when there are no sufficiently long pairs. |
| `log.txt` | Check counts of stations and pairs, rejected segments and spectral-line warnings. A high rejection rate is a reason to inspect waveforms and station correlations. |

The stack is `data/stack.h5`; `data/days/*.h5` holds the sub-stacks. Changes to the selected dates or excluded stations can be applied at this step using the already cleaned days, provided the requested days and stations are available.

To use the correlations in another program, export SAC files. To redraw correlation figures, specify a separate output folder:

```bash
lant export-sac -c my.yaml -o sac
python -m lant.plotting.cc_figures -c my.yaml -o cc_redrawn
```

## 3. Measure dispersion

```bash
lant disp -c my.yaml
```

The default uses the modified F-J spectrum to construct a reference curve, then measures fundamental-mode phase and group velocities on each pair. Before running, set `disp.fj_max_distance_km` if the correlation sections show coherent waves only up to a limited distance. Keep `disp.branch: symmetric` for the first run. Directional sources may bias either choice of branch.

Inspect in this order in `output/3_disp/`.

1. **`figures/fj_reference.png`** — the black reference must follow a physically plausible fundamental-mode ridge. If it jumps onto a higher mode, set `disp.fj_points` to one or more `[frequency_Hz, phase_velocity_km/s]` points on the fundamental ridge. Limit `disp.fj_band_hz` to the clear band if the ridge fades or the reference rises erratically. A line array can be spatially aliased; use a credible external 1-D model (`disp.reference: model`, two columns depth and Vs in km and km/s) or reference curve (`disp.reference: file`, frequency in Hz and phase velocity in km/s) if necessary. Specify the file in `disp.reference_file`.
2. **`figures/phase_curves.png`, `figures/group_curves.png`** — expect coherent curves, a plausible median and enough pairs across the intended band. Large or abrupt deviations from the reference can indicate wrong cycle counts. Compare the 16–84% range and `data/median_vs_reference.csv`; deviation beyond the assumed `disp.reference_error` is a warning. Even agreement can conceal wrong cycle counts.
3. **`figures/rejections.png`** — inspect rejection fractions. At each frequency and for each velocity type, the plot counts each pair with a correlation once, under accepted or the first applicable rejection reason in check order (the order of `REASONS` in `lant/dispersion.py`). The fractions therefore sum to 100%, while the log counts every applicable reason and can count a rejected value several times. Short paths commonly limit the low frequencies, poor SNR limits high frequencies, and cycle ambiguity and phase slips (including inconsistent group velocity inferred from phase) limit phase measurements. Retain the quality thresholds until the cause is understood. Missing or large jackknife errors call for checking the duration and quality of the sub-stacks.
4. **`figures/pair_*.png`** — phase picks should follow a continuous phase crest and group picks a coherent energy ridge. Check the arrival windows against the waveform.

Rerun dispersion after editing the reference settings. `data/dispersion.csv` contains the accepted measurements (one row per pair and frequency, a rejected velocity left empty); `measurements.h5` contains the measurements and rejection flags, and `reference.csv` records the reference.

If the F-J reference only covers a clear subset of the available band, invert those measurements first. To extend the measurement band, save a copy of the resulting model and set:

```yaml
disp:
  reference: model
  reference_file: reference_model.csv
```

Here `reference_model.csv` is a copy of `output/4_inv/data/vs_model.csv` beside the configuration. Use the same material assumptions (including `inv.vp_vs_ratio`) for the reference calculation and inversion. Rerun dispersion once with this reference and then invert again. Repeated model-based reference updates can bias accepted measurements towards the model.

## 4. Invert the travel times

```bash
lant inv -c my.yaml
```

The default inverts phase travel times. A starting 1-D model is fitted to the median dispersion; the horizontal spacing and depth nodes are derived unless supplied. Choose `inv.band_hz` from the reliable part of the curves. If the shallow ground is known to be dry, consider a physically justified `inv.vp_vs_ratio` before fitting a model (see [Methods §8](methods.md#8-limits)).

| Inspect in `output/4_inv/` | What to look for and how to respond |
|---|---|
| `figures/start_model.png`, `data/start_fit.csv` | Check fit to the median curve and numbers of pairs per period. If the fit is poor, examine the measurement band, assumed material properties and the starting model. |
| `figures/residuals.png`, `data/residuals.csv` | The final model should generally decrease the residual RMS on common data. Check individual periods for persistent misfit and weak coverage. |
| `figures/paths.png` | Check where paths sample the area. For a line array the path and depth-sensitivity panels show where the observations constrain the section. |
| `figures/slices.png`, `figures/sections.png` | Look for coherent structures within coverage (line arrays produce a section). Inspect `data/vs_model.csv`, including the derivative weight sum (DWS); zero DWS identifies nodes without sensitivity. The grid dimensions in the inversion log (latitude × longitude) include a fixed outer ring of nodes. `vs_model.csv` has only the interior horizontal nodes at each depth, so a logged 38 × 38 grid gives 36 × 36 rows per depth. The last depth is the fixed half-space. Confirm resolution in the next step before interpreting details. |

If the model is too rough or overly smooth, run a smoothing-weight sweep:

```bash
lant lcurve -c my.yaml
```

Inspect `output/5_lcurve/figures/lcurve.png`. The corner of the trade-off curve (red circle) is a candidate value for `inv.weight` (default 0.15); grey points, whose residual and roughness are both larger than another weight's, did not converge and are left out. Review the corresponding residuals, set the weight and rerun inversion. Each trial costs an inversion.

## 5. Test spatial resolution

Choose cell sizes at least twice the horizontal grid spacing printed in the inversion log. For example, for a spacing no larger than 0.75 km:

```bash
lant checker -c my.yaml --size 1.5
lant checker -c my.yaml --size 3 --flip-depth 0.5
```

The test uses the starting model with alternating perturbations (default ±10%), the same paths and periods, and noise estimated from the real inversion residuals. The optional depth reversal tests vertical resolution. Run several scales appropriate to your target structure.

Inspect the `5_checker_*` folders in `output`. In `figures/checker.png`, compare input and recovered patterns at each depth. In `data/recovery.csv`, correlation describes the pattern match and slope describes the amplitude recovery among nodes with sensitivity. Poor recovery means the feature is weakly resolved at that scale and depth. A successful checkerboard assesses coverage and regularization; directional noise, mode contamination and wrong cycle counts can still bias the actual model.

## Rerunning and troubleshooting

A completed step records its inputs and settings in `params.yaml`. If an earlier step changes, rerun the dependent steps in order. Clean and correlation steps reuse eligible previously completed days. If a run is stopped, inspect `log.txt` and run it again. If a worker runs out of memory, reduce `cores` and retry. Use the [parameters](parameters.md) and [methods](methods.md) pages to understand the quality thresholds and the assumptions behind the results.
