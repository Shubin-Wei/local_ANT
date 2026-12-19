# Parameters

[中文](parameters.zh.md) | English

Every setting of the configuration file, its default and its basis. The template with the same comments is `lant/config_template.yaml` (`lant init` writes a filled-in copy). "Convention" marks a value that is a choice, not a result of theory or a literature value; change it when you have a reason.

## Reading the configuration

The template follows the processing steps, with data-dependent settings first in each section. Defaults in the tables below match the template. “init” means the template contains `null` and initialization suggests a value.

| Template label | When to act | Main settings |
|---|---|---|
| REQUIRED | Supply at initialization | Output directory, raw directory, station table, phase velocity range |
| REVIEW | Before first run and when checking each step | Geometry, channel, response, dates, sampling rate, band, lag, segment and sub-stack lengths; F-J reference and distance; inversion band, Vp/Vs, grid and smoothing; computing resources |
| ADVANCED | When results or a physical model justify changes | Correlation stacking, dispersion processing and quality thresholds, inversion damping and bounds, figures |

## Required inputs

| Key | Meaning |
|---|---|
| `output_dir` | folder for all results, one sub-folder per step |
| `data.raw_dir` | folder of continuous records (any format ObsPy reads, any layout) |
| `data.station_file` | station table with a header line (`network station longitude latitude [elevation] [start end]`), or StationXML. `start`, `end`: the time a row was at its place (instruments moved); a code on several rows becomes `NET.STA@1`, `@2` ... (tutorial, section 0) |
| `data.velocity_range_kms` | slowest and fastest Rayleigh phase velocity expected (km/s) |

## data

| Key | Default | Meaning and basis |
|---|---|---|
| `array` | `"areal"` | array layout: `areal` (2-D array: depth slices, two sections, 2-D checkerboard) or `line` (1-D line: one section along it, no depth slices, 1-D checkerboard along the line) |
| `channel` | `"*Z"` | channel codes of the vertical component (shell pattern) |
| `response` | `null` | response files (StationXML, RESP, dataless SEED; file or folder): responses are removed to velocity, pre-filter flat over `cc.fmin_hz`–`cc.fmax_hz` (so `lant clean` needs the band then). Needed when the instruments differ; identical instrument phase responses cancel and whitening reduces amplitude differences (methods §2) |
| `start_date`, `end_date` | `null` | first and last UTC day used (by `lant clean` and `lant cc`: days can be left out of the correlation without cleaning again) |
| `exclude_stations` | `[]` | stations left out, a list of names as in the table (names of digits in quotes, `["001"]`); also by both steps |

## clean (step 1)

| Key | Default | Meaning and basis |
|---|---|---|
| `fs_hz` | init | sampling rate after decimation; a whole fraction of every raw rate. Suggested: the highest whole-number rate reachable from every raw rate by an integer factor. If none is found, init takes the lowest raw rate when every rate is a whole multiple of it, and otherwise stops (leave the records of one rate out, or resample them first); lant clean names the stations whose rate is not a whole multiple of `fs_hz` before it reads any day. The cleaned days take stations × days × 86400 × fs × 4 bytes; a lower fs (with `cc.fmax_hz` ≤ 0.4 fs) saves disk and time |

## cc (step 2)

| Key | Default | Meaning and basis |
|---|---|---|
| `fmin_hz` | init | lower band edge. Suggested: the longest pair r_max is 2 wavelengths at the fastest velocity, f = 2 v_fast / r_max (two-station far field, Bensen et al. 2007; Luo et al. 2015), lowered by the half-gain width of the Gaussian filter, × (1 − √(ln 2/α)), with α = 5, rounded down to 1, 1.5, 2, 3, 4, 5, 7.5 × 10^k (the round numbers of the inversion frequencies) |
| `fmax_hz` | init | upper band edge; at most 0.4 × `clean.fs_hz` (Nyquist theorem; the anti-alias low-pass is at 0.8 × Nyquist). Suggested: 0.4 × the suggested `clean.fs_hz` (rounded to three significant digits; verify the upper bound). Where the measurements end is set by the data: see the signal-to-noise ratio and the rejections in the figures of `lant disp`, and lower this (with `clean.fs_hz`) to the band that holds data |
| `maxlag_s` | init | lag window. Suggested: r_max / (0.6 v_slow) + 4 / fmin, rounded up to 1, 1.5, 2, 3, 4, 5, 7.5 × 10^k. 0.6: convention, group velocities in dispersive layers lie well below the phase velocity; 4 periods give the noise window after the arrival |
| `segment_s` | init | segment length. Must exceed 2 × maxlag both in seconds and after rounding to samples (circular correlation), and hold at least two periods at the low band edge. Suggested: max(2.5 maxlag, 10 / fmin), rounded up to 1, 1.5, 2, 3, 4, 5, 7.5 × 10^k |
| `substack_hours` | 24 | length of the sub-stacks, the groups of the jackknife error (default jackknife QC needs at least 3 usable groups; must divide 24). `lant init` suggests 24 h when the median pair recorded together for at least 3 days, otherwise the longest estimated to give the median overlapping pair 3 (minimum 1 h), and lists the estimated pairs with fewer than three groups and the size of `2_cc/data/days` for each length: shorter keeps short overlaps, longer saves disk and time |
| `max_distance_km` | `null` | correlate only pairs up to this distance. Each day reads only stations of selected pairs and skips days without a selected pair |
| `notch_hz` | `null` | narrowband spectral lines to notch out of the stacked correlations, zero-phase: `[[f_Hz, half_width_Hz], ...]`; `null`: none (lant cc lists the lines it finds in the log) |
| `overlap` | 0.5 | overlap of segments (Welch averaging; Seats et al. 2012) |
| `max_over_std` | 20 | reject a segment if its detrended absolute peak exceeds this × the station-day median detrended window RMS (NoisePy, Jiang & Denolle 2020). 0 disables the peak criterion. Gaps and zero residuals after detrending are always excluded. The log gives the share of gap-free segments not used per station |
| `stack_method` | `robust` | stack over the sub-stacks: `robust` (a Huber weight per sub-stack, Huber 1981; Pavlis & Vernon 2010: a disturbed day or hour counts less, the waveform is not altered; equal to `linear` when no sub-stack is downweighted) or `linear` (the mean of all segments, Bensen et al. 2007). See methods section 3 |

Whitening uses F / max(|F|, A), where A is a running mean of |F| over 11 FFT bins, limited by the retained number of bins. Its width in Hz is approximately 11 / `cc.segment_s` (methods, section 3).

## disp (step 3)

| Key | Default | Meaning and basis |
|---|---|---|
| `fmin_hz`, `fmax_hz` | `null` | measurement band; `null`: the correlation band narrowed so the edge filters keep half gain inside it, f_c (1 ∓ √(ln 2/α)), taken at the first and last frequencies of the 1-2-5 grid inside that range. Measured at the frequencies of the 1-2-5 grid inside the band: steps of a tenth of the lower end of each segment 1–2, 2–5, 5–10 × 10^k Hz (1.0, 1.1, … 1.9, 2.0, 2.2, … 4.8, 5.0, 5.5, … 9.5, 10 Hz), neighbours 4–10 % apart: about the constant relative spacing of the log-spaced grids of AFTAN and EGFAnalysisTimeFreq, in round numbers; the inversion uses every fifth (1, 1.5, 2, 3, 4, 5, 7.5 × 10^k Hz) and may retain band endpoints (methods §6) |
| `reference` | `fj` | `fj` (F-J spectrum of the array), `model` (1-D Vs model), `file` (a curve) — methods §4 |
| `reference_file` | `null` | `model`: `depth_km Vs_km/s` (1-D), or a copy of lant inv's `vs_model.csv` outside `output_dir` (3-D: each pair gets the inverse of phase slowness averaged along its straight path, Levshin & Ritzwoller 2001; the model's phase velocities use `inv.vp_vs_ratio`); `file`: `frequency_Hz c_km/s`. Editing the file, or `inv.vp_vs_ratio` for a model, makes the measurements out of date |
| `fj_band_hz` | `null` | band of the F-J picks (`null`: all measurement frequencies; with guide points the full-band ridge is traced before clipping) |
| `fj_max_distance_km` | `null` | F-J spectrum of the pairs up to this distance (`null`: all pairs, as CC-FJpy integrates over every pair it is given); F-J studies choose the distance range of their pairs: read from the correlation figures how far the surface waves are seen |
| `fj_points` | `null` | guide points `[[f_Hz, c_kms], ...]` on the fundamental ridge, read from `fj_reference.png`. All guide points constrain one F-J ridge. One point can suffice where the ridge is continuous |
| `fj_smoothness` | 10 | Penalty per squared speed step in automatic ridge picking, with speed in km/s. Use 0 for independent maxima. Guide points take precedence. |
| `fj_method` | `mfj` | F-J transform kernel: `mfj` (Modified F-J with Hankel function H₀⁽¹⁾, Xi et al. 2021; suppresses crossed artifacts) or `fj` (classic J₀ transform, Wang et al. 2019) |
| `alpha_mode` | `wavelength` | Gaussian filter width α: `wavelength` (scales with the square root of the wavelength count initially and linearly after isolation, bounded to 5–50) or `distance` (EGFAnalysisTimeFreq distance table) |
| `phase_match_isolate` | `true` | two-pass AFTAN phase-matched time-domain isolation of the fundamental mode before measuring U and c (Levshin & Ritzwoller 2001) |
| `branch` | `symmetric` | lags measured: `symmetric`, the average of the positive and the time-reversed negative lags (Bensen et al. 2007); `stronger`, per pair the branch with the higher signal-to-noise ratio (Yang & Ritzwoller 2008), a fallback only for noise from one side so strong that few pairs are left (see `2_cc/figures/noise_direction.png`). It does not remove the 1/cos θ speed-up of noise arriving at an angle θ to the path. |
| `group_window` | 0.3 | with w equal to this value, the main ridge search spans max(0.5, 1−2w) to 1+w times the reference group velocity (default 0.5–1.3); deviations beyond ±w are penalized and the cycle-count anchor must be within ±w. Jackknife group arrivals use a symmetric window centred on the full-stack arrival. |
| `snr_min` | 10 | lowest SNR of the arrival (Bensen et al. 2007; Lin et al. 2008; EGFAnalysisTimeFreq, Yao et al. 2006, uses 5) |
| `min_wavelengths` | 2 | shortest path in wavelengths for phase velocity c (the default of EGFAnalysisTimeFreq, whose manual gives 2–3 for the far-field expression; Bensen et al. 2007: 3; Luo et al. 2015: 1–2) |
| `group_min_wavelengths` | 3 | shortest path in wavelengths for group velocity U (Bensen et al. 2007, sect. 5) |
| `max_jackknife_rel` | 0.02 | largest jackknife standard deviation / c, and / U for the group velocity (convention; `null`: not used) |
| `reference_error` | 0.1 | assumed largest error of the reference; the cycle count is set only where the path is at most 1/(2 × this) wavelengths (theory: half a branch spacing) |
| `slip_cycles` | 0.3 | a phase jump larger than this fraction of a cycle ends the curve (AFTAN) |
| `min_points` | 6 | shortest accepted curve (consecutive frequencies; convention) |

## inv (step 4)

| Key | Default | Meaning and basis |
|---|---|---|
| `data` | `phase` | travel times inverted: `phase`, `group` or `both` (Rayleigh phase and/or group velocities of `3_disp/data/dispersion.csv`) |
| `band_hz` | `null` | `[lo, hi]` Hz: only the measurements of `3_disp/data/dispersion.csv` in this band are inverted, e.g. to leave out frequencies with few pairs whose periods would set the depth nodes deeper than the data resolve (check the pairs per period in `4_inv/data/start_fit.csv` and the checkerboard); `null`: all |
| `vp_vs_ratio` | `null` | Vp / Vs of the forward calculation (starting model, inversion, checkerboard, and a model reference of `lant disp`); `null`: Brocher (2005), which gives Vp/Vs about 4.2–5.7 at Vs 0.25–0.4 km/s as in water-saturated sediment; set it (e.g. 1.8) where the near surface is dry; the ratio must be at least √2 (nonnegative Poisson ratio) and applies throughout the model; density stays Brocher's (methods, Limits) |
| `grid_km` | `null` | horizontal node spacing; `null`: median measured wavelength of the selected velocity kind in the inversion band / 3 rounded down to 1, 1.5, 2, 3, 4, 5, 7.5 × 10^k (lateral resolution ≈ one wavelength, at least three nodes sample it) |
| `depths_km` | `null` | depth nodes; `null`: from 0 in steps of max(shortest λ/4, depth/4) to past half the longest λ (Foti et al. 2018 §4.2.3), at round depths (methods §6); the last node is a fixed half-space |
| `start_model_file` | `null` | `depth_km Vs_km/s`; `null`: 1-D inversion of the median curves of the data used |
| `weight` | 0.15 | smoothing weight (dimensionless: rms relative travel-time misfit per rms relative velocity change over a third of the median wavelength, independent of the grid spacing, both terms are relative quantities; larger is smoother; `lant lcurve` shows the trade-off; not the weight of a DSurfTomo.in). Use 0.15 as a starting point and inspect the L-curve and resolution for your data |
| `iterations` | 6 | iterations of the 3-D inversion |
| `damping` | 0.03 | damping of relative velocity perturbation towards the starting model (same dimensionless units as `weight`); keeps nodes without rays near the starting model. Convention |
| `outlier_mad` | 3 | Huber IRLS threshold k × 1.4826 MAD on the relative residuals of a period, phase and group apart (Leys et al. 2013: 3 "very conservative"; pool nearby periods of the same kind when fewer than 20 rows; weight 1 when MAD is zero) |
| `vs_min_kms`, `vs_max_kms` | `null` | Vs bounds; `null`: 0.6 × slowest (rounded down) and 1.4 × fastest Vs of the starting model (rounded up) (convention) |

## checker

| Key | Default | Meaning and basis |
|---|---|---|
| `amplitude` | 0.1 | ±10 % of the starting model |
| `noise` | `auto` | per period and velocity kind, the robust standard deviation of the residuals of the 3-D model (1.4826 MAD, s) (Rawlinson & Spakman 2016: noise like the data); or a number in seconds |

## plots, cores

| Key | Default | Meaning |
|---|---|---|
| `plots.relief` | `auto` | relief under the maps: `auto` uses the `LANT_RELIEF` environment variable if set, otherwise GMT's `@earth_relief_03s` (needs internet; maps without relief when not available), a grid file, or `null` |
| `plots.sections` | `true` | areal array: draw the two automatic principal-axis sections (`sections.png`) and their lines on `slices.png` (`false` skips them; line arrays always draw the section along the line) |
| `plots.vs_range_kms` | `null` | colour range of Vs in the sections (`null`: 2–98 % of the model under the stations); each slice has its own colour range |
| `plots.slice_depths_km` | `null` | depths of the map slices (`null`: every inverted depth node, at most 12) |
| `plots.dpi` | 300 | resolution of the PNG figures |
| `cores` | `auto` | `auto`: 80 % of the idle CPUs (others can still work on a shared machine); or a positive integer. `lant init --cores N` uses N for indexing and writes it into the configuration for later steps. Omitting `--cores` keeps `auto` |
