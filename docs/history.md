# Version history

[中文](history.zh.md) | English

Earlier versions: see the git tags (`v1.5.0`, `v2.0.0` – `v2.0.2`) and their documents.

## 3.1.0 (2026-11-27)

**New step `lant clean`** before `lant cc`: every UTC day of every station is cleaned (gaps kept, median removed, response removed if given, low-pass and decimation) and written to `1_clean/days/YYYY-MM-DD.h5`, with `availability.csv` and `figures/availability.png` (hours of data per station and day). `lant cc` reads these days; it can be run again with other settings, stations or days without reading the raw records.

**Group velocities.** `lant disp` measures the Rayleigh group velocity of every pair (envelope maximum at the instantaneous frequency) with its own jackknife error and quality control; `dispersion.csv` has the columns `c_kms`, `sigma_kms`, `u_kms`, `u_sigma_kms`. `lant inv` inverts the phase travel times, the group travel times or both (`inv.data`, default `phase`).

**Synthetic example** (`examples/synthetic`): noise records over two 1-D models (measured against theoretical dispersion) and travel times through a 3-D model with a basin, a fault zone and a buried body (true against recovered model), with a spike test and a checkerboard.

- `cc.fs_hz` is now `clean.fs_hz`; `record_index.csv`, `stations_used.csv` and the station map are in `1_clean`.
- Result folders: `1_clean`, `2_cc`, `3_disp`, `4_inv`, `5_checker_*`.
- Suggested sampling rate and upper frequency (`lant init`): `clean.fs_hz` is the highest whole-number rate reachable from every raw rate, `cc.fmax_hz` = 0.4 × `clean.fs_hz` (Nyquist theorem). The rule of 3.0.0 (mean interval of the pair distances) gave hundreds of hertz for arrays with many pairs.
- `lant cc` applies `data.exclude_stations` and `data.start_date` / `end_date` to the cleaned days; it stops if the days were cleaned at another rate or with a response pre-filter narrower than the correlation band.
- Figures redrawn in the style of journal figures: correlations per sub-band with a lag axis fitted to the array (`ccf_<band>Hz.png`); per pair the stack, sub-stacks and signal-to-noise ratio against stacking (`ccf_time_*.png`); dispersion curves with median and standard deviation (`phase_curves.png`, `group_curves.png`); one `rejections.png` for phase and group velocities; example pairs with the correlation, phase- and group-velocity images; paths, slices, sections (`sections.png`, replacing `profiles.png`) and checkerboards with GMT. `average_curve.csv`, `start_fit.csv` and `residuals.csv` of `lant inv` have a column `velocity` (phase or group).
- `examples/example.yaml`: a complete configuration written by `lant init`.
- Reference curve from the F-J picks: smoothed with rloess against period (span 0.3), as GSpecDisp does for its average curve (Sadeghisorkhani et al. 2018), instead of one cubic in ln f over the whole band, which missed real curves by 10–20 % where the picks were right.
- `disp.fj_points`: guide points on the fundamental ridge; the reference then follows the ridge through them, as EGFAnalysisTimeFreq picks a curve through clicked points (Yao et al. 2006). For a band where a higher mode is the strongest ridge.
- Dispersion of a column (inversion): where the root search finds no root at some period with DSurfTomo's step, it is repeated with steps ten and a hundred times smaller (a steep increase of Vs with depth made the search step over the fundamental mode and stop the inversion).
- `examples/example.yaml` (was `example.yaml`).
- `lant disp` warns where the F-J reference phase velocity rises with frequency by more than one velocity step of the F-J image (its group velocity, around which the group arrival is searched, is then above the phase velocity): on a fading F-J ridge, the smoothing following scattered picks. `disp.reference_file` of a model may be lant inv's `start_model.csv` (for a second `lant disp` with the 1-D model of the first, Bensen et al. 2007).
- `disp.reference: model` takes lant inv's `vs_model.csv` as well: each pair gets its own reference, the 3-D model's phase velocity averaged along its path (Levshin & Ritzwoller 2001). In a laterally varying synthetic array (part C of the example) it keeps more of the pairs that differ most from the average.
- The phase-matched filter and the cycle tracking use the group times at the instantaneous frequencies (as AFTAN), no longer the envelope maxima at the filter centres; these are off by up to a period where the dispersion is steep, and part of the pairs slipped by a cycle there.
- `lant disp` compares its phase velocities with those of the `dispersion.csv` it replaces: how many moved by more than half a cycle, how many are new or no longer accepted (log and `summary.txt`). With a 3-D reference, passes are repeated until few move.
- Round numbers: the horizontal grid (median wavelength / 3) rounded down to 1, 1.5, 2, 3, 4, 5, 7.5 × 10^k; depth nodes at round depths (first step 1, 2 or 5 × 10^k km, then 1, 1.5, 2, 3, 4, 5, 7.5 × 10^k km: 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.75 …); the suggested `cc.fmin_hz` rounded down to the same numbers.
- Correlation figures (`ccf_<band>Hz.png`): sub-bands with edges at periods on the 1-2-5 sequence and all periods below 0.5 s in one band (0.1–0.2, 0.2–0.5, 0.5–1, 1–2, 2–20 Hz for 0.1–20 Hz), labelled with frequencies and periods; image and wiggles averaged in distance bins of the station spacing rounded to 1-2-5 (at most 250 bins), every bin with a pair drawn, panels of equal height; per band lags to 20 periods of its lowest frequency or the slowest arrival at the longest pair, whichever is shorter, and distances to where the slowest velocity gets in that time (were sub-bands of equal width in log frequency, at most a factor 4, and 100–250 bins in the image but 30–50 wiggles of at least 3–10 pairs each: too few traces to see the moveout on a line). `python -m lant.plotting.cc_figures -c CONFIG` redraws them from an existing `2_cc`.
- Line arrays (`data.array: line`): `lant inv` draws the section along the line and no depth slices; `lant checker` draws the input and the recovered checkerboard along the line.
- Pair figures (`3_disp/figures/pair_*.png`): the group-velocity image on the left and the phase-velocity image on the right, both in the energy colours, as EGFAnalysisTimeFreq shows them.
- `lant inv`: a period with fewer pairs than the average curve needs (max(5, min(50, pairs / 4))) is left out of the 3-D inversion too; `summary.txt` gives the median time per iteration and the LSMR iterations.
- Dispersion of a model column in which Vs decreases with depth: root search in steps of 0.0005 km/s instead of 0.005 km/s. With the coarser step the search could jump to a higher mode or find no root (the 3-D inversion then stopped).
- `lant disp` no longer stops on a pair whose data all come from one sub-stack.
- Instantaneous frequency from two one-sample phase steps (was one step over two samples, which wraps above a quarter of the sampling rate).
- `disp.fj_max_distance_km`: the F-J spectrum of the pairs up to that distance (CC-FJpy integrates over the pairs it is given).
- Measurement frequencies on the 1-2-5 grid: in each segment 1–2, 2–5, 5–10 × 10^k Hz, steps of a tenth of its lower end (1.0, 1.1, … 1.9, 2.0, 2.2, … 4.8, 5.0, 5.5, … 9.5, 10 Hz; neighbours 4–10 % apart, about the relative spacing of the log-spaced grids of AFTAN and EGFAnalysisTimeFreq, in round numbers); `lant inv` uses every fifth (1, 1.5, 2, 3, 4, 5, 7.5 × 10^k Hz). Replaces `disp.per_octave` and `inv.per_octave`.
- The width of the Gaussian filters follows the pair distance as in EGFAnalysisTimeFreq (α 5 at 0 km, 8 at 100 km, 12 at 250 km, 20 at 500 km); replaces `disp.alpha` (5 for every pair), the same for the paths of a dense array.
- Maps, sections, checkerboards and ray paths drawn through PyGMT (in place of shell scripts of GMT commands; the environment installs PyGMT ≥ 0.19 and GMT ≥ 6.4), in Times type as the other figures; scale bar about a fifth of the map width at any size; sections sampled at a fixed number of points (any length); end labels above the station symbols; a line array no longer needs a convex hull.
- Fixes: `lant clean` looks the response up at the record's start (a station's first day, installed after 00:00, failed); `lant disp` reads the previous `dispersion.csv` with station names as text (node names such as `001`); the end taper of the narrow-band filters at most half the branch (`maxlag` below 1 s failed); `lant cc` counts the pair sums in the memory of a day and keeps one copy of them; `lant disp` workers open the day files once. Unused ports of DSurfTomo removed (its single-precision LSMR, quartile rejection, smoothing rows, and the Vp and density kernels that were always zero).
- Terminal and logs: progress lines where steps were silent (reading the record headers, the F-J spectrum, the 3-D reference, the stages of every inversion iteration); standard error and, when a step stops, the full traceback in its `log.txt`, the command line saying where; fewer than three sub-stacks reported by `lant cc` at once. `lant init` prints the disk space of the cleaned days. `4_inv/params.yaml` lists the fixed constants of the inversion with their basis. Settings of `lant inv` and `lant checker` are checked on entry; stations on a straight line with `data.array: areal` and an F-J distance limit leaving fewer than two pairs give a message with the remedy. Maps and checkerboards leave out `data.exclude_stations`. Worker processes limit their BLAS threads through `threadpoolctl` (new dependency).

## 3.0.0 (2026-11-27)

**How to run.** Steps run one after the other, each checked before the next: `lant cc`, `lant disp`, `lant inv`, and `lant checker` for the resolution test. `lant init` writes the configuration with suggested values and their rules. Every step writes `params.yaml` (settings used and values derived, with rules), `log.txt`, `summary.txt` and its figures. Project folders of 2.x are not read.

**Unchanged methods**: reading and decimating the records, response removal, segments with amplitude rejection and cross-coherence, linear stack; the F-J spectrum (Wang et al. 2019); FTAN group arrival, phase-matched filter, π/4 phase, cycle count followed with the group delay; the 3-D inversion (DSurfTomo's forward, rays and kernels with lant's regularization, rejection and solver).

**Changed**

- Damping towards the starting model is back (`inv.damping`, default 0.1), with smoothing weight 0.5, both as means over the parameters.
- Reference curve: from the F-J spectrum (largest value per frequency in `disp.fj_band_hz`, cubic fit, no extrapolation), from a 1-D model (`disp.reference: model`, new), or from a curve file.
- Cycle count: set at the lowest usable frequency where the path is at most 1/(2 × `disp.reference_error`) wavelengths (theory: half a branch spacing), replacing the empirical 1–3.5 wavelength anchor band.
- Jackknife: each sub-stack (`cc.substack_hours`, default one per day) is one group.
- Quality control reduced to SNR, wavelength, jackknife, one run per pair; the group-pick deviation, side-lobe, group/phase consistency and first SNR gate were removed.
- Suggested upper frequency from the F-J aliasing rule of Wang et al. (2019, eq. 14).
- Records are read directly; there is no cleaned archive. Processing days are UTC days.
- Maps with GMT through PyGMT (relief from GMT's remote data when available); other figures with matplotlib.
- Results of the stack can be written as SAC (`lant export-sac`).

**Removed**: detection and removal of 1-s logger pulses; station diagnosis after the stack (replaced by the sub-stack figure); line-specific F-J ridge tracking and zoned F-J; assignment of records by serial number and time, fuzzy station-name matching; confirmation gates, manifests, provenance files and step reports in project folders; starting-model and regularization controls (rerun with other settings instead); synthetic examples.
