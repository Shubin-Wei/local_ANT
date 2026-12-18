# Tutorial: from records to a 3-D model, one step at a time

[中文](tutorial.zh.md) | English

Run the steps one after the other and look at each step's figures and log before the next one. A step that is run again overwrites its own folder only; the steps after it then have to be run again as well. A step does not start on the results of an earlier one that stopped, ran after the steps that use it, or whose settings have changed since (for `lant clean` also the contents of the station table and the response files); it says which step to run again. Ctrl-C, `kill` or a batch system cancelling the job stops a step with its worker processes and records it as stopped; run it again to finish it (`lant clean` and `lant cc` reuse the days done). A worker process the system kills (often for lack of memory) stops the step with a message instead of leaving it waiting: run it with fewer `--cores`.

Every step writes into its own folder of the output directory:

| File | Content |
|---|---|
| `figures/` | the figures to check |
| `params.yaml` | the settings the step used, every value it derived with the rule that gave it, its status (running, finished, stopped) with the times it started and finished, when each earlier step finished (the results it used), and the versions of Python and the packages |
| `log.txt` | everything the step printed (with times), ending with the key numbers |
| `data/` | the results, the input of the next steps (not usually opened) |

## 0. Input and configuration

You need:

- a folder of continuous records in any format ObsPy reads (miniSEED, SAC, ...), in any layout;
- a station table with a header line, for example

  ```
  network station longitude latitude elevation
  XX S001 100.12345 30.12345 1520
  ```

  (CSV or whitespace separated; the network column may be left out; or a StationXML file). The names must be the codes in the record headers: lant matches them exactly and lists what does not match.

  Instruments moved during the survey (lines deployed one after another with the same nodes): add the columns `start` and `end` (UTC, `2026-09-15` or `2026-09-15T08:30:00`; empty: open), one row per place, as the epochs of a StationXML station. Only the records within a row's times are used, and every row becomes a station of its own, `XX.S001@1`, `XX.S001@2` ... in time order, so one project holds all the lines and the pairs between them that recorded at the same time;
- the slowest and fastest Rayleigh phase velocity you expect in the area (km/s), e.g. 0.2–1.5 on soft sediments, 1.5–3.5 on hard rock.

```bash
lant init -o my.yaml --raw /data/raw --stations stations.txt --out /data/out --velocity 0.3 3.0
```

For a line of stations add `--array line` (or set `data.array: line` in the file): `lant inv` and `lant checker` then draw sections along the line instead of depth slices and a checkerboard that varies along it. The default, `areal`, is for a 2-D array.

`lant init` reads the record headers, prints the days with records and writes `my.yaml` (a new file: it does not overwrite one) with suggested numbers for the first and last day, the sampling rate, the correlation band, the lag window, the segment length and the sub-stack length. The days are the run of consecutive days with the most station-days (the deployment): files with a wrong time (e.g. 1970-01-01) and the scattered records of installation or retrieval fall outside it. The sub-stacks are the groups of the jackknife error, which needs three: 24 hours, the daily correlations of Bensen et al. (2007), when the median pair recorded together for at least 3 days; `lant init` lists for each length how many pairs would have fewer than three and how large the correlation days would be. The suggested sampling rate is the highest the raw rate reaches by an integer factor: how high the measurements go is decided by the data. The log gives the size of the cleaned days; a lower `clean.fs_hz` (with `cc.fmax_hz` at most 0.4 times it) saves disk in proportion. Above each suggestion it writes the rule and the numbers of your array that gave it (for example `2 x v_fast 3 km/s / longest pair 9.8 km = ...`). Open the file and read it: every setting has a comment. Change what you know better (e.g. `data.response` if your stations do not all have the same instrument). [`examples/example.yaml`](../examples/example.yaml) shows a complete configuration written by `lant init`.

## 1. Cleaning the records: `lant clean -c my.yaml`

What it does: indexes the records, matches them to the stations, and writes every UTC day of every station cleaned: gaps kept as gaps, median removed, instrument response removed (if `data.response` is given), low-passed and decimated to `clean.fs_hz` (methods, section 2). Nothing is thrown away for its amplitude here; that is done segment by segment in `lant cc`.

Check:

- **`log.txt`**: the station matching (stations without records, records of stations not in the table, stations with several sensors), files that are not seismic records, days that were reused; a line for every day cleaned, and at least once a minute the station-days read so far.
- **`figures/stations.png`**: are all stations there, in the right place?

Results (in `data/`): `days/YYYY-MM-DD.h5` (one array per day: station × sample, NaN where there is no valid sample), `stations_used.csv`, `availability.csv`, `record_index.csv`. A day is cleaned again only when its raw files, the stations and channels read from them, the response files or the settings change.

## 2. Cross-correlation: `lant cc -c my.yaml`

What it does: reads the cleaned days, cuts them into segments, leaves out segments with gaps or large amplitudes, whitens the spectra and correlates every pair, and stacks (methods, section 3). The stations in `data.exclude_stations` and the days outside `data.start_date` / `end_date` are left out without cleaning again.

Check:

- **`log.txt`**: stations, pairs and days used, days that were reused; per station, the share of gap-free segments not used (detrended peak above `cc.max_over_std` × the station-day median detrended window RMS, or zero residual): the median, the largest with its station, and the stations above 50 %. A station that loses most of its segments was disturbed or broken; leave it out with `data.exclude_stations` if its correlations look wrong as well.
- **`figures/ccf_sections.png`**: correlations against distance, one panel per sub-band of the correlation band, side by side, with edges at periods on the 1-2-5 sequence (… 0.5, 1, 2, 5, 10 s), all periods below 0.5 s in one band (a narrower period range filters a trace to little more than a single period), e.g. 0.1–0.2, 0.2–0.5, 0.5–1, 1–2 and 2–20 Hz for 0.1–20 Hz. Each panel is an image (blue-white-red, clipped at its 98th percentile) of the correlations averaged in distance bins as wide as the station spacing (rounded to 1-2-5, so a line gives one trace per spacing; doubled until there are at most 250), each pair normalised to its largest value. The lags of a band reach 20 periods of its lowest frequency or 1.1 × the slowest velocity's arrival at the longest pair, whichever is shorter (rounded up to 1-2-5, at most `cc.maxlag_s`), and the distances reach as far as the slowest velocity gets in that time: high bands show the short distances their signal reaches. The log gives the lags, distances and bin width of each band. To redraw them from an existing `2_cc`: `python -m lant.plotting.cc_figures -c config.yaml`. Surface waves are a moveout between the two dashed lines (the velocity range). Seen on both sides of zero lag when the noise comes from all directions; mostly on one side when it comes from one direction.
- **`figures/ccf_time_*.png`**: three pairs: the stack with its signal window (grey) and noise window (blue), the sub-stacks in time order, and the signal-to-noise ratio of the stack of the first n sub-stacks with the growth as √n of random noise. The arrival should be stable and the ratio should grow with n, at most as fast as √n. A sub-stack that differs points at a station problem on that day (clock, instrument) or a strong local source. Leave such a station out with `data.exclude_stations`, or such days with `data.start_date` / `end_date`, and run the step again.
- **`figures/noise_direction.png`**: where the noise travels, one rose diagram per sub-band (north up, clockwise): each 10° sector shows the median signal-to-noise ratio of the branches whose energy travels to that geographic azimuth. The noise comes from the opposite side. A round rose means noise from all directions; a lobe means most of it comes from one side, and the measured velocities can be biased (methods, sections 1 and 5). A band without pairs long enough to keep their window clear of zero lag has no panel; the log names it.

Results (in `data/`): `stack.h5` (the stack), `days/*.h5` (sub-stacks of each day). `lant export-sac -c my.yaml -o DIR` writes the stack as SAC files for other programs, into a new folder (or one without SAC files).

## 3. Phase and group velocities: `lant disp -c my.yaml`

What it does: the reference curve, then the phase and group velocities of every pair with their jackknife errors, and quality control (methods, sections 4–5).

Before the first run, read from the correlation figures of `lant cc` how far the surface waves are seen, and give it as `disp.fj_max_distance_km` (the F-J spectrum then uses the pairs up to that distance; `null`: all pairs).

The velocities are measured on the symmetric component (`disp.branch: symmetric`, the default). `disp.branch: stronger` measures each pair on its branch with the higher signal-to-noise ratio; keep it as a fallback for noise from one side so strong that few pairs are left. It does not remove the 1/cos θ speed-up of noise arriving at an angle θ to the path, and in a synthetic test with 80 % of the noise from one sector the symmetric component still gave the smaller errors (parameters, `disp.branch`).

Check, in this order:

1. **`figures/fj_reference.png`**: the most important check of the whole chain. The image is the positive part of the F-J spectrum, normalised at each frequency (negative side lobes are 0). The black line (the reference) must lie on the **fundamental-mode** ridge, the slowest ridge at each frequency. If it jumps to a higher mode somewhere:
   - read one or a few points on the fundamental ridge from the figure and give them as `disp.fj_points: [[f_Hz, c_kms], ...]`: lant then follows the ridge through these points, as EGFAnalysisTimeFreq does after a click (one point is enough where the ridge is continuous);
   - or limit the picking to the frequencies where the fundamental mode is clear: `disp.fj_band_hz: [lo, hi]`;
   - or give a 1-D model (`disp.reference: model`, `disp.reference_file: model.txt` with columns `depth_km Vs_km/s`) or a curve (`disp.reference: file`, columns `frequency_Hz c_km/s`),

   then run `lant disp` again (red crosses: the guide points). The purple diamonds are the median of the measured phase velocities: they should lie on or near the reference. The [examples](../examples/README.md) (part 1) show a first higher mode that is stronger than the fundamental over a band of frequencies, and the ridge followed from one guide point.

   Where the ridge fades out (often at the high-frequency end) the picks scatter, and the smoothed reference can rise with frequency; its group velocity, around which the group arrival is searched, is then wrong, and the measured velocities with it. lant says so in the log ("WARNING: the reference phase velocity rises with frequency at ..."). Limit `disp.fj_band_hz` to the clear ridge. To measure beyond it, do as Bensen et al. (2007) and Lin et al. (2008): run `lant inv` on the measurements of the clear band and give its model as the reference of a second `lant disp`:

   ```yaml
   disp:
     reference: model
     reference_file: OUTPUT/4_inv/data/vs_model.csv
   ```

   With the 3-D model (`vs_model.csv`) every pair gets its own reference, the model's phase velocity averaged along the line between its stations (Levshin & Ritzwoller 2001); with the 1-D starting model (`start_model.csv`) all pairs share one.

   When the F-J reference covers the measurement band, none of this is needed. The cycle count is chosen from the reference only at the first frequency of each run, where most paths are about 2 wavelengths long and neighbouring counts differ by about 50 % in velocity, so differences between pairs of up to ten-odd percent do not change it; higher frequencies follow the phase. The reference also sets the window of the group arrival (reference group velocity ±`disp.group_window`), so another reference changes which frequencies are accepted, and the accepted values lean towards the reference: a slower reference accepts more of the slow pairs. Use the 3-D model as the reference once: repeating `lant inv` and `lant disp` with each new model pulls the measurements towards the model (the log reminds you; methods, section 4).

   On a line array the F-J spectrum is often unclear (few pairs, unevenly spread distances). Then use a 1-D model or a curve from a nearby areal array or from the literature (`disp.reference: model` or `file`).
2. **`data/median_vs_reference.csv`**: a deviation of 20 % or more, or one that jumps between frequencies, means wrong cycle counts (the reference is wrong); a steady offset of a few percent is a real difference from the reference.
3. **`figures/phase_curves.png`**, **`figures/group_curves.png`**: every accepted curve (darker where many overlap), the median, the 16–84 % range and the reference, and below the number of pairs at each frequency. Where the 16–84 % range of the phase velocities departs from the reference by more than `disp.reference_error`, the cycle counts at those frequencies rest on a broken premise: use the 3-D model of a first inversion as the reference once, or leave these frequencies out with `inv.band_hz`. A band that stays close does not prove the counts right (methods, section 5, step 6); **`figures/rejections.png`**: at each frequency the share of the pairs accepted and of those rejected, stacked, each rejected value under the first of its reasons (reason names in methods, section 5).
4. **`figures/pair_*.png`**: three example pairs: the correlation with the window between the two velocities, the group-velocity image (left) and the phase-velocity image (right; its crests are the possible cycle counts), each with the reference (dashed). The accepted phase velocities should lie on one crest and the group velocities on the energy maximum.

Do not loosen the quality control to get more points: the numbers in `disp` have the bases listed in [parameters.md](parameters.md).

Results (in `data/`): `dispersion.csv` (the accepted values, one row per pair and frequency, columns `c_kms` and `u_kms` with their jackknife errors `sigma_kms` and `u_sigma_kms`, a rejected one left empty; the input of `lant inv`), `measurements.h5` (all values and the reasons of every rejection), `reference.csv`, `fj.h5`, `median_vs_reference.csv`.

## 4. 3-D inversion: `lant inv -c my.yaml`

What it does: the average curves, the depth nodes and the 1-D starting model, the grid, and the direct 3-D inversion of the phase travel times, the group travel times or both (`inv.data`; methods, section 6). The derived numbers (depth nodes, grid spacing, Vs bounds) are printed and kept in `params.yaml`; to change one, write it into `inv` and run again.

Check:

- **`figures/start_model.png`**: does the starting model fit the average curve?
- **`figures/residuals.png`** and `data/residuals.csv`: the residuals of the final model should be smaller than those of the starting model; the rms per period tells where the model fits worse.
- **`figures/paths.png`**: where the data are. On a line array, where the paths would lie on top of each other on a map: (a) each path from station to station at its period, along the line; (b) the derivative weight sum of the inversion (the sum of the derivatives of all travel times at a node: path density and depth sensitivity together) along the line against depth.
- **`figures/slices.png`**, **`figures/sections.png`**: the model at every inverted depth node (at most 12) and along the two sections drawn on the slices. Interpret it only where the resolution test recovers the anomalies.

Results (in `data/`): `vs_model.csv` (lon, lat, depth, Vs, dVs in % of the starting model, DWS: 0 means no data at that node; the last depth is the fixed half-space below the inverted nodes), `start_model.csv`, `start_fit.csv`, `residuals.csv`, and `dsurftomo/` (the project in DSurfTomo's format, which the original DSurfTomo also runs; its `DSurfTomo.in` holds lant's weight, damping and outlier factor, whose scale differs from the original's: set them again before running the original).

**Smoothing weight: `lant lcurve -c my.yaml`.** `inv.weight` trades the relative travel-time misfit against the relative roughness of the model; both are relative, so the value does not depend on the size of the array, but the noise of the data does, and the default 0.2 is only a start. `lant lcurve` runs the inversion again with weights from 0.02 to 2 (`--weights` to give others) and draws `5_lcurve/figures/lcurve.png`, the rms roughness against the rms residual of each final model, over the travel times every weight kept (Hansen 1992). Take the weight near the corner of the L (the log gives the point of largest curvature), set `inv.weight` and run `lant inv` again. Each weight costs one inversion.

## 5. Resolution test: `lant checker -c my.yaml --size KM`

Checkerboard of cells `--size` km, ±10 % (`checker.amplitude`), with noise as in the data; `--flip-depth KM` reverses the pattern below that depth. Run several sizes, e.g. 2, 3 and 4 times the grid spacing (at least 2 times: at cells of one spacing the pattern is zero at every node):

```bash
lant checker -c my.yaml --size 1.5
lant checker -c my.yaml --size 3
lant checker -c my.yaml --size 3 --flip-depth 0.5
```

Check `figures/checker.png` (input and output at each depth) and `data/recovery.csv` (correlation and slope per depth; the slope is the fraction of the anomaly recovered). `data/model.csv` holds the true and recovered perturbation of every node, for figures of your own.

## Odd figures of real data: causes and what to do

Common sights in the logs and figures of field data, what usually causes them, and the setting that deals with them.

| Step / figure | What you see | Physical or data cause | What to do |
|---|---|---|---|
| `lant init` log | the suggested `clean.fs_hz` and `cc.fmax_hz` are high, and the cleaned days would take hundreds of GB | `cc.fmax_hz` follows from the Nyquist frequency of the raw rate, not from how high the array can measure | lower `clean.fs_hz` to suit the highest frequency you want to measure, with `cc.fmax_hz` ≤ 0.4 × `clean.fs_hz`; if unsure, start lower and decide from the `2_cc` figures |
| `lant init` log | days that are obviously wrong (e.g. 1 January of some year) or scattered days with few stations | loggers whose clock was not locked; installation and retrieval | `lant init` takes the run of consecutive days with the most station-days; set `data.start_date` / `end_date` by hand if needed |
| `lant clean` progress | the count of station-days does not move for minutes | several days are being read in parallel from large files | normal: wait, do not stop and start again |
| `ccf_sections.png` | vertical stripes at even spacing, the same at every distance | narrowband spectral lines (logger clock, machinery); the WARNING of the `lant cc` log lists their frequencies | write these frequencies into `cc.notch_hz` and run `lant cc` again |
| `ccf_sections.png` | at long distances only one branch is strong | the noise sources are not evenly spread | look at `noise_direction.png`; keep `disp.branch: symmetric` (`stronger` raises the signal-to-noise ratio but does not remove the 1/cos θ speed-up of noise arriving at an angle) |
| `ccf_sections.png`, low bands | energy near zero lag, or faster than the line of the fastest velocity | distances comparable to the wavelength (near field), body waves, sources at an angle | nothing to change: `lant disp` rejects paths shorter than `disp.min_wavelengths` wavelengths; do not widen `data.velocity_range_kms` for it |
| `ccf_sections.png`, high bands | the moveout reaches only a few km, farther traces are noise | attenuation and scattering | nothing to change: `lant disp` rejects by signal-to-noise ratio; do not lower `disp.snr_min` |
| `noise_direction.png` | the lowest band has no panel | no pair is long enough for its signal window to stay clear of zero lag (the log names the band) | normal |
| `ccf_time_*.png` | the strongest arrival is faster than the fastest velocity, on one side only | a noise source at an angle to the path, or body waves | it tells the directionality of that pair; `lant disp` deals with it through its windows and quality control |
| `fj_reference.png` | no continuous ridge at the high-frequency end, the F-J maximum jumps up and down | no coherent fundamental mode in that band | limit `disp.fj_band_hz` to the clear ridge, or use a model reference after `lant inv` (next row) |
| `fj_reference.png` | strong energy above the fundamental ridge | higher modes or body waves | nothing to change while the picks stay on the fundamental ridge; where they jump to it, give `disp.fj_points` |
| `lant disp` log WARNING, `group_curves.png` | the reference phase velocity rises with frequency; the red reference group velocity goes up and down, and continuous group-velocity ridges are rejected | the F-J picks are smoothed and then differentiated, which amplifies their errors | run `lant inv`, then `lant disp` again with `disp.reference: model` and `disp.reference_file: OUTPUT/4_inv/data/vs_model.csv` (a reference along each path, section 3); the log gives the share of phase velocities that moved by more than half a cycle |
| `phase_curves.png` | over a band of frequencies the 16–84 % range lies off the reference by more than `disp.reference_error` | the reference is too far from many pairs where their cycle count is set (strong lateral variation, or a wrong reference) | run `lant inv`, then `lant disp` once more with the 3-D model as the reference (row above; only once), or leave these frequencies out with `inv.band_hz`; a range close to the reference does not prove the cycle counts right |
| `rejections.png` | at low frequencies mostly `path short`, at high frequencies mostly `no arrival` and `snr`, `cycle ambiguous` growing at middle to high frequencies | the aperture limits the longest period, the signal-to-noise ratio the highest frequency, the reference error the cycle count | normal; keep the quality control as it is |
| `pair_*.png` | the phase-velocity image has a vertical break at one frequency | a narrowband spectral line | as above, `cc.notch_hz` |
| `paths.png`, `lant inv` log note | a period has only a few dozen paths on a few stations, and its final rms is larger than its starting rms | only the longest pairs reach the wavelength limit at that period | leave it out with `inv.band_hz`, or keep it and do not rest the interpretation on it |

## When something goes wrong

Each step stops with a message that says what is missing or inconsistent and what to change. The log of the step (`log.txt`) has the full history. Problems with the data (unreadable files, stations that do not match) are listed, never silently skipped.
