# Methods: principles, formulas and sources

[中文](methods.zh.md) | English

This page says what every step computes, why, and on what it rests. Each number in the configuration is listed with its basis in [parameters.md](parameters.md); how to run the steps is in [tutorial.md](tutorial.md).

A value that is a choice rather than a result of theory is marked "convention".

## 1. Why correlations of noise give surface waves

If the noise field is diffuse (sources distributed evenly around the stations, or enough scattering), the time derivative of the cross-correlation of the records at two stations A and B is proportional to the Green's function between them and its time reverse (Snieder 2004; Wapenaar 2004; Wapenaar et al. 2010):

  dC_AB(τ)/dτ ∝ −G(x_B, x_A, τ) + G(x_B, x_A, −τ).

Sources in line with the two stations (the stationary-phase zones) add up coherently; other sources cancel out in the stack. Sources at the surface excite mainly surface waves, which spread over a surface (amplitude ∝ 1/√r) and dominate the correlations of vertical records: these are fundamental-mode Rayleigh waves, which lant measures.

In a laterally uniform medium with phase velocity c(ω) the spectrum of the correlation of two stations r apart is (Aki 1957; Tsai & Moschetti 2010)

  C(r, ω) ∝ J₀(ω r / c(ω)).

lant uses this relation twice: for the array F-J spectrum (section 4) and for the phase of two-station measurements, whose far-field form is J₀(x) ≈ √(2/πx) cos(x − π/4) (section 5).

**Limits.** Uneven noise sources bias the travel times (Tsai 2009); lant does not correct this, and the result holds where the noise is close to isotropic. `2_cc/figures/noise_direction.png` shows how uneven the noise of the array is (section 3). Higher modes can be stronger than the fundamental mode where soft layers lie on hard rock; the reference curve has to be checked for that (section 4).

## 2. Cleaning the records (`lant clean`)

- **Index.** Every file under `data.raw_dir` is read once with ObsPy (headers only); `1_clean/data/record_index.csv` lists every record.
- **Stations.** A record belongs to a station of the table when its network and station codes match the table (or its station code alone, for a table without networks). Names are never guessed; what does not match is listed in the log.
- **Channel.** `data.channel` (default `*Z`): the vertical component. A sensor pointing down is multiplied by −1, file by file: dip +90 in `data.response` when it gives a dip, otherwise SAC `cmpinc` 180.
- **Day.** Each UTC day of each station is put on its exact sample grid (Lanczos resampling only if a record is off the grid by more than 5 % of a sample, file by file before the files are merged). Gaps stay gaps (no interpolation, no zero filling). The median of each gap-free piece is removed (the offset of a recorder can change across a gap).
- **Instrument response** (only when `data.response` is given): removed to ground velocity with ObsPy, with a pre-filter that is flat inside the correlation band `cc.fmin_hz`–`cc.fmax_hz` (Bensen et al. 2007, sect. 2.1), piece by piece: a gap-free record is cut where an epoch of its channel in the response file begins or ends, so each piece takes its own response and orientation, and the samples within the cosine taper at the ends of a piece (two periods of half `cc.fmin_hz`) are not valid. Without response files the records are used as they are. This is exact only when every station has the same instrument: the cross-coherence (below) removes the amplitude response, and the phase responses of identical instruments cancel in every pair.
- **Decimation** to `clean.fs_hz`: zero-phase 8th-order Butterworth low-pass at 0.8 × the new Nyquist frequency, then every q-th sample (q a whole number). A decimated sample counts as valid only if the raw data within ±max(1 s, 50 samples) were all present (with responses removed, at least the taper above).
- **Merging files**: samples that are NaN or infinite are gaps before the records of a station are merged, so another file covering the same time fills them; overlapping files with different finite values leave a gap.
- **Output**: one HDF5 file per day, `1_clean/data/days/YYYY-MM-DD.h5`, an array station × sample with NaN where no sample is valid, and the hours of valid data per station (`availability.csv`). Nothing is removed for its amplitude in this step: whether a stretch of record is used depends on the segment length, so it is decided in `lant cc` (section 3).

## 3. Cross-correlation and stack (`lant cc`)

1. **Segments** of `cc.segment_s`, overlapping by `cc.overlap` (Welch averaging; Seats et al. 2012). A segment is not used if it contains a gap, has identical samples, or if its largest |amplitude| exceeds `cc.max_over_std` × the robust standard deviation of the station-day, 1.4826 × median(|x − median(x)|) (earthquakes and glitches; `max_over_std` of NoisePy, Jiang & Denolle 2020; 1.4826 MAD: Rousseeuw & Croux 1993; Leys et al. 2013). The plain standard deviation of a day with a blast is inflated by the blast and lets through segments many times the noise; the MAD of Gaussian noise times 1.4826 is its standard deviation, whatever a small part of the day holds. The log gives, per station, the share of gap-free segments not used (median, largest, stations above 50 %). This replaces the temporal normalisation (one-bit or running-mean) of Bensen et al. (2007): a disturbed segment is left out instead of being flattened. Each segment: linear trend removed, 5 % cosine taper.
2. **Cross-coherence** (Xu et al. 2021 compared normalisations for high-frequency dense arrays and recommend it):

   C_ij(f) = F_i*(f) F_j(f) / (|F_i(f)| |F_j(f)|),

   that is, both spectra are whitened (Bensen et al. 2007) and only the phase difference is kept. The band `cc.fmin_hz`–`cc.fmax_hz` is kept, with quarter-octave cosine edges.
3. **Sub-stacks**: the segments of `cc.substack_hours` hours are averaged in the frequency domain and transformed to lags −`maxlag`…+`maxlag`. A positive lag means energy travelling from station 1 to station 2 of the pair (names in sorted order). FFT correlation is circular. After rounding to samples, the segment length N must satisfy N ≥ 2L + 1 for maximum lag L. Otherwise positive and negative lags share samples.
4. **Stack** (`cc.stack_method`): each pair uses only segments that pass both stations’ checks. `linear`: each sub-stack weighted by its number of joint segments, which gives the mean of all segments (linear stack, Bensen et al. 2007). `robust` (default): the same mean with each sub-stack’s count multiplied by a Huber weight (Huber 1981), iterated five times from the median trace; robust stacking of sub-stacks follows Pavlis & Vernon (2010) and was compared for noise correlations by Yang et al. (2023). A sub-stack’s misfit is √count × its L2 distance from the stack; a misfit above median + 2 × max(1.4826 MAD, 0.25 median) of the pair’s misfits gets the weight (threshold / misfit)². The weight is one number per sub-stack, so the waveform is not altered; on stationary noise the robust stack equals the linear one, while a day or hour dominated by a passing source counts less. The weights (count × Huber weight) are stored in `stack.h5` and the jackknife of `lant disp` leaves out each sub-stack with its weight. Pairs with no joint segment have a zero trace and a `count` of 0.

**Noise direction** (`2_cc/figures/noise_direction.png`; Stehly et al. 2006; Yang & Ritzwoller 2008): per sub-band, the signal-to-noise ratio of each branch of each pair (the largest |amplitude| between the arrivals of the fastest and the slowest velocity over the rms after that window, the windows of section 5), plotted at the geographic azimuth the energy travels to: the positive lags at the azimuth from station 1 to station 2, the negative lags at that azimuth + 180°, so the station order does not matter; the rose diagram shows the median in 10° sectors. The noise comes from the opposite azimuth. Only pairs at least `disp.min_wavelengths` wavelengths of the fastest velocity long (the signal window clear of zero lag) whose window ends inside the lags are used; a band without such pairs has no panel and is named in the log.

Tf-PWS (Schimmel et al. 2011) is not used: phase weighting changes the waveform in a way that depends on the data, and the measured quantity here is the phase itself.

## 4. Reference curve (`lant disp`, part 1)

The reference curve does three things: it sets where the group arrival is looked for, it fixes the 2π ambiguity (cycle count) of the phase, and the frequencies where it is defined are the frequencies measured. Its values are not a term of the measurements, but a wrong reference group velocity puts the search window off the arrival and changes them (lant warns where the reference rises with frequency, the usual sign of this). Three sources, as in the literature (`disp.reference`):

| Source | What it is | Used by |
|---|---|---|
| `fj` | the F-J spectrum of this array | dense-array studies (Wang et al. 2019; Li et al. 2021) |
| `model` | phase velocities of a 1-D Vs model (`depth_km Vs_km/s`); or of lant inv's 3-D model (`vs_model.csv`), averaged in slowness along each pair's straight path, one reference per pair | Bensen et al. (2007), Lin et al. (2008): predictions of a model; Levshin & Ritzwoller (2001): of a 3-D model along the path |
| `file` | a curve `frequency_Hz c_km/s`, e.g. picked by hand from the F-J figure | the automatic mode of EGFAnalysisTimeFreq (Yao et al. 2006) |

**F-J spectrum** (`disp.fj_method`: `mfj` default, `fj` classic; Wang, Wu & Chen 2019; Xi et al. 2021):

  I(ω, c) = ∫ C(r, ω) J₀(ωr/c) r dr   (`fj`),   or   Re[∫ conj(C₊(r, ω)) H₀⁽¹⁾(ωr/c) r dr]   (`mfj`),

largest where c is the phase velocity of a mode. By default (`mfj`, Modified F-J; Xi et al. 2021; `CC-FJpy`), lant transforms the causal symmetric correlation into cosine + i sine components and integrates with the Hankel function H₀⁽¹⁾ = J₀ + i Y₀, which suppresses crossed artifacts from incoming waves. In both modes lant keeps max(I, 0), the positive main lobes, as Wang et al. (2019) and CC-FJpy show the spectrum: J₀ has negative side lobes, and |I| would turn them into false ridges beside the real ones. The integral is the trapezoidal rule over the sorted pair distances (double precision), the pairs at one distance averaged first (the rule needs distinct distances; a regular array has many equal ones). The pairs are those up to `disp.fj_max_distance_km` (default `null`: all): CC-FJpy integrates over the pairs it is given, and F-J studies choose the distance range of their pairs. Read the distance to which the surface waves are seen from the correlation figures of `lant cc`. The spectrum is free of spatial aliasing for k ≤ π/Δr, where Δr is the sampling interval of the pair distances (Wang et al. 2019, eq. 14). The distances of an irregular areal array fill the range densely; those of a line of stations Δx apart are multiples of Δx, so its spectrum is aliased above f = c/(2Δx), and `lant disp` says from which frequency (limit `disp.fj_band_hz` below it).

**Automatic picking.** At each frequency in `disp.fj_band_hz`, lant finds positive local peaks strictly inside `data.velocity_range_kms`. It divides their heights by the tallest candidate height at that frequency. Following the [curve objective in pysismo](https://github.com/bgoutorbe/seismic-noise-tomography/blob/master/pysismo/pscrosscorr.py#L2824), dynamic programming selects the path that maximises ΣA − w Σ(Δc)², where A is normalised height and Δc is the speed change between adjacent frequencies in km/s. At the default `disp.fj_smoothness` of 10, a 0.1 km/s step costs 0.1. A row without candidates has no pick and the search restarts after the gap. Set the weight to 0 for independent maxima, discarding any maximum on a scan edge.

**Guide points and reference curve.** When supplied, `disp.fj_points` take precedence. Each point fixes the nearest positive interior peak in the closest log-frequency row with peaks. Dynamic programming uses all guides simultaneously and chooses the path through the peaks that maximizes the sum of square roots of normalized peak heights minus 10 times the integrated squared slope in log frequency and log velocity. This lets the path follow a weaker ridge between guides. Blank frequency rows contribute no picks. All picks receive parabolic sub-grid refinement and robust local linear smoothing against period (rlowess, span 0.3, at least 7 neighbours, Cleveland 1979). The reference interpolates in ln f between picks, including across missing rows, with no extrapolation. A persistent higher mode or spatial alias can still dominate. Check the fundamental ridge in `3_disp/figures/fj_reference.png` and adjust the guide points or band as needed.

Reference group velocity: U = c / (1 − d ln c / d ln f) (Bensen et al. 2007, eq. 7).

**A 3-D model as the reference: once.** The reference sets the window of the group arrival and the cycle count, so the accepted values lean towards it. Use the model of a first inversion as the reference of one more `lant disp` at most. Repeating `lant inv` and `lant disp` with each new model pulls the measurements towards the model: the misfit falls without the data getting better. lant writes a reminder in the log when it reads a 3-D model as the reference.

## 5. Two-station phase and group velocities (`lant disp`, part 2)

For each pair and each measurement frequency f (the 1-2-5 grid: in each segment 1–2, 2–5, 5–10 × 10^k Hz, steps of a tenth of its lower end, i.e. 1.0, 1.1, … 1.9, 2.0, 2.2, … 4.8, 5.0, 5.5, … 9.5, 10 Hz; neighbours 4–10 % apart, about the constant relative spacing of the log-spaced grids of AFTAN and EGFAnalysisTimeFreq, in round numbers):

1. **One-sided signal** (`disp.branch`): by default the symmetric component, the average of the positive lags and the time-reversed negative lags (Bensen et al. 2007). With `stronger`, each pair's branch (positive or negative lags) with the higher signal-to-noise ratio, chosen once on the stack and kept for its delete-one-group stacks (step 7), for noise that comes mostly from one side (Bensen et al. 2007; Yang & Ritzwoller 2008); `measurements.h5` keeps the side of every pair (`side`: 0, 1, −1). The stronger branch raises the signal-to-noise ratio and the number of pairs kept; it does not remove the bias of noise arriving at an angle θ to the path, which makes the apparent velocity 1/cos θ too fast. In a synthetic test (the 100-station array of the synthetic example, 24 h, 80 % of the noise sources in one 45° sector, station names in random order, `disp.snr_min` 5) the symmetric component was the better choice even there: absolute error of c median / 95th percentile / share off by half a cycle or more 1.13 / 6.75 / 8.23 % with 2981 pairs, against 1.38 / 8.46 / 10.14 % with 2847 pairs for `stronger`; with noise from all directions 0.64 / 4.40 / 6.96 % (2999 pairs) against 0.70 / 5.08 / 7.20 % (2575 pairs).
2. **Narrow-band filters**: Gaussian, G(f′) = exp[−α ((f′ − f)/f)²] (constant relative width, FTAN; Levshin & Ritzwoller 2001). With `disp.alpha_mode: distance`, α follows the pair distance as EGFAnalysisTimeFreq takes it (Yao et al. 2006): 5 at 0 km, 8 at 100 km, 12 at 250 km, 20 at 500 km, linear in between. With the default `disp.alpha_mode: wavelength`, α = clip(max(α_dist, 5 √(max(N_λ, 3)/3)), 5, 50), where N_λ = r f / c_ref, so short paths stay wide enough to avoid zero-lag leakage while paths of many wavelengths use narrower filters to reduce L2 group-velocity bias on steep dispersion curves.
3. **Group arrival** t_g: the maximum of the envelope between r/((1+w)U_ref) and r/((1−w)U_ref), w = `disp.group_window`. A maximum on the edge of this window is not an arrival. **SNR**: the envelope at t_g divided by the rms of the filtered signal from two periods after the window to the end of the lag window (at least its last 15 %), leaving out the last second, where the filters' input is tapered.
   **Group velocity** U = r / t_g. The arrival time belongs to the instantaneous frequency of the filtered signal at t_g (sub-sample linear interpolation of the two one-sample phase steps around t_g, as AFTAN's `fmax` computes it, unambiguous up to the Nyquist frequency, and guarded to lie within the filter passband), not to the centre of the filter (Levshin et al. 1972; Bensen et al. 2007); within each run of consecutive arrivals the group times are interpolated (in ln f) from the instantaneous frequencies back onto the measurement frequencies of that run, never across a gap; a frequency whose own arrival failed (SNR, or no arrival) stays rejected.
   With `disp.phase_match_isolate: true` (default; two-pass AFTAN, Levshin & Ritzwoller 2001), each usable run is phase-equalized using the pass-1 group-time curve (with a flat-top spectral window covering the run plus filter half-widths), isolated in the time domain around the collapsed pulse peak with a scale-invariant `tgauss` window to suppress interfering higher modes and coda, and re-measured on the isolated waveform for both U and c. In `wavelength` mode the isolated waveform uses α = clip(max(α_dist, 5 max(N_λ, 3)/3), 5, 50) for group arrivals, phase matching and jackknife estimates. If the second pass finds no valid peak, the first arrival and instantaneous frequency stand. SNR always comes from the first pass.
4. **Phase-matched filter** (Herrin & Goforth 1977; FTAN): the spectrum (of the isolated waveform when `phase_match_isolate` is enabled) is multiplied by exp(iΨ), Ψ(ω) = ∫ t_g dω, which removes the dispersion of the arrival; the Gaussian-weighted sum around f gives its phase Φ(f). Reading the phase of the narrow-band signal at t_g instead is biased when the group delay changes inside the filter band. t_g here and in step 6 is the group-time curve of step 3, at the instantaneous frequencies, as AFTAN builds the filter from the measured group-velocity curve: where the dispersion is steep, the envelope maxima at the filter centres are off by up to a period, and a Ψ built from them turns the phase by up to half a cycle, enough for the cycle count to slip.
5. **Phase travel time**:

   t_p = −(Φ − π/4) / (2πf) + N / f,  c = r / t_p,

   where π/4 is the far-field phase of J₀ (Lin et al. 2008) and N is the cycle count, followed by exact finite-distance Hankel phase correction using H₀⁽²⁾(kr) (removes the ~0.08 % far-field bias at 2 wavelengths and vanishes as (kr)⁻²). r is the distance on the WGS84 ellipsoid (Vincenty 1975).
6. **Cycle count.** At the lowest frequency of each run of usable frequencies, N is the value that brings c closest to the reference. Neighbouring values of N differ by λ/r in relative velocity, so the choice is unambiguous when the reference error e is smaller than half of that, i.e. **when the path is at most 1/(2e) wavelengths long** (`disp.reference_error`, default 0.1, i.e. 5 wavelengths). This bound is first order in e: for a true velocity e slower than the reference the count shifts by n e / (1 − e) on a path of n reference wavelengths, half a cycle at (1 − e)/(2e) wavelengths (4.5). lant keeps 1/(2e): in the synthetic tests the runs starting between the two bounds were measured as accurately as the others, and leaving them out removed much of the high-frequency data that constrain the shallowest layers. Runs that start on longer paths are not measured (reason `cycle_ambiguous`). N is then followed to higher frequencies with the measured group delay (AFTAN):

   ω_k t_k = ω_(k−1) t_(k−1) + ½ (t_g,k + t_g,k−1)(ω_k − ω_(k−1)),

   on a grid four times denser than the measurement grid; a jump of more than `disp.slip_cycles` of a cycle ends the run.
   **The premise of the cycle count.** It holds where the reference is within `disp.reference_error` of a pair's true velocity at the frequency where N is set; lant cannot test this pair by pair. Where the 16–84 % band of the accepted values in `3_disp/figures/phase_curves.png` departs from the reference by more than `disp.reference_error`, the premise fails for many pairs at those frequencies: use the 3-D model of a first inversion as the reference once (section 4), or leave these frequencies out of the inversion with `inv.band_hz`. This look at the figure finds only part of the failures. A wrong N folds a large deviation back towards the reference, to within ±1/(2n) on a path of n wavelengths: a pair 25 % faster than the reference on a path of 5 wavelengths is measured at the reference velocity. And in an areal array only a minority of the pairs cross a strong anomaly, so the band hardly moves. In synthetic tests with a basin 30 % slower than its surroundings, the frequencies flagged this way held about a third of the values whose premise was broken on a 61-station line across the basin, and none on a 100-station areal array.
7. **Error**: delete-one-group jackknife over the sub-stacks of `lant cc` (each sub-stack left out in turn; Efron & Stein 1981): σ² = (g−1)/g Σ (c_i − c̄)², and the same for U. It measures the repeatability over time only: not the errors of the reference, of the cycle count or of uneven noise.
8. **Quality control** (all thresholds are in `disp`), for c and U separately (the cycle count and the phase tracking concern c only):

| Criterion | Default | Basis |
|---|---|---|
| SNR ≥ `snr_min` | 10 | Bensen et al. (2007) and Lin et al. (2008) use 10; EGFAnalysisTimeFreq 5. In the 1-D synthetic tests 5 lets about 7 % of the accepted phase velocities be off by half a period or more, 10 less than 1 % (the 3-D tests: section 9) |
| path ≥ `min_wavelengths` × λ for c, `group_min_wavelengths` × λ for U (c: λ = c_ref/f before the measurement, then again with the measured c; U: λ = c_ref/f) | 2 / 3 | far-field approximation: Bensen et al. (2007) require 3 for group velocities; Luo et al. (2015) show that 1–2 wavelengths suffice for phase velocities; the unit test on exact J₀ correlations: within 1.5 % from 3 wavelengths, 0.4 % beyond 5 |
| σ ≤ `max_jackknife_rel` × c (or × U) | 2 % | convention; `null` switches it off |
| one run of at least `min_points` frequencies | 6 | one segment per pair (EGFAnalysisTimeFreq manual, Yao et al.); length a convention |

Every rejected value keeps its reasons (bit masks `reason` for c and `reason_u` for U in `measurements.h5`; names in `lant.dispersion.REASONS`). `median_vs_reference.csv` compares the median of the accepted values with the reference at each frequency. A wrong cycle count changes c by a branch spacing, at least 2 × `disp.reference_error` (20 % by default) on the paths where N is set; a median far from the reference by that order, or jumping between frequencies, points to wrong cycle counts and a wrong reference. An offset of a few percent that does not change with frequency is a difference between the area and the reference, which the measurement allows.

**Accuracy on exact correlations** (J₀ spectra of a dispersive medium, `tests/test_measurement.py`): c within 0.4 % (95 %) beyond 5 wavelengths and 1.5 % at 3–5 wavelengths; U within 1 % (95 %), with a median bias of about +0.5 % at α = 5 (the envelope maximum of a wide filter in a dispersive wave; a larger α reduces it).

## 6. 3-D inversion (`lant inv`)

**Data.** The accepted phase velocities, group velocities or both (`inv.data`: `phase`, `group`, `both`) at every fifth frequency of the 1-2-5 measurement grid, 1, 1.5, 2, 3, 4, 5, 7.5 × 10^k Hz (7 per decade, neighbours 25–50 % apart, about the half-gain half-width of the Gaussian filters, 37 % for α = 5: neighbouring measurement frequencies overlap by more than 90 % in the filters, so fewer periods carry the same information, and the computing time scales with their number). DSurfTomo knows a station by its coordinates: pairs between the same two places (two stations at one place) become one travel time, the mean of their velocities; the log gives how many were averaged. The travel times are weighted equally, as in DSurfTomo, and with `inv.data: both` phase and group travel times too: the jackknife errors of the measurement come from the sub-stacks, often only three, and a standard deviation from three groups is itself uncertain by about half (1/√(2(n−1))), too uncertain to serve as weights.

**Starting model.** The median velocity of each period over the pairs, for each kind used (a period needs max(5, min(50, pairs/4)) pairs; a period with fewer is not used in the 3-D inversion either). Wavelengths (velocity × period) come from the phase velocities, or from the group velocities when only these are used. Depth nodes from 0, in steps of max(shortest wavelength/4, depth/4), to the first node past half the longest wavelength (the usual estimate of the investigation depth, Foti et al. 2018, sect. 4.2.3); the last node is a fixed half-space. The depths are round: the first step is the quarter wavelength rounded to 1, 2 or 5 × 10^k km, and below five such steps each node is a quarter deeper than the one above, rounded to 1, 1.5, 2, 3, 4, 5, 7.5 × 10^k km (the round numbers of the inversion frequencies, neighbours 25–50 % apart), e.g. 0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.75 km. The 1-D model is a damped, smoothed Gauss–Newton inversion of ln Vs that fits the average curves used, started from Vs = 1.1 v at the depth v T / 3 of each average velocity v (the wavelength-depth approximation for initial models, Foti et al. 2018; a uniform start can end in a fast lid over a slow half-space when only group velocities are fitted); the smoothing acts on the curvature of the model itself (Shaw & Orcutt 1985; Constable et al. 1987), so the result does not depend on the number of iterations. Or a model file (`inv.start_model_file`).

**Forward calculation.** Vp and density from Vs by Brocher (2005); phase and group velocities and their depth kernels from DSurfTomo's surfdisp96 (Herrmann 2013; Fang et al. 2015), with the same numbers as the original Fortran at the same root-search step (`lant/inversion/dsurf_disp96.py`). The root search steps 0.0005 km/s (DSurfTomo: 0.005). Where two modes come closer than the step, under a low-velocity layer or a steep increase of Vs with depth, the search jumps to a higher mode, and only sometimes finds no root at a later period; a column where a root is still missed is solved again with 0.00005 km/s. The same calculation gives the reference curve from a model.

**Direct 3-D inversion** (Fang et al. 2015, the method of DSurfTomo; `lant/inversion/dsurf_*.py`): the unknowns are Vs on a 3-D grid (horizontal spacing `inv.grid_km`, default the median wavelength of all measured values (every measured frequency, not only the periods used)/3 rounded down to 1, 1.5, 2, 3, 4, 5, 7.5 × 10^k: lateral resolution of surface waves is about a wavelength). Each iteration traces the rays of every period in the current phase- or group-velocity maps with the fast-marching method (Rawlinson & Sambridge 2005; DSurfTomo's CalSurfG, from FMST), computes the depth kernels, and solves for the update of Vs:

  min (1/N) ‖W(G Δm − r)‖² + (w²/n) ‖L(m + Δm − m₀)‖² + (d²/n) ‖m + Δm − m₀‖²

r: travel-time residuals; G: travel-time derivatives; W: 0/1 weights of the rejection; N kept travel times; n parameters; L: 7-point Laplacian of the whole grid (every node with its neighbours); m₀: starting model; w = `inv.weight`, d = `inv.damping`. Differences from DSurfTomo:

- smoothing and damping act on the model, not on each update (Occam's "jumping" form; Constable et al. 1987), so that they hold the final model instead of adding up over the iterations; the result still changes with the number of iterations, since each one traces the rays anew, rejects outliers anew, limits the step to 0.5 km/s and keeps Vs within its bounds;
- data and model terms are means, so the weight does not change with the number of data and nodes. It is still the ratio of a travel-time misfit (s) to a roughness (km/s): the travel times and their errors grow with the size of the array, so a weight suited to one array is not suited to a larger or smaller one; choose it for each data set, from the trade-off of misfit against roughness (`lant lcurve`: the L-curve, Hansen 1992; its corner by the largest curvature, Hansen & O'Leary 1993);
- the station positions, their distances (the observed times) and the grid, the fast marching and the rays are in double precision: in DSurfTomo's REAL a longitude in radians resolves about 1.5 m, and on a uniform medium the REAL times were off by up to 0.9 % on 20 m nodes and 0.5 % on 50 m nodes, against 0.3 % in double precision (3–12 % more time);
- the least-squares problem is solved to convergence in double precision (LSMR, Fong & Saunders 2011, with column scaling, Paige & Saunders 1982);
- for group travel times the ray and the derivative −ds/U² are taken in the group-velocity map, like the time itself, so that G is the derivative of the computed times; DSurfTomo takes them in the phase-velocity map.
- the derivative is integrated along the whole ray: DSurfTomo stops the ray within two steps (one coarse node spacing) of the source without adding that last segment, gives a receiver that close a zero row, and where a step crosses a B-spline cell face adds the weights of its start, taken in the old cell, to the vertices of the new one. On a line of short pairs the missing segment is a large part of each path.

Because of the first two points, the values of `inv.weight` and `inv.damping` are not those of a DSurfTomo.in.

**Rejection**: a travel time further than `inv.outlier_mad` × 1.4826 MAD from the median residual of its period gets weight 0 (Rousseeuw & Croux 1993; k = 3 is "very conservative", Leys et al. 2013). Per period (and for phase and group apart), because a phase error becomes a travel-time error proportional to the period.

The project in `4_inv/data/dsurftomo/` is in DSurfTomo's file format and runs with the original program (with DSurfTomo's own regularization).

## 7. Resolution test (`lant checker`)

Checkerboard test (Lévêque et al. 1993): the starting model times 1 + a sin(πx/s) sin(πy/s) at the nodes the inversion updates (the outer boundary and the half-space stay as they are), s at least twice the grid spacing; with `--flip-depth` the sign changes below that depth. Travel times of this model are computed for the same pairs and periods, Gaussian noise is added (`checker.noise` auto: per period, the robust standard deviation of the residuals the real inversion leaves, so the test is about as noisy as the data; Rawlinson & Spakman 2016), and the data are inverted with the same settings. `recovery.csv` gives, per depth, the correlation and the regression slope of recovered on true perturbation at the nodes with data; the slope is the fraction of an anomaly of that size the inversion recovers. One size says nothing about others: run several sizes. The test computes its travel times with the same forward calculation and the same paths as the inversion, so it shows how the paths and the regularization resolve a pattern, not how right the travel times are: cycle counts off by one, higher modes in the measured velocities, and the error of the ray approximation leave it untouched, and a well recovered checkerboard can go with a poorly recovered structure. For a line array (`data.array: line`): the pattern is 1 + a sin(πu/s), u along the line, so the line sees the full amplitude wherever it lies in the grid; the figures are sections along the line.

## 8. Limits

- Isotropic noise is assumed; directional noise biases the phase velocities (Tsai 2009) and is not corrected, with `disp.branch: stronger` neither.
- Only the fundamental Rayleigh mode is measured; where the first higher mode is at least as strong in the correlation (L1), the two-station phase is a mixture of the modes: in the synthetic tests the phase velocities there are off by 2.47–4.29 % in the median, against 0.34–1.30 % elsewhere, but seldom by half a cycle (at most 0.82 %) (section 9). Check the reference curve there.
- Topography is ignored: distances are on the ellipsoid. Over steep terrain the path along the surface is longer than that distance, and the measured velocities are lower than those of the ground by the same ratio, a few percent where the path crosses steep slopes.
- Vp and density follow Vs by Brocher (2005); a different Vp/Vs biases Vs. Brocher's relation gives Vp/Vs of 3–6 at Vs 0.25–0.4 km/s, as in water-saturated sediment; where the shallow ground is dry (Vp/Vs 1.7–2.1) the phase velocities of such layers are 2–9 % lower at 5–20 Hz than lant computes, and Vs comes out correspondingly too high there.
- Group travel times are computed along rays in the group-velocity map. In theory the group time is the group slowness integrated along the phase ray (the ray of the phase-velocity map); the two differ where the two maps bend the rays differently, and only `inv.data: group` and `both` are affected.
- The cycle count rests on the reference being within `disp.reference_error` of each pair where it is set; lant does not test this pair by pair, and the check of `phase_curves.png` finds only part of the failures (section 5, step 6). Where the reference is off by more (L4: pairs across the basin of the synthetic tests), 28–62 % of the accepted phase velocities are off by half a cycle or more (section 9); they are not rejected.
- The jackknife error is not a full error.
- Group velocity depends on filter bandwidth. A wide band mixes arrivals at neighbouring frequencies where dispersion changes rapidly. Narrowing the band reduces time resolution and can make nearby arrivals harder to separate.
- The model can be interpreted only at the sizes and depths the checkerboards recover.

## 9. Accuracy on synthetic data

The dispersion step reused five synthetic correlation sets with known answers. It used default measurement settings and the benchmark's F-J guide points. The sets include the two parts of each [example](../examples/README.md) and a layered model with a low-velocity layer. Only accepted values count. Error: |measured / true
− 1|; off by half a cycle: |r / c − r / c_true| f ≥ 1/2. The values are split by where the method holds:

- **within the premises**: the rest;
- **L1**: frequencies where the first higher mode is at least as strong in the correlation as the fundamental mode
  (section 8);
- **L4**: pairs whose true phase velocity, at the frequency where the cycle count is set, departs from the reference
  by more than `disp.reference_error`, or whose true group velocity departs from the reference by more than
  `disp.group_window` (section 5, step 6).

| Set | c within the premises: values, median / 95 % error, off by half a cycle | U within the premises: values, median / 95 % error | L1: c values, median error, off by half a cycle | L4: c values, median error, off by half a cycle |
|---|---|---|---|---|
| areal, layered (example part 1) | 30 000, 0.34 % / 1.78 %, 0.00 % | 20 903, 1.56 % / 5.25 % | 488, 2.84 %, 0.00 % | 0 |
| line, layered (example part 1) | 16 312, 0.41 % / 1.48 %, 0.00 % | 10 706, 1.89 % / 6.23 % | 91, 4.29 %, 0.00 % | 0 |
| areal, layered with a low-velocity layer | 23 638, 0.39 % / 3.08 %, 0.00 % | 14 040, 2.19 % / 7.47 % | 4 212, 2.63 %, 0.00 % | 0 |
| areal, structures (example part 2) | 40 320, 0.45 % / 5.04 %, 2.88 % | 66 089, 0.68 % / 4.01 % | 15 751, 2.47 %, 0.82 % | 2 945, 10.69 %, 61.36 % |
| line, structures (example part 2) | 4 157, 1.30 % / 10.15 %, 4.71 % | 246, 2.00 % / 5.35 % | 4 607, 3.07 %, 0.50 % | 1 721, 3.58 %, 28.24 % |

Previously published inversion of part 2 (before these picking changes), at the nodes with data: the correlation of the recovered with the
true Vs perturbation is 0.43–0.58 at 0.1–0.5 km on the areal array and below 0.4 at 0.06 km and shallower; on the line it is
0.69 at 0.1 km, 0.26 at 0.05 km, negative at the surface and 0.03–0.11 below 0.15 km. The 1 km checkerboard is recovered
with a correlation of 0.77–0.98 (areal) and 0.74–0.88 (line), its amplitude by 27–96 % and 17–71 %.

## References

- Aki, K. (1957). Space and time spectra of stationary stochastic waves, with special reference to microtremors. *Bull. Earthq. Res. Inst.*, 35, 415–456.
- Aster, R. C., Borchers, B., & Thurber, C. H. (2013). *Parameter Estimation and Inverse Problems* (2nd ed.). Academic Press.
- Bensen, G. D., et al. (2007). Processing seismic ambient noise data to obtain reliable broad-band surface wave dispersion measurements. *GJI*, 169, 1239–1260. doi:10.1111/j.1365-246X.2007.03374.x
- Brocher, T. M. (2005). Empirical relations between elastic wavespeeds and density in the Earth's crust. *BSSA*, 95, 2081–2092. doi:10.1785/0120050077
- Constable, S. C., Parker, R. L., & Constable, C. G. (1987). Occam's inversion. *Geophysics*, 52, 289–300. doi:10.1190/1.1442303
- Efron, B., & Stein, C. (1981). The jackknife estimate of variance. *Ann. Stat.*, 9, 586–596. doi:10.1214/aos/1176345462
- Cleveland, W. S. (1979). Robust locally weighted regression and smoothing scatterplots. *J. Am. Stat. Assoc.*, 74, 829–836. doi:10.1080/01621459.1979.10481038
- Fang, H., Yao, H., Zhang, H., Huang, Y.-C., & van der Hilst, R. D. (2015). Direct inversion of surface wave dispersion for three-dimensional shallow crustal structure based on ray tracing. *GJI*, 201, 1251–1263. doi:10.1093/gji/ggv080
- Fong, D. C.-L., & Saunders, M. (2011). LSMR: an iterative algorithm for sparse least-squares problems. *SIAM J. Sci. Comput.*, 33, 2950–2971. doi:10.1137/10079687X
- Foti, S., et al. (2018). Guidelines for the good practice of surface wave analysis. *Bull. Earthq. Eng.*, 16, 2367–2420. doi:10.1007/s10518-017-0206-7
- Herrin, E., & Goforth, T. (1977). Phase-matched filters: application to the study of Rayleigh waves. *BSSA*, 67, 1259–1275.
- Hansen, P. C. (1992). Analysis of discrete ill-posed problems by means of the L-curve. *SIAM Review*, 34, 561–580. doi:10.1137/1034115
- Hansen, P. C., & O'Leary, D. P. (1993). The use of the L-curve in the regularization of discrete ill-posed problems. *SIAM J. Sci. Comput.*, 14, 1487–1503. doi:10.1137/0914086
- Herrmann, R. B. (2013). Computer programs in seismology: an evolving tool for instruction and research. *SRL*, 84, 1081–1088. doi:10.1785/0220110096
- Huber, P. J. (1981). *Robust Statistics*. Wiley, New York.
- Jiang, C., & Denolle, M. A. (2020). NoisePy: a new high-performance Python tool for ambient-noise seismology. *SRL*, 91, 1853–1866. doi:10.1785/0220190364
- Lévêque, J.-J., Rivera, L., & Wittlinger, G. (1993). On the use of the checker-board test to assess the resolution of tomographic inversions. *GJI*, 115, 313–318.
- Levshin, A. L., Pisarenko, V. F., & Pogrebinsky, G. A. (1972). On a frequency-time analysis of oscillations. *Annales de Géophysique*, 28, 211–218.
- Levshin, A. L., & Ritzwoller, M. H. (2001). Automated detection, extraction, and measurement of regional surface waves. *PAGEOPH*, 158, 1531–1545.
- Leys, C., et al. (2013). Detecting outliers: do not use standard deviation around the mean, use absolute deviation around the median. *J. Exp. Soc. Psychol.*, 49, 764–766. doi:10.1016/j.jesp.2013.03.013
- Li, Z., Zhou, J., Wu, G., Wang, J., et al. (2021). CC-FJpy: a Python package for extracting overtone surface-wave dispersion from seismic ambient-noise cross correlation. *SRL*, 92, 3179–3186. doi:10.1785/0220210042
- Lin, F.-C., Moschetti, M. P., & Ritzwoller, M. H. (2008). Surface wave tomography of the western United States from ambient seismic noise: Rayleigh and Love wave phase velocity maps. *GJI*, 173, 281–298. doi:10.1111/j.1365-246X.2008.03720.x
- Luo, Y., Yang, Y., Xu, Y., Xu, H., Zhao, K., & Wang, K. (2015). On the limitations of interstation distances in ambient noise tomography. *GJI*, 201, 652–661. doi:10.1093/gji/ggv043
- Paige, C. C., & Saunders, M. A. (1982). LSQR: an algorithm for sparse linear equations and sparse least squares. *ACM TOMS*, 8, 43–71. doi:10.1145/355984.355989
- Pavlis, G. L., & Vernon, F. L. (2010). Array processing of teleseismic body waves with the USArray. *Computers & Geosciences*, 36, 910–920. doi:10.1016/j.cageo.2009.10.008
- Rawlinson, N., & Sambridge, M. (2005). The fast marching method: an effective tool for tomographic imaging and tracking multiple phases in complex layered media. *Exploration Geophysics*, 36, 341–350. doi:10.1071/EG05341
- Rawlinson, N., & Spakman, W. (2016). On the use of sensitivity tests in seismic tomography. *GJI*, 205, 1221–1243. doi:10.1093/gji/ggw084
- Rousseeuw, P. J., & Croux, C. (1993). Alternatives to the median absolute deviation. *JASA*, 88, 1273–1283. doi:10.1080/01621459.1993.10476408
- Schimmel, M., Stutzmann, E., & Gallart, J. (2011). Using instantaneous phase coherence for signal extraction from ambient noise data at a local to a global scale. *GJI*, 184, 494–506. doi:10.1111/j.1365-246X.2010.04861.x
- Seats, K. J., Lawrence, J. F., & Prieto, G. A. (2012). Improved ambient noise correlation functions using Welch's method. *GJI*, 188, 513–523. doi:10.1111/j.1365-246X.2011.05263.x
- Shaw, P. R., & Orcutt, J. A. (1985). Waveform inversion of seismic refraction data and applications to young Pacific crust. *Geophys. J. R. astr. Soc.*, 82, 375–414.
- Sadeghisorkhani, H., Gudmundsson, Ó., & Tryggvason, A. (2018). GSpecDisp: a Matlab GUI package for phase-velocity dispersion measurements from ambient-noise correlations. *Computers & Geosciences*, 110, 41–53. doi:10.1016/j.cageo.2017.09.006
- Snieder, R. (2004). Extracting the Green's function from the correlation of coda waves: a derivation based on stationary phase. *Phys. Rev. E*, 69, 046610. doi:10.1103/PhysRevE.69.046610
- Stehly, L., Campillo, M., & Shapiro, N. M. (2006). A study of the seismic noise from its long-range correlation properties. *JGR*, 111, B10306. doi:10.1029/2005JB004237
- Tsai, V. C. (2009). On establishing the accuracy of noise tomography travel-time measurements in a realistic medium. *GJI*, 178, 1555–1564. doi:10.1111/j.1365-246X.2009.04239.x
- Tsai, V. C., & Moschetti, M. P. (2010). An explicit relationship between time-domain noise correlation and spatial autocorrelation (SPAC) results. *GJI*, 182, 454–460. doi:10.1111/j.1365-246X.2010.04633.x
- Vincenty, T. (1975). Direct and inverse solutions of geodesics on the ellipsoid with application of nested equations. *Survey Review*, 23, 88–93. doi:10.1179/sre.1975.23.176.88
- Vantassel, J. P., & Cox, B. R. (2022). SWprocess: a workflow for developing robust estimates of surface wave dispersion uncertainty. *J. Seismol.*, 26, 731–756. doi:10.1007/s10950-021-10035-y
- Wang, J., Wu, G., & Chen, X. (2019). Frequency-Bessel transform method for effective imaging of higher-mode Rayleigh dispersion curves from ambient seismic noise data. *JGR Solid Earth*, 124, 3708–3723. doi:10.1029/2018JB016595
- Wapenaar, K. (2004). Retrieving the elastodynamic Green's function of an arbitrary inhomogeneous medium by cross correlation. *Phys. Rev. Lett.*, 93, 254301. doi:10.1103/PhysRevLett.93.254301
- Wapenaar, K., Draganov, D., Snieder, R., Campman, X., & Verdel, A. (2010). Tutorial on seismic interferometry: Part 1 — Basic principles and applications. *Geophysics*, 75, 75A195–75A209. doi:10.1190/1.3457445
- Xi, C., Xia, J., Mi, B., Dai, T., Liu, Y., & Ning, L. (2021). Modified frequency–Bessel transform method for dispersion imaging of Rayleigh waves from ambient seismic noise. *GJI*, 225, 1271–1280. doi:10.1093/gji/ggab008
- Xu, Y., Lebedev, S., Meier, T., Bonadio, R., & Bean, C. J. (2021). Optimized workflows for high-frequency seismic interferometry using dense arrays. *GJI*, 227, 875–897. doi:10.1093/gji/ggab260
- Yang, X., Bryan, J., Okubo, K., Jiang, C., Clements, T., & Denolle, M. A. (2023). Optimal stacking of noise cross-correlation functions. *GJI*, 232, 1600–1618. doi:10.1093/gji/ggac410
- Yang, Y., & Ritzwoller, M. H. (2008). Characteristics of ambient seismic noise as a source for surface wave tomography. *Geochem. Geophys. Geosyst.*, 9, Q02008. doi:10.1029/2007GC001814
- Yao, H., van der Hilst, R. D., & de Hoop, M. V. (2006). Surface-wave array tomography in SE Tibet from ambient seismic noise and two-station analysis — I. Phase velocity maps. *GJI*, 166, 732–744. doi:10.1111/j.1365-246X.2006.03028.x
