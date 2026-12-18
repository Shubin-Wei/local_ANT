"""Step 2 (lant cc): cross-correlation of every station pair, day by day, and the stack.

Input: the cleaned days of lant clean (1_clean/data/days), without the stations of data.exclude_stations and the days
outside data.start_date / end_date.  For every day:
  1. segments of cc.segment_s, overlapping by cc.overlap (Welch averaging, Seats et al. 2012); a segment is not used
     when it is flat, has a gap or its largest |amplitude| exceeds cc.max_over_std x the robust standard deviation
     (1.4826 MAD, Rousseeuw & Croux 1993; Leys et al. 2013) of the station-day (earthquakes, glitches; NoisePy's
     max_over_std, Jiang & Denolle 2020); each segment: linear trend removed, 5 % cosine taper;
  2. spectral whitening of both records (Bensen et al. 2007), F / max(|F|, A) with A the running mean of |F| over
     WHITEN_SMOOTH_HZ: where |F| is above its running mean this is the cross-coherence compared and recommended by
     Xu et al. (2021) for high-frequency dense arrays, F / |F|; weaker bins (narrow spectral holes, notches) are divided by
     the running mean, the smoothed-spectrum whitening of Bensen et al. (2007), and so count less instead of being
     raised to unit amplitude; kept between cc.fmin_hz and cc.fmax_hz with quarter-octave cosine edges;
  3. the segments of each sub-stack (cc.substack_hours) averaged in the frequency domain and transformed back to lags
     -maxlag..+maxlag.  Positive lag: energy travelling from station 1 to station 2 of the pair (names sorted).
The stack over the sub-stacks: cc.stack_method robust (default; a Huber weight per sub-stack, which leaves out
a disturbed day or hour without changing the waveform, stack_days) or linear (the average of all segments, Bensen et
al. 2007).

Results in OUTPUT/2_cc/data (the figures in OUTPUT/2_cc/figures):
  days/YYYY-MM-DD.h5   sub-stacks of one day: ccf [sub-stack, pair, lag], count [sub-stack, pair] (segments),
                       pair (index into stack.h5), stations, requested (the stations asked for); a day computed
                       with the same settings, from the same cleaned day and for the same pairs is reused (its
                       pair indices rewritten for this stack.h5)
  stack.h5             ccf [pair, lag], count [pair], weights [sub-stack, pair] (robust stack), sta1, sta2,
                       lon1 lat1 lon2 lat2, dist_km (WGS84), az_deg
"""

import glob
import hashlib
import json
import os
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import h5py
import numpy as np
from scipy.ndimage import uniform_filter1d

from . import cc_kernel as K
from . import clean, geo, resources, stations
from . import config as C
from . import records as R
from .step import Step, data_dir, need

DAY_FORMAT = 3  # recompute earlier days: the whitening divides weak bins by the running mean of the spectrum
WHITEN_SMOOTH_HZ = 0.3  # width of the running mean of the amplitude spectrum in the whitening
PAIR_CHUNK = 2000  # pairs transformed back to lags at a time
SEGMENT_BLOCK = 64  # segment spectra held in memory at a time


def band_taper(freqs, b0, b1):
    """Cosine edges over a quarter octave inside each end of the band."""
    f = freqs[b0:b1]
    lo, hi = f[0], f[-1]
    t = np.ones(f.size)
    r = np.log2(f / lo) / 0.25
    t = np.where(r < 1, 0.5 * (1 - np.cos(np.pi * np.clip(r, 0, 1))), t)
    r = np.log2(hi / f) / 0.25
    t = np.where(r < 1, t * 0.5 * (1 - np.cos(np.pi * np.clip(r, 0, 1))), t)
    return t


def segment_starts(n_samples, seg, overlap):
    step = max(1, int(round(seg * (1 - overlap))))
    return np.arange(0, n_samples - seg + 1, step)


def robust_std(x):
    """1.4826 MAD: the standard deviation of Gaussian noise, which a blast taking part of the day does not inflate
    (the plain standard deviation of such a day lets through segments many times the noise)."""
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def day_ccf(X, OK, iu, ju, opt, nsub, threads=1):
    """Cross-coherence of the pairs (iu, ju) of one day.

    X [nsta, 86400 fs] float32 data, OK the valid mask.  -> (ccf [nsub, npair, 2L+1] float32, count [nsub, npair],
    used [nsta] segments used per station, gapfree [nsta] segments without a gap)."""
    fs = opt["fs"]
    n = int(round(opt["segment"] * fs))
    L = int(round(opt["maxlag"] * fs))
    freqs = np.arange(n // 2 + 1) * fs / n
    band = np.where((freqs >= opt["fmin"]) & (freqs <= opt["fmax"]))[0]
    b0, b1 = band[0], band[-1] + 1
    taper = band_taper(freqs, b0, b1)
    nw = max(3, int(round(WHITEN_SMOOTH_HZ * n / fs)) | 1)  # odd number of frequency bins
    win = np.ones(n)
    tl = max(1, int(0.05 * n))
    w = 0.5 * (1 - np.cos(np.pi * np.arange(tl) / tl))
    win[:tl], win[-tl:] = w, w[::-1]
    ns, npair = X.shape[0], iu.size
    starts = segment_starts(X.shape[1], n, opt["overlap"])
    pool = ThreadPoolExecutor(threads)
    if opt["max_over_std"] > 0:
        day_std = np.array(list(pool.map(lambda i: robust_std(X[i, OK[i]]) if OK[i].any() else np.nan, range(ns))))
        peak_limit = opt["max_over_std"] * day_std
    sub_len = X.shape[1] / nsub
    sub_of = np.minimum(nsub - 1, ((starts + n // 2) // sub_len).astype(int))
    ccf = np.zeros((nsub, npair, 2 * L + 1), np.float32)
    count = np.zeros((nsub, npair), np.int32)
    used = np.zeros(ns, np.int64)
    gapfree = np.zeros(ns, np.int64)

    def spectra(s0):
        seg = X[:, s0 : s0 + n]
        gap_free = OK[:, s0 : s0 + n].all(axis=1)
        lo, hi = seg.min(axis=1), seg.max(axis=1)
        # A constant float32 series can have a nonzero std from rounding of its mean.
        good = gap_free & (hi > lo)
        if opt["max_over_std"] > 0:
            good &= np.maximum(-lo, hi) <= peak_limit
        if good.sum() < 2:
            return gap_free, good, None
        F = np.fft.rfft(K.detrend_linear(seg[good]) * win, axis=1)[:, b0:b1]
        amp = np.abs(F)
        amp = np.maximum(amp, uniform_filter1d(amp, size=nw, axis=1, mode="nearest"))
        return gap_free, good, (F / (amp + 1e-30) * taper).astype(np.complex64)

    with pool:
        for s in range(nsub):
            ks = starts[sub_of == s]
            if not ks.size:
                continue
            acc = None
            cnt = np.zeros(npair, np.int32)
            for k0 in range(0, ks.size, SEGMENT_BLOCK):  # a block of segments at a time: bounded memory
                block = ks[k0 : k0 + SEGMENT_BLOCK]
                good = np.zeros((block.size, ns), bool)
                spec = np.empty((block.size, ns, b1 - b0), np.complex64)
                for k, (gf, g, F) in enumerate(pool.map(spectra, block)):
                    gapfree += gf
                    used += g
                    if F is not None:
                        good[k] = g
                        spec[k, g] = F  # pair_sums reads only valid station windows
                if good.any():
                    if acc is None:
                        acc = np.zeros((npair, b1 - b0), np.complex128)
                    K.pair_sums(spec, good, block.size, iu, ju, acc, threads, cnt)
            if not cnt.any():
                continue
            for c0 in range(0, npair, PAIR_CHUNK):
                active = c0 + np.flatnonzero(cnt[c0 : c0 + PAIR_CHUNK])
                if not active.size:
                    continue
                full = np.zeros((active.size, n // 2 + 1), np.complex128)
                full[:, b0:b1] = acc[active] / cnt[active, None]
                x = np.fft.irfft(full, n=n, axis=1)
                ccf[s, active, :L] = x[:, -L:]
                ccf[s, active, L:] = x[:, : L + 1]
            count[s] = cnt
    return ccf, count, used, gapfree


SETTINGS = ("fs", "fmin", "fmax", "maxlag", "segment", "overlap", "max_over_std", "substack_hours")


def _settings(c, fs):
    return dict(
        fs=fs,
        fmin=float(c["fmin_hz"]),
        fmax=float(c["fmax_hz"]),
        maxlag=float(c["maxlag_s"]),
        segment=float(c["segment_s"]),
        overlap=float(c["overlap"]),
        max_over_std=float(c["max_over_std"]),
        substack_hours=int(c["substack_hours"]),
    )


def _reusable(path, opt, names, made, pairs):
    if not os.path.exists(path):
        return False
    try:
        with h5py.File(path, "r") as h:
            same = h.attrs.get("format") == DAY_FORMAT and all(h.attrs.get(k) == opt[k] for k in SETTINGS)
            requested = list(h["requested"][:].astype(str)) if "requested" in h else None
            same = same and requested == names and h.attrs.get("cleaned") == made
            return same and h.attrs.get("pairs") == pairs
    except OSError:
        return False


G = {}  # per worker process: what every day needs (set by _init)


def _day_pairs(names):
    """Map the selected global pairs to today's sorted stations without enumerating all possible pairs."""
    pos = G["station_pos"]
    iu, ju = G["pair_i"], G["pair_j"]
    if len(names) == len(pos):
        return iu, ju, np.arange(iu.size)
    local = np.full(len(pos), -1, np.int64)
    local[[pos[name] for name in names]] = np.arange(len(names))
    present = local >= 0
    gp = np.flatnonzero(present[iu] & present[ju])
    return local[iu[gp]], local[ju[gp]], gp


def _pairs_key(iu, ju):
    """Local indices are stable when global pair numbers change. The cache checks requested names separately."""
    digest = hashlib.sha1()
    for indices in (iu, ju):
        digest.update(np.ascontiguousarray(indices, dtype="<i8"))
    return digest.hexdigest()


def _skipped(path, name, why):
    if os.path.exists(path):  # this day's file of an earlier run would otherwise enter the stack
        os.remove(path)
    return name, why + ": skipped", 0


def _init(shared, threads):
    import numba

    G.update(shared)
    G["threads"] = threads
    numba.set_num_threads(max(1, min(threads, numba.config.NUMBA_NUM_THREADS)))
    resources.limit_threads(1)


def _one_day(src):
    opt = G["opt"]
    name = os.path.basename(src)[:-3]
    path = os.path.join(G["out_dir"], name + ".h5")
    with h5py.File(src, "r") as h:
        want = sorted(set(s.decode() for s in h["stations"][:]) & G["names"])
        made = h.attrs.get("revision") or h.attrs["made"]
    if len(want) < 2:
        return _skipped(path, name, "fewer than two stations")
    iu, ju, gp = _day_pairs(want)
    if not gp.size:
        return _skipped(path, name, "no selected pair")
    pairs = _pairs_key(iu, ju)
    if _reusable(path, opt, want, made, pairs):
        with h5py.File(path, "r+") as h:  # the same pairs; their indices into stack.h5 may have moved
            have = list(h["stations"][:].astype(str))
            h["pair"][...] = gp if have == want else _day_pairs(have)[2]
        return name, "reused (same settings, cleaned day and pairs)", 0
    start = time.time()
    active = np.zeros(len(want), bool)
    active[iu] = active[ju] = True
    have, X, OK, _ = clean.load_day(src, [s for s, k in zip(want, active) if k])
    keep = OK.any(axis=1)
    if not keep.all():
        have, X, OK = [s for s, k in zip(have, keep) if k], X[keep], OK[keep]
    if have != want:
        iu, ju, gp = _day_pairs(have)
        if not gp.size:
            return _skipped(path, name, "no selected pair with data")
    nsub = 24 // opt["substack_hours"]
    ccf, count, used, gapfree = day_ccf(X, OK, iu, ju, opt, nsub, G["threads"])
    with h5py.File(path + ".tmp", "w") as h:
        h["ccf"] = ccf
        h["count"] = count
        h["pair"] = gp
        h["stations"] = np.array(have, "S")
        h["segments_used"] = used
        h["segments_gapfree"] = gapfree
        h.attrs.update(opt)
        h["requested"] = np.array(want, "S")  # a dataset: an attribute holds at most 64 KiB (about 4000 names)
        h.attrs["format"] = DAY_FORMAT
        h.attrs["cleaned"] = made
        h.attrs["pairs"] = pairs
    os.replace(path + ".tmp", path)
    return name, "%d stations, %d pairs, %.0f s" % (len(have), gp.size, time.time() - start), int(used.sum())


def rejected_by_station(day_files):
    """Fraction of each station's gap-free segments not used over the days (peak above cc.max_over_std x its
    station-day's 1.4826 MAD, or flat) -> {station: fraction}."""
    used, gapfree = {}, {}
    for f in day_files:
        with h5py.File(f, "r") as h:
            for s, u, g in zip(h["stations"][:].astype(str), h["segments_used"][:], h["segments_gapfree"][:]):
                used[s] = used.get(s, 0) + int(u)
                gapfree[s] = gapfree.get(s, 0) + int(g)
    return {s: 1.0 - used[s] / gapfree[s] for s in gapfree if gapfree[s]}


def stack_days(day_files, npair, nlag, method="linear", threads=1):
    """Stack of the sub-stacks of the days -> (ccf [pair, lag] float32, count [pair], weights [sub-stack, pair] or
    None, sub-stacks down-weighted, sub-stacks with data).

    linear: the average of all segments, sum_k count_k ccf_k / sum_k count_k (Bensen et al. 2007).
    robust: the same weighted mean with each sub-stack's count multiplied by a Huber weight (Huber 1981; iteratively
    reweighted, starting from the median trace): a sub-stack whose misfit to the stack, sqrt(count) x its L2 distance,
    exceeds median + 2 x max(1.4826 MAD, 0.25 median) of the pair's misfits gets the weight (threshold / misfit)^2
    (robust stacking of sub-stacks: Pavlis & Vernon 2010; compared for noise correlations by Yang et al. 2023).
    One scalar per sub-stack: no change of the waveform; on stationary noise it is the linear stack.  The weights
    (counts times the Huber weights) go into stack.h5, for the jackknife of lant disp."""
    if method == "linear":
        tot = np.zeros((npair, nlag))
        cnt = np.zeros(npair, np.int64)
        for f in day_files:
            with h5py.File(f, "r") as h:
                gp = h["pair"][:]
                counts, traces = h["count"], h["ccf"]
                for s in range(counts.shape[0]):
                    for start in range(0, gp.size, PAIR_CHUNK):
                        block = slice(start, start + PAIR_CHUNK)
                        idx = gp[block]
                        c = counts[s, block]
                        tot[idx] += c.astype(np.float64)[:, None] * traces[s, block]
                        cnt[idx] += c
        tot /= np.maximum(cnt, 1)[:, None]
        return tot.astype(np.float32), cnt, None, 0, 0
    meta, nsub = [], 0
    for f in day_files:
        with h5py.File(f, "r") as h:
            meta.append((f, h["pair"][:], nsub, h["count"].shape[0]))
            nsub += h["count"].shape[0]
    tot = np.zeros((npair, nlag), np.float64)
    cnt = np.zeros(npair, np.int64)
    weights = np.zeros((nsub, npair), np.float32)
    chunk = max(1, min(PAIR_CHUNK, int(64e6 // max(1, nsub * nlag * 4))))  # sub-stacks of a chunk: <= 64 MB
    down = active = 0
    for c0 in range(0, npair, chunk):
        c1 = min(npair, c0 + chunk)
        sub = np.zeros((nsub, c1 - c0, nlag), np.float32)
        sub_cnt = np.zeros((nsub, c1 - c0), np.int32)
        for f, gp, s0, ns in meta:
            cols = np.flatnonzero((gp >= c0) & (gp < c1))
            if cols.size:
                with h5py.File(f, "r") as h:
                    sub[s0 : s0 + ns, gp[cols] - c0] = h["ccf"][:, cols, :]
                    sub_cnt[s0 : s0 + ns, gp[cols] - c0] = h["count"][:, cols]
        cnt[c0:c1] = sub_cnt.sum(axis=0)
        d, a = K.huber_stack_chunk(sub, sub_cnt, tot[c0:c1], weights[:, c0:c1], threads=threads)
        down, active = down + d, active + a
    return tot.astype(np.float32), cnt, weights, down, active


def detect_spectral_lines(ccf, fs, fmin, fmax, ratio_min=4.0, bg_hz=0.5):
    """Coherent narrowband spectral spikes in the stacked correlations -> [(fc_Hz, half_width_Hz, ratio), ...]."""
    from scipy.ndimage import median_filter

    ccf = np.atleast_2d(ccf)
    if ccf.shape[0] == 0 or ccf.shape[1] < 16:
        return []
    sub = ccf[:: max(1, len(ccf) // 4000)]
    med = np.median(np.abs(np.fft.rfft(sub.astype(np.float64), axis=1)), axis=0)
    freqs = np.fft.rfftfreq(sub.shape[1], 1.0 / fs)
    df = freqs[1] - freqs[0]
    w = max(9, int(round(bg_hz / df)))
    if w % 2 == 0:
        w += 1
    bg = median_filter(med, size=w)
    inside = (freqs >= fmin * 1.15) & (freqs <= fmax * 0.92)
    ratio = np.where(inside, med / np.maximum(bg, 1e-30), 0.0)
    idx = np.where(ratio >= ratio_min)[0]
    if not idx.size:
        return []
    gap = max(1, int(round(0.06 / df)))
    groups = np.split(idx, np.where(np.diff(idx) > gap)[0] + 1)
    lines = []
    for g in groups:
        pk = g[int(np.argmax(ratio[g]))]
        fc = float(freqs[pk])
        span = float(freqs[g[-1]] - freqs[g[0]])
        hw = float(round(min(0.15 * fc, max(0.05, 0.5 * span + 0.03)), 3))
        lines.append((fc, hw, float(ratio[pk])))
    return lines


def apply_notches(ccf, fs, notches):
    """Zero-phase raised-cosine notches at [(fc_Hz, half_width_Hz), ...] on the last axis of ccf."""
    if not notches:
        return ccf
    x = np.asarray(ccf)
    n = x.shape[-1]
    freqs = np.fft.rfftfreq(n, 1.0 / fs)
    w = np.ones(freqs.size, np.float64)
    for fc, hw in notches:
        d = np.abs(freqs - float(fc))
        hw = float(hw)
        w = np.where(d <= hw, 0.0, w)
        trans = (d > hw) & (d < 1.5 * hw)
        w = np.where(trans, w * 0.5 * (1.0 - np.cos(np.pi * (d - hw) / (0.5 * hw))), w)
    out = np.fft.irfft(np.fft.rfft(x.astype(np.float64), axis=-1) * w, n=n, axis=-1)
    return out.astype(x.dtype, copy=False)


def pairs_of(names, coords, max_dist=None):
    """Pairs (i < j) of the sorted names with distance (km, WGS84) and azimuth from station 1 to 2.  With max_dist
    the candidates are first those within it on a sphere, 1 % wider (a k-d tree of the stations: the ellipsoid
    differs from the sphere by less), not every pair of a large array."""
    lon = np.array([coords[n]["lon"] for n in names])
    lat = np.array([coords[n]["lat"] for n in names])
    if max_dist:
        from scipy.spatial import cKDTree

        lo, la = np.radians(lon), np.radians(lat)
        xyz = np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]
        chord = 2 * np.sin(min(np.pi, 1.01 * float(max_dist) / geo.EARTH_RADIUS_KM) / 2)
        cand = cKDTree(xyz).query_pairs(chord, output_type="ndarray").reshape(-1, 2)
        cand = cand[np.lexsort((cand[:, 1], cand[:, 0]))]  # i < j, in the order of np.triu_indices
        iu, ju = cand[:, 0].astype(np.int64), cand[:, 1].astype(np.int64)
    else:
        iu, ju = np.triu_indices(len(names), 1)
    d, az = geo.geodesic_km(lon[iu], lat[iu], lon[ju], lat[ju])
    d, az = np.atleast_1d(d), np.atleast_1d(az)
    keep = np.ones(iu.size, bool) if not max_dist else d <= float(max_dist)
    return iu[keep], ju[keep], d[keep], az[keep]


def _cleaned(cfg):
    """The cleaned days and stations of lant clean within the selection of data.* -> (files, names, coords, fs)."""
    folder = data_dir(cfg, "1_clean")
    table = need(cfg, "1_clean", "stations_used.csv")
    coords = stations.read_csv(table)
    names = sorted(set(coords) - set(cfg["data"]["exclude_stations"]))
    lo, hi = cfg["data"]["start_date"], cfg["data"]["end_date"]
    files = []
    for f in sorted(glob.glob(os.path.join(folder, "days", "*.h5"))):
        day = os.path.basename(f)[:-3]
        if (lo is None or day >= str(lo)) and (hi is None or day <= str(hi)):
            files.append(f)
    if not files:
        raise R.DataError("no cleaned day in %s within data.start_date / end_date: run `lant clean`" % folder)
    rates = set()
    for f in files:
        with h5py.File(f, "r") as h:
            rates.add(float(h.attrs["fs"]))
    if len(rates) > 1:
        raise R.DataError("the cleaned days have different sampling rates %s: run `lant clean` again" % sorted(rates))
    fs = rates.pop()
    if cfg["clean"]["fs_hz"] is not None and float(cfg["clean"]["fs_hz"]) != fs:
        raise R.DataError(
            "the cleaned days are at %g Hz but clean.fs_hz is %g: run `lant clean` again"
            % (fs, float(cfg["clean"]["fs_hz"]))
        )
    return files, names, {n: coords[n] for n in names}, fs


def run(cfg):
    C.check_cc(cfg)
    # the checks of the settings against lant clean's results before the step starts: a mistake leaves the results
    # and figures of the last lant cc as they are
    sources, names, coords, fs = _cleaned(cfg)
    C.check_fs(fs, float(cfg["cc"]["fmax_hz"]), "the sampling rate of the cleaned days")
    C.check_samples(cfg, fs)
    if cfg["data"]["response"]:
        with h5py.File(sources[0], "r") as h:
            pre = list(h.attrs["prefilter_hz"])
        if not pre or pre[0] > cfg["cc"]["fmin_hz"] + 1e-9 or pre[1] < cfg["cc"]["fmax_hz"] - 1e-9:
            raise R.DataError(
                "the responses were removed with a pre-filter flat over %s Hz, not the whole "
                "correlation band: run `lant clean` again" % pre
            )
    if len(names) < 2:
        raise R.DataError("fewer than two cleaned stations (after data.exclude_stations)")
    iu, ju, dist, az = pairs_of(names, coords, cfg["cc"]["max_distance_km"])
    if not iu.size:
        raise C.ConfigError("cc.max_distance_km %g km leaves no pair" % float(cfg["cc"]["max_distance_km"]))
    with Step(cfg, "2_cc", ["data", "cc", "cores"]) as step:
        n_cores, how = resources.cores(cfg["cores"])
        step.say("cores: %d (%s)" % (n_cores, how))
        step.derive("fs_hz", fs, "sampling rate of the cleaned days (1_clean/data/days)")
        step.say(
            "%d stations, %d pairs, %d cleaned days (%s to %s) at %g Hz"
            % (
                len(names),
                iu.size,
                len(sources),
                os.path.basename(sources[0])[:-3],
                os.path.basename(sources[-1])[:-3],
                fs,
            )
        )
        opt = _settings(cfg["cc"], fs)
        nsub = len(sources) * (24 // opt["substack_hours"])
        if nsub < 3:  # the error estimate of lant disp leaves one sub-stack out at a time
            step.say(
                "WARNING: %d sub-stacks (%d days x 24 / cc.substack_hours %d): lant disp's jackknife needs at least 3; "
                "use a shorter cc.substack_hours now, or set disp.max_jackknife_rel: null"
                % (nsub, len(sources), opt["substack_hours"])
            )
        nlag = 2 * int(round(opt["maxlag"] * opt["fs"])) + 1
        nband = int((opt["fmax"] - opt["fmin"]) * opt["segment"]) + 1  # frequencies of the band
        day_bytes = (
            len(names) * R.DAY * opt["fs"] * 5  # the day's data and mask
            + iu.size * nlag * 4 * (24 // opt["substack_hours"] + 2)  # correlations of the sub-stacks
            + iu.size * nband * 16  # the pair sums of a time bin (complex128)
            + SEGMENT_BLOCK * len(names) * nband * 8  # the spectra of a block of segments (complex64)
        )
        nproc = resources.parallel(len(sources), n_cores, day_bytes * 1.5)
        threads = max(1, n_cores // nproc)
        step.say("days in parallel: %d, threads each: %d (about %.1f GB per day)" % (nproc, threads, day_bytes / 1e9))
        out_dir = step.path("days")
        os.makedirs(out_dir, exist_ok=True)
        shared = dict(
            opt=opt,
            out_dir=out_dir,
            names=set(names),
            station_pos={n: k for k, n in enumerate(names)},
            pair_i=iu,
            pair_j=ju,
        )
        with resources.processes(nproc, initializer=_init, initargs=(shared, threads)) as ex:
            for k, f in enumerate(as_completed([ex.submit(_one_day, s) for s in sources])):
                day, msg, _ = f.result()
                step.say("  day %s: %s   [%d/%d]" % (day, msg, k + 1, len(sources)))
        files = [os.path.join(out_dir, os.path.basename(f)) for f in sources]
        files = [f for f in files if os.path.exists(f)]
        stale = set(os.listdir(out_dir)) - {os.path.basename(f) for f in files}
        for f in sorted(stale):  # days outside the present selection would otherwise enter the stack
            os.remove(os.path.join(out_dir, f))
            step.say("  removed %s (not a day of this run)" % f)
        if not files:
            raise R.DataError("no day has data for both stations of a selected pair")
        rej = rejected_by_station(files)
        if rej:
            worst = max(rej, key=rej.get)
            many = sorted(s for s, r in rej.items() if r > 0.5)
            step.say(
                "segments not used (peak above cc.max_over_std x 1.4826 MAD of the station-day, or flat), per "
                "station: median %.1f %%, largest %.1f %% (%s); stations above 50 %%: %s"
                % (100 * np.median(list(rej.values())), 100 * rej[worst], worst, ", ".join(many) or "none")
            )
        method = cfg["cc"]["stack_method"]
        step.say("stacking %d days (%s)" % (len(files), method))
        ccf, cnt, weights, down, active = stack_days(files, iu.size, nlag, method, n_cores)
        if method == "robust" and active:
            step.say(
                "robust stack: %d of %d sub-stacks with data down-weighted (%.1f %%)"
                % (down, active, 100 * down / active)
            )
        valid = cnt > 0
        if not valid.any():
            raise R.DataError(
                "no selected pair has a common usable segment. Check cc.segment_s, gaps in 1_clean, flat "
                "records and the cc.max_over_std rejection rates"
            )
        lines = detect_spectral_lines(ccf[valid], fs, opt["fmin"], opt["fmax"]) if valid.any() else []
        notches = [(float(fc), float(hw)) for fc, hw in (cfg["cc"]["notch_hz"] or [])]
        if lines and not notches:
            desc = ", ".join("%.2f Hz (%.1fx)" % (fc, r) for fc, _, r in lines[:8]) + (" ..." * (len(lines) > 8))
            step.say(
                "WARNING: %d narrowband spectral line(s) in the stack: %s; they leave vertical stripes in the pair "
                "figures of lant disp; to notch them, list them in cc.notch_hz ([[f_Hz, half_width_Hz], ...]) and "
                "run `lant cc` again" % (len(lines), desc)
            )
        if notches:
            ccf = apply_notches(ccf, fs, notches)
            step.say(
                "zero-phase notches applied (%d): %s"
                % (len(notches), ", ".join("%.3g+-%.2g Hz" % (fc, hw) for fc, hw in notches))
            )
            step.number("notches_hz", [[round(fc, 4), round(hw, 4)] for fc, hw in notches])
        with h5py.File(step.path("stack.h5.tmp"), "w") as h:
            h["ccf"] = ccf
            h["count"] = cnt
            if weights is not None:
                h["weights"] = weights  # [sub-stack of the days in order, pair]: count x Huber weight
            h["sta1"] = np.array([names[i] for i in iu], "S")
            h["sta2"] = np.array([names[j] for j in ju], "S")
            for key, idx in (("1", iu), ("2", ju)):
                h["lon" + key] = np.array([coords[names[i]]["lon"] for i in idx])
                h["lat" + key] = np.array([coords[names[i]]["lat"] for i in idx])
            h["dist_km"] = dist
            h["az_deg"] = az
            h["days"] = np.array([os.path.basename(f) for f in files], "S")
            h.attrs.update(opt)
            h.attrs["stack_method"] = method
            h.attrs["notches_hz"] = json.dumps(notches)
        os.replace(step.path("stack.h5.tmp"), step.path("stack.h5"))
        with_data = int((cnt > 0).sum())
        step.number("stations", len(names))
        step.number("pairs", int(iu.size))
        step.number("pairs with data", with_data)
        step.number("days", len(files))
        step.number("median segments per pair", int(np.median(cnt[cnt > 0])) if with_data else 0)
        from .plotting import cc_figures

        cc_figures.make(cfg, step)
