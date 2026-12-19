"""Raw records: the index of the files, which records belong to which station, and reading one station-day.

Index: every file under data.raw_dir is read once with ObsPy (headers only; any format ObsPy recognises, any folder
layout).  The index is the table 1_clean/data/record_index.csv (file, network, station, location, channel, sampling
rate, start, end); a file whose size and modification time did not change is not read again, unless the stations of
the table or data.channel changed (records of other stations and channels are kept only as one span per file).  Files ObsPy cannot read are
listed in the log and skipped.

Stations: a record belongs to a station of the table when its header network and station codes are the table's
(NET.STA), or, for a table without a network column, when its station code is.  Only channels matching
data.channel (default "*Z", the vertical component) are used; a station with records on several location / channel
/ rate combinations uses the one with most data (the log lists the others).  Names that do not match are reported,
never guessed.  When the table gives a station's start and end (an instrument moved during the survey), only its
records within them are used, cut at those times; the log gives the hours outside.

Station-day (read_day): a UTC day 00:00-24:00, on the exact sample grid of the raw rate; gaps stay gaps (no
interpolation, no zero filling); each file resampled onto the grid before they are merged; the median of each
gap-free piece is removed; the response is removed when data.response is given (to ground velocity, ObsPy's
remove_response, pre-filter flat in the correlation band; Bensen et al. 2007 sect. 2.1);
zero-phase 8th-order Butterworth low-pass at 0.8 x the new Nyquist frequency and decimation by a whole factor.
"""

import csv
import fnmatch
import hashlib
import os
from collections import defaultdict

import numpy as np

DAY = 86400.0


class DataError(ValueError):
    pass


# ----------------------------------------------------------------------------------------------------- the index
INDEX_COLUMNS = [
    "file", "size", "mtime", "network", "station", "location", "channel", "fs", "start", "end", "cmpinc", "context"
]  # fmt: skip


def find_files(raw_dir):
    if not raw_dir or not os.path.isdir(raw_dir):
        raise DataError("data.raw_dir %s is not a directory" % raw_dir)
    raw_dir = os.path.abspath(raw_dir)
    out = []
    for root, dirs, files in os.walk(raw_dir, followlinks=True):
        dirs[:] = sorted(d for d in dirs if not d.startswith("."))
        out += [os.path.join(root, f) for f in sorted(files) if not f.startswith(".")]
    return out


def read_quiet(path, **kw):
    """obspy.read without printing its warnings (recorder files often carry padding blocks, one warning each)."""
    import warnings

    import obspy

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return obspy.read(path, **kw)


def _want_codes(table):
    if not table:
        return None
    return {(s["network"], s["station"]) if s["network"] else s["station"] for s in table.values()}


def _scan_context(want_codes, channel):
    """Fingerprint of what _scan keeps in detail: the table's station codes and data.channel."""
    codes = None if want_codes is None else sorted(map(str, want_codes))
    return hashlib.sha1(repr((codes, channel)).encode()).hexdigest()[:16]


def _scan_task(args):
    return _scan(*args)


def _scan(path, want_codes=None, channel=None):
    st = os.stat(path)
    try:
        traces = read_quiet(path, headonly=True)
    except Exception as exc:
        return path, None, "%s: %s" % (type(exc).__name__, str(exc)[:120])
    grouped = defaultdict(list)
    for tr in traces:
        s = tr.stats
        ci = s.sac.get("cmpinc") if "sac" in s else None
        grouped[(s.network, s.station, s.location, s.channel, float(s.sampling_rate))].append(
            (
                s.starttime.timestamp,
                s.endtime.timestamp + 1.0 / s.sampling_rate,
                "" if ci is None or ci == -12345.0 else float(ci),
            )
        )
    rows = []
    for (net, sta, loc, cha, fs), spans in grouped.items():
        wanted = want_codes is None or (net, sta) in want_codes or sta in want_codes
        ch_ok = channel is None or fnmatch.fnmatch(cha, channel)
        if not wanted or not ch_ok:
            spans = [(min(a for a, _, _ in spans), max(b for _, b, _ in spans), spans[0][2])]
        elif len(spans) > 50:
            by_hr = defaultdict(list)
            for a, b, ci in spans:
                by_hr[int(a // 3600)].append((a, b, ci))
            spans = [(min(x[0] for x in v), max(x[1] for x in v), v[0][2]) for _, v in sorted(by_hr.items())]
        for a, b, ci in spans:
            rows.append(
                dict(
                    file=path,
                    size=st.st_size,
                    mtime=st.st_mtime_ns,
                    network=net,
                    station=sta,
                    location=loc,
                    channel=cha,
                    fs=fs,
                    start=a,
                    end=b,
                    cmpinc=ci,
                    context=_scan_context(want_codes, channel),
                )
            )
    return path, rows, None


def build_index(raw_dir, index_csv, n_cores=1, log=print, table=None, channel=None):
    """Scan the headers (reusing index_csv for unchanged files) -> (rows, unreadable [(file, reason)])."""
    files = find_files(raw_dir)
    if not files:
        raise DataError("no files under %s" % raw_dir)
    old = defaultdict(list)
    if os.path.exists(index_csv):
        with open(index_csv, newline="") as fh:
            for r in csv.DictReader(fh):
                old[r["file"]].append(r)
    want = _want_codes(table)
    context = _scan_context(want, channel)
    rows, bad_rows, todo, unreadable = [], [], [], []
    for f in files:
        st = os.stat(f)
        prev = old.get(f)
        same = prev and int(prev[0]["size"]) == st.st_size and int(prev[0]["mtime"]) == st.st_mtime_ns
        if same and prev[0].get("context") == context:
            valid = [_typed(r) for r in prev if r["network"] != "" or r["station"] != ""]
            if valid:
                rows += valid
            else:
                bad_rows += prev
                unreadable.append((f, "not a seismic record (cached)"))
        else:
            todo.append(f)
    log("  %d files: %d indexed before, %d to read" % (len(files), len(files) - len(todo), len(todo)))
    if todo:
        from .resources import processes

        tasks = [(f, want, channel) for f in todo]
        every = max(1, len(todo) // 10)  # a line per tenth of the files
        with processes(max(1, min(n_cores, len(todo)))) as ex:
            for k, (path, got, err) in enumerate(ex.map(_scan_task, tasks, chunksize=8), 1):
                if got is None:
                    unreadable.append((path, err))
                    st = os.stat(path)
                    bad_rows.append(
                        dict.fromkeys(INDEX_COLUMNS, "")
                        | {"file": path, "size": st.st_size, "mtime": st.st_mtime_ns, "context": context}
                    )
                else:
                    rows += got
                if k % every == 0 or k == len(todo):
                    log("  headers read: %d / %d files" % (k, len(todo)))
    rows.sort(key=lambda r: (r["file"], r["start"]))
    all_rows = sorted(rows + bad_rows, key=lambda r: (r["file"], str(r["start"])))
    os.makedirs(os.path.dirname(index_csv), exist_ok=True)
    with open(index_csv + ".tmp", "w", newline="") as fh:
        w = csv.DictWriter(fh, INDEX_COLUMNS)
        w.writeheader()
        for r in all_rows:
            w.writerow({k: r[k] for k in INDEX_COLUMNS})
    os.replace(index_csv + ".tmp", index_csv)
    return rows, unreadable


def _typed(r):
    out = dict(r)
    for k in ("fs", "start", "end"):
        out[k] = float(r[k])
    out["size"], out["mtime"] = int(r["size"]), int(r["mtime"])
    out["cmpinc"] = float(r["cmpinc"]) if r["cmpinc"] not in ("", None) else ""
    return out


# ------------------------------------------------------------------------------------------------ the stations
def match(rows, table, channel="*Z", exclude=()):
    """Records of each table station -> (records {name: [rows]}, notes [str]).

    The name of a station is the table's: NET.STA, or STA for a table without networks (then the header network
    must be unique for that code)."""
    notes = []
    by_code = defaultdict(list)
    for r in rows:
        if fnmatch.fnmatch(r["channel"], channel):
            by_code[(r["network"], r["station"])].append(r)
    found, all_time, used_time = {}, {}, defaultdict(float)
    for name, s in table.items():
        if name in exclude:
            continue
        if s["network"]:
            got = by_code.get((s["network"], s["station"]), [])
        else:
            nets = sorted({n for (n, c) in by_code if c == s["station"]})
            if len(nets) > 1:
                notes.append(
                    "%s: records of networks %s carry this station code; give the network in the table"
                    % (name, ", ".join(nets))
                )
                continue
            got = by_code.get((nets[0], s["station"]), []) if nets else []
        if got and "start" in s:  # the records within the station's time at this place (lant.stations: moved)
            code = "%s.%s" % (got[0]["network"], got[0]["station"])
            on, off = s["start"], s["end"]
            all_time[code] = sum(r["end"] - r["start"] for r in got)
            got = [dict(r, start=max(r["start"], on), end=min(r["end"], off), on=on, off=off) for r in got]
            got = [r for r in got if r["end"] > r["start"]]
            used_time[code] += sum(r["end"] - r["start"] for r in got)
        if not got:
            continue
        found[name] = _one_sensor(name, got, notes)
    outside = [
        (code, (all_time[code] - used_time[code]) / 3600)
        for code in sorted(all_time)
        if all_time[code] - used_time[code] > 3.6  # ignore < 0.001 h floating-point dust
    ]
    if outside:
        notes.append(
            "%d station%s with records outside the table times (%.1f h total, not used): %s%s"
            % (
                len(outside),
                "" if len(outside) == 1 else "s",
                sum(h for _, h in outside),
                ", ".join("%s (%.1f h)" % it for it in outside[:5]),
                " ..." if len(outside) > 5 else "",
            )
        )
    table_codes = {(s["network"], s["station"]) if s["network"] else s["station"] for s in table.values()}
    extra = sorted({"%s.%s" % k for k in by_code if k not in table_codes and k[1] not in table_codes})
    if extra:
        notes.append(
            "records of %d stations not in the table (not used): %s%s"
            % (len(extra), ", ".join(extra[:20]), " ..." if len(extra) > 20 else "")
        )
    missing = sorted(set(table) - set(found) - set(exclude))
    if missing:
        notes.append(
            "%d table stations without %s records: %s%s"
            % (len(missing), channel, ", ".join(missing[:20]), " ..." if len(missing) > 20 else "")
        )
    return found, notes


def _one_sensor(name, rows, notes):
    """One location / channel / rate per station: the one with most data."""
    dur = defaultdict(float)
    for r in rows:
        dur[(r["location"], r["channel"], r["fs"])] += r["end"] - r["start"]
    best = max(dur, key=dur.get)
    if len(dur) > 1:
        notes.append(
            "%s: used %s.%s %g Hz; also present: %s"
            % (
                name,
                best[0],
                best[1],
                best[2],
                ", ".join("%s.%s %g Hz (%.1f h)" % (k[0], k[1], k[2], v / 3600) for k, v in dur.items() if k != best),
            )
        )
    return [r for r in rows if (r["location"], r["channel"], r["fs"]) == best]


def days(records, start_date=None, end_date=None):
    """UTC days (timestamps of 00:00) that hold records, within data.start_date / end_date."""
    import obspy

    lo = obspy.UTCDateTime(str(start_date)).timestamp if start_date else -np.inf
    hi = obspy.UTCDateTime(str(end_date)).timestamp if end_date else np.inf
    out = set()
    for rows in records.values():
        for r in rows:
            t = np.floor(r["start"] / DAY) * DAY
            while t < r["end"]:
                if lo <= t <= hi:
                    out.add(t)
                t += DAY
    return sorted(out)


def day_name(t0):
    import obspy

    return obspy.UTCDateTime(t0).strftime("%Y-%m-%d")


# -------------------------------------------------------------------------------------------------- the responses
def response_files(path):
    """The response file, or every file under the response folder."""
    return [path] if os.path.isfile(path) else sorted(os.path.join(r, f) for r, _, fs in os.walk(path) for f in fs)


def load_responses(path):
    """Inventory of a response file or of every readable file of a folder (StationXML, RESP, dataless SEED ...)."""
    import obspy

    inv, bad = None, []
    for f in response_files(path):
        try:
            part = obspy.read_inventory(f)
        except Exception as exc:
            bad.append("%s (%s)" % (f, str(exc)[:60]))
            continue
        inv = part if inv is None else inv + part
    if inv is None:
        raise DataError(
            "data.response: no file under %s is a response file ObsPy reads: %s" % (path, "; ".join(bad[:3]))
        )
    return inv


def response_taper_s(band):
    """Length (s) of the cosine taper at each end of a piece before its response is removed, at most: two periods of
    the lowest pre-filter frequency, half the lower band edge (and at most 5 % of the piece)."""
    return 2.0 / (0.5 * band[0])


def middle(tr):
    """The time the response file is asked at for a piece within one epoch (response_epochs): its middle, never on
    the boundary of two epochs, where both match."""
    return tr.stats.starttime + 0.5 * (tr.stats.endtime - tr.stats.starttime)


def response_epochs(tr, inv):
    """The trace cut where the response file starts or ends an epoch of its channel, so that each piece has one
    response and one orientation -> [traces]."""
    s = tr.stats
    t0, t1 = s.starttime, s.endtime
    sel = inv.select(network=s.network, station=s.station, location=s.location, channel=s.channel)
    times = {t.timestamp for net in sel for sta in net for ch in sta for t in (ch.start_date, ch.end_date) if t}
    cuts = [type(t0)(t) for t in sorted(times) if t0.timestamp < t <= t1.timestamp]
    out, start = [], t0
    for t in cuts + [None]:  # the samples before t, then those from t on
        piece = tr.slice(start, None if t is None else t - 0.5 * s.delta, nearest_sample=False)
        if piece.stats.npts:
            out.append(piece)
        start = t
    return out


def remove_response(tr, inv, band):
    """Response of the trace's NET.STA.LOC.CHA removed from a gap-free piece within one epoch (response_epochs), to
    ground velocity, in place (asked at the piece's time, not the day's: a station's epoch begins when it was
    installed).  Pre-filter:
    cosine edges from half the lower band edge to it and from the upper edge to 1.25 x it (flat inside the band, no
    water level)."""
    f2, f3 = band
    nyq = 0.5 * tr.stats.sampling_rate
    pf = [0.5 * f2, f2, min(f3, 0.8 * nyq), min(1.25 * f3, nyq)]
    try:
        tr.stats.response = inv.get_response(tr.id, middle(tr))
    except Exception as exc:
        raise DataError("data.response has no response for %s at %s" % (tr.id, middle(tr))) from exc
    frac = min(0.05, response_taper_s(band) / (tr.stats.npts * tr.stats.delta))
    tr.data = tr.data.astype(np.float64)
    tr.remove_response(output="VEL", pre_filt=pf, water_level=None, zero_mean=True, taper=True, taper_fraction=frac)
    del tr.stats.response
    return tr


# ----------------------------------------------------------------------------------------------- one station-day
def _decimate(d, q, sos, pad, r0):
    """Zero-phase low-pass of one gap-free piece in blocks (memory independent of its length) and its samples
    r0, r0 + q, r0 + 2q, ..."""
    from scipy.signal import sosfiltfilt

    idx = np.arange(r0, d.size, q)
    out = np.empty(idx.size, np.float32)
    block = max(q * 4096, (1 << 22) // q * q)
    for a in range(0, d.size, block):
        b = min(d.size, a + block)
        lo, hi = max(0, a - pad), min(d.size, b + pad)
        y = sosfiltfilt(sos, d[lo:hi])
        k0, k1 = int(np.searchsorted(idx, a)), int(np.searchsorted(idx, b))
        out[k0:k1] = y[idx[k0:k1] - lo]
    return out


def points_down(tr, cmpinc, inv):
    """A vertical sensor pointing down: dip +90 in the response file (data.response; StationXML dip is degrees down
    from the horizontal) when it gives one for the trace, otherwise SAC cmpinc 180 of the trace's file."""
    if inv is not None:
        try:
            dip = inv.get_orientation(tr.id, middle(tr)).get("dip")
        except Exception as exc:
            raise DataError("data.response has no channel %s at %s" % (tr.id, middle(tr))) from exc
        if dip is not None:
            return dip > 0
    return cmpinc not in ("", None) and abs(abs(float(cmpinc)) - 180) < 1


def read_margin(raw_fs, fs, band=None):
    """-> (pad, guard) raw samples of the low-pass beyond each end of a piece, and the raw data read beyond each end
    of the day (s).  The guard: max(1 s, 50 output samples), and with responses removed (band: the pre-filter band)
    at least their taper (response_taper_s), whose samples are not the recorded ground motion."""
    q = int(round(raw_fs / fs))
    pad = 200 * q
    guard_s = max(1.0, 50.0 / fs, response_taper_s(band) if band is not None else 0.0)
    guard = int(np.ceil(guard_s * raw_fs))
    return pad, guard, (pad + guard) / raw_fs + 1.0


def on_grid(tr, t0, min_npts):
    """A gap-free trace as float64 on the raw sample grid of the day starting at t0, resampled onto it (Lanczos) when
    it starts off the grid -> the trace, or None when it starts off the grid with fewer than min_npts samples.  Done
    before the traces are merged: Stream.merge puts a trace on the grid of the first one without shifting it."""
    import obspy

    tr.data = np.asarray(tr.data, np.float64)
    fs = tr.stats.sampling_rate
    grid = (tr.stats.starttime.timestamp - t0) * fs
    if abs(grid - round(grid)) <= 0.05:
        return tr
    if tr.stats.npts < min_npts:
        return None
    tr.interpolate(fs, starttime=obspy.UTCDateTime(t0 + np.ceil(grid) / fs), method="lanczos", a=20)
    return tr


def merge_on_grid(traces, t0, raw_fs):
    """Traces on the sample grid of the day starting at t0 -> the contiguous pieces of their samples, as Stream.merge
    method -1 then 0: an overlap of identical samples is joined, one where any sample differs becomes a gap.  Each
    trace is written once into one array of the day, so the time grows with the samples; Stream.merge copies the
    growing trace at every join, which for a day cut into some 10^5 records of a few seconds takes hours."""
    import obspy

    k = [int(round((tr.stats.starttime.timestamp - t0) * raw_fs)) for tr in traces]
    k0 = min(k)
    n = max(a + tr.stats.npts for a, tr in zip(k, traces)) - k0
    val = np.zeros(n)
    have = np.zeros(n, bool)
    bad = np.zeros(n, bool)
    for a, tr in sorted(zip(k, traces), key=lambda t: t[0]):
        s = slice(a - k0, a - k0 + tr.stats.npts)
        d = np.asarray(tr.data, np.float64)
        old = have[s]
        if old.any() and not np.array_equal(val[s][old], d[old]):
            bad[s] |= old
        val[s] = np.where(old, val[s], d)
        have[s] = True
    good = np.r_[False, have & ~bad, False]
    edges = np.flatnonzero(np.diff(good.astype(np.int8)))
    head = {key: traces[0].stats[key] for key in ("network", "station", "location", "channel")}
    return [
        obspy.Trace(
            val[a:b].copy(), dict(head, sampling_rate=raw_fs, starttime=obspy.UTCDateTime(t0 + (k0 + a) / raw_fs))
        )
        for a, b in zip(edges[::2], edges[1::2])
    ]


def decimation(raw_fs, fs):
    """The whole factor q = raw_fs / fs, or None: lant clean only decimates."""
    q = int(round(raw_fs / fs))
    return q if q >= 1 and abs(raw_fs / fs - q) <= 1e-6 else None


def read_day(rows, t0, fs, inv=None, band=None):
    """Records of one station for the UTC day starting at t0 -> (data at fs [86400 fs], valid mask) or (None, None).

    rows: the index rows of the station (one location / channel / rate).  A decimated sample is valid only when the
    raw data within the guard of read_margin were all present (the low-pass needs them).  Only the records within the
    station's time at its place are read (lant.stations: moved), before anything else is done with them.  A record of
    a sensor pointing down is multiplied by -1, file by file (points_down); with inv, each epoch of the response file
    uses its own orientation and response (response_epochs). Non-finite values are gaps before overlaps are merged."""
    import obspy
    from scipy.signal import butter

    raw_fs = rows[0]["fs"]
    q = decimation(raw_fs, fs)
    if q is None:
        raise DataError("raw sampling rate %g Hz is not a whole multiple of clean.fs_hz = %g Hz" % (raw_fs, fs))
    nout = int(round(DAY * fs))
    pad, guard, extra = read_margin(raw_fs, fs, band if inv is not None else None)
    want = (rows[0]["network"], rows[0]["station"], rows[0]["location"], rows[0]["channel"])
    on, off = rows[0].get("on", -np.inf), rows[0].get("off", np.inf)  # the station's time at this place
    r0, r1 = max(t0 - extra, on), min(t0 + DAY + extra, off)
    if r1 <= r0:
        return None, None
    st = obspy.Stream()
    cmpinc = {r["file"]: r["cmpinc"] for r in rows}
    for path in sorted({r["file"] for r in rows if r["end"] > r0 and r["start"] < r1}):
        part = read_quiet(path, starttime=obspy.UTCDateTime(r0), endtime=obspy.UTCDateTime(r1))
        for tr in part:
            s = tr.stats
            if (s.network, s.station, s.location, s.channel) == want and abs(s.sampling_rate - raw_fs) < 1e-6:
                for p in [tr] if inv is None else response_epochs(tr, inv):
                    if points_down(p, cmpinc[path], inv):
                        p.data = -p.data  # the same type as the other records (merge)
                    parts = [p]
                    if np.issubdtype(p.data.dtype, np.floating) and not np.isfinite(p.data).all():
                        # Let finite samples from another file fill holes before testing for conflicting overlaps.
                        p.data = np.ma.masked_invalid(p.data)
                        parts = p.split()
                    st.extend([x for x in (on_grid(x, t0, 2 * guard + 1) for x in parts) if x is not None])
    pieces = []
    for tr in merge_on_grid(st, t0, raw_fs) if len(st) else []:
        for p in [tr] if inv is None else response_epochs(tr, inv):
            if p.stats.npts <= 2 * guard + 1:
                continue
            if inv is not None:
                remove_response(p, inv, band)
            k0 = int(round((p.stats.starttime.timestamp - t0) * raw_fs))
            pieces.append((k0, np.asarray(p.data, np.float64)))
    lo = np.ceil((on - t0) * raw_fs)  # the raw samples within the station's time at this place, [lo, hi)
    hi = np.ceil((off - t0) * raw_fs)
    cut = [(int(max(a, lo)), int(min(a + d.size, hi))) for a, d in pieces]
    pieces = [(b0, d[b0 - a : b1 - a]) for (a, d), (b0, b1) in zip(pieces, cut) if b1 - b0 > 2 * guard + 1]
    pieces = [(a, d) for a, d in pieces if a + d.size > 0 and a < nout * q]
    if not pieces:
        return None, None
    sos = butter(8, 0.8 * fs / 2, btype="low", fs=raw_fs, output="sos")
    y = np.zeros(nout, np.float32)
    ok = np.zeros(nout, bool)
    for a, d in sorted(pieces, key=lambda t: t[0]):
        j0 = max(0, -(-a // q))
        j1 = min(nout, (a + d.size - 1) // q + 1)
        if j1 <= j0:
            continue
        med = float(np.median(d[:: max(1, d.size // 100000)]))  # each piece its own: offsets change across gaps
        r0 = j0 * q - a
        lo = max(0, r0 - pad - guard)
        hi = min(d.size, (j1 - 1) * q - a + 1 + pad + guard)
        z = _decimate(d[lo:hi] - med, q, sos, pad, r0 - lo)
        y[j0 : j0 + min(z.size, j1 - j0)] = z[: j1 - j0]
        g0 = max(j0, -(-(a + guard) // q))
        g1 = min(j1, (a + d.size - 1 - guard) // q + 1)
        if g1 > g0:
            ok[g0:g1] = True
    return y, ok
