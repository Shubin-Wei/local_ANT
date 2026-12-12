"""lant export-sac: the stacked correlations as SAC files, for other programs (e.g. EGFAnalysisTimeFreq).

One file per pair, STA1_STA2.sac, two-sided (b = -L / fs, L = round(maxlag fs) the samples of lags kept), with the
SAC headers of a correlation: the first station as the "event" (evlo, evla, kevnm) and the second as the station
(stlo, stla, kstnm), dist (km), az, and user0 = number of segments stacked.  Positive lags: energy travelling from station 1 to station 2.
"""

import os

import h5py
import numpy as np

from .step import need


def run(cfg, out_dir, min_count=1):
    import obspy
    from obspy.io.sac import SACTrace

    stack = need(cfg, "2_cc", "stack.h5")
    if os.path.isdir(out_dir) and any(f.endswith(".sac") for f in os.listdir(out_dir)):
        # the pairs of an earlier export that this one leaves out would stay beside its files
        raise FileExistsError("%s holds SAC files already: give a new folder" % out_dir)
    os.makedirs(out_dir, exist_ok=True)
    n = 0
    with h5py.File(stack, "r") as h:
        fs = float(h.attrs["fs"])
        cnt = h["count"][:]
        s1, s2 = [x.decode() for x in h["sta1"][:]], [x.decode() for x in h["sta2"][:]]
        for q in np.where(cnt >= min_count)[0]:
            tr = obspy.Trace(np.asarray(h["ccf"][q], np.float32))
            tr.stats.delta = 1.0 / fs
            sac = SACTrace.from_obspy_trace(tr)
            sac.b = -(h["ccf"].shape[1] // 2) / fs  # the lag of the first sample: -L / fs, L = round(maxlag fs)
            sac.evlo, sac.evla = float(h["lon1"][q]), float(h["lat1"][q])
            sac.stlo, sac.stla = float(h["lon2"][q]), float(h["lat2"][q])
            sac.kevnm, sac.kstnm = s1[q][-16:], s2[q].split(".")[-1][-8:]
            sac.dist, sac.az = float(h["dist_km"][q]), float(h["az_deg"][q])
            sac.user0 = float(cnt[q])
            sac.lcalda = False
            sac.write(os.path.join(out_dir, "%s_%s.sac" % (s1[q], s2[q])))
            n += 1
    print("%d SAC files written to %s" % (n, out_dir))
    return n
