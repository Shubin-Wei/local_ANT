"""The input files of the 3-D inversion, in DSurfTomo's formats (Fang et al. 2015; DSurfTomo manual v1.4), so that
the same project can also be run with the original DSurfTomo:

  surfdata.dat   one block per (period, source station): "# lat lon period_index 2 k", then "lat lon v" of each
                 receiver (2: Rayleigh; k = 0 phase velocity c, k = 1 group velocity U); period indices count the
                 sorted periods of each kind (from 1); the phase blocks come first, as CalSurfG visits them
  DSurfTomo.in   grid, regularization, velocity bounds, iterations, periods, synthetic flag, noise, rejection k
  MOD            the depth nodes, then for every depth ny lines of nx Vs (here a laterally uniform 1-D model)
  MOD.true       resolution test only: the true model, MOD without its depth line

Grid (x = latitude from north to south, y = longitude from west to east, as DSurfTomo): the stations with data plus
a margin of 3 cells on each side; DSurfTomo neither updates nor writes the outermost ring of nodes.
"""

import math
from collections import defaultdict

import numpy as np

from ..signal import on_grid

KM_PER_DEG = 2 * np.pi * 6371.0 / 360.0  # on DSurfTomo's sphere
MARGIN_CELLS = 3
MAX_PERIODS = 60  # NP of DSurfTomo's CalSurfG
KINDS = {"phase": ("c_kms", 0), "group": ("u_kms", 1)}


def vp_vs(cfg):
    """inv.vp_vs_ratio as the forward calculation takes it (dsurf_disp96.materials): 0 for Brocher (2005)."""
    r = cfg["inv"]["vp_vs_ratio"]
    return 0.0 if r is None else float(r)


def kinds(data):
    """inv.data -> the kinds of velocity used: phase, group or both."""
    if data not in ("phase", "group", "both"):
        raise ValueError("inv.data must be phase, group or both")
    return ["phase", "group"] if data == "both" else [data]


INV_EVERY = 5  # inversion frequencies: every fifth point of the 1-2-5 measurement grid (lant.signal.grid_freqs),
# 1, 1.5, 2, 3, 4, 5, 7.5, 10 x 10^k Hz: 7 per decade, 2.1 per octave, neighbours 25-50 % apart (about one half-gain
# half-width of the Gaussian filters, 37 % for alpha = 5: nearly independent values; the computing time scales with
# the number of periods).  The two round subsets of the grid are every second (5.4 per octave) and every fifth
# point; every fifth is the nearer to the 3 per octave (R10) of the earlier default


def inversion_freqs(freqs_available, every=INV_EVERY):
    """Frequencies on the inversion grid (every-th of 1-2-5), anchored at both ends of freqs_available."""
    f = np.sort(np.unique(np.asarray(freqs_available, float)))
    if f.size <= 2:
        return f
    g = f[on_grid(f, every)]
    if not g.size:
        return np.array([f[0], f[-1]])
    out = list(g)
    if g[0] / f[0] >= 1.15:
        out.insert(0, float(f[0]))
    if f[-1] / g[-1] >= 1.15:
        out.append(float(f[-1]))
    return np.array(out)


def records(table, data="phase", only=None):
    """Rows of 3_disp/data/dispersion.csv -> (records [dict(sta1=(lat, lon), sta2, values {(kind, period): v},
    index {(k, period index): v})], periods {kind: sorted periods}, merged) for the kinds of inv.data; only: {kind:
    periods kept} (None: all the frequencies of the inversion grid, INV_EVERY).

    The pairs are told apart by their station names.  DSurfTomo knows a station by its coordinates only: the pairs
    between the same two places (two stations at one place) become one record holding the mean of their
    velocities; merged counts the velocities that went into such a mean beyond the first."""
    by, place = defaultdict(dict), {}
    if only is None:
        keep = on_grid(table["frequency_hz"], INV_EVERY)
    else:
        all_only = {round(float(t), 6) for ps in only.values() for t in ps}
        keep = np.isin(np.round(table["period_s"], 6), list(all_only))
    for kind in kinds(data):
        col = table[KINDS[kind][0]]
        for i in np.where(keep & np.isfinite(col))[0]:
            key = (table["sta1"][i], table["sta2"][i])
            place[key] = ((table["lat1"][i], table["lon1"][i]), (table["lat2"][i], table["lon2"][i]))
            t = round(float(table["period_s"][i]), 6)
            if only is None or t in only[kind]:
                by[key][(kind, t)] = float(col[i])
    same = defaultdict(list)
    for key in sorted(by):
        same[tuple(sorted(place[key]))].append(key)
    merged, joined = 0, []
    for keys in same.values():
        vals = defaultdict(list)
        for key in keys:
            for kt, v in by[key].items():
                vals[kt].append(v)
        merged += sum(len(v) - 1 for v in vals.values())
        joined.append((place[keys[0]], {kt: float(np.mean(v)) for kt, v in vals.items()}))
    periods = {kind: sorted({t for _, v in joined for (k, t) in v if k == kind}) for kind in kinds(data)}
    if sum(len(p) for p in periods.values()) > MAX_PERIODS:
        raise RuntimeError(
            "%d periods; DSurfTomo takes at most %d: narrow the measurement band (disp.fmin_hz, fmax_hz)"
            % (sum(len(p) for p in periods.values()), MAX_PERIODS)
        )
    idx = {(kind, t): (KINDS[kind][1], n + 1) for kind, ps in periods.items() for n, t in enumerate(ps)}
    recs = [dict(sta1=a, sta2=b, values=v, index={idx[kt]: c for kt, c in v.items()}) for (a, b), v in joined]
    return recs, periods, merged


def write_surfdata(recs, path):
    grouped = defaultdict(list)
    stations = set()
    for r in recs:
        stations.update([r["sta1"], r["sta2"]])
        for k, v in r["index"].items():
            grouped[(k, r["sta1"])].append((r["sta2"], v))
    max_rcv, per_period = 0, defaultdict(set)
    with open(path, "w") as fh:
        for key in sorted(grouped, key=lambda it: (it[0], it[1][0], it[1][1])):
            (kind, k), (lat1, lon1) = key
            rcv = sorted(grouped[key])
            max_rcv = max(max_rcv, len(rcv))
            per_period[(kind, k)].add((lat1, lon1))
            fh.write("# %.6f %.6f %d 2 %d\n" % (lat1, lon1, k, kind))
            for (lat2, lon2), v in rcv:
                fh.write("%.6f %.6f %.6f\n" % (lat2, lon2, v))
    nsrc = max(max_rcv, max(len(v) for v in per_period.values()), len(stations))
    return dict(nsrc=nsrc, travel_times=sum(len(r["index"]) for r in recs), stations=sorted(stations))


def grid(points, spacing_km):
    """points [(lat, lon)] -> dict(nx, ny, goxd, gozd, dvxd, dvzd): equal spacing in km in both directions.

    DSurfTomo's grid: (goxd, gozd) is the first inner node, index 1 (model_lines of dsurf_main, CalSurfG); the
    nodes of index 0 and n-1 are the fixed outer boundary.  The inner nodes reach MARGIN_CELLS cells beyond the
    stations on every side."""
    lats, lons = [p[0] for p in points], [p[1] for p in points]
    lat0 = 0.5 * (min(lats) + max(lats))
    dvx = float("%.3g" % (spacing_km / KM_PER_DEG))
    dvz = float("%.3g" % (spacing_km / (KM_PER_DEG * math.cos(math.radians(lat0)))))
    nx = int(math.ceil((max(lats) - min(lats)) / dvx - 1e-9)) + 1 + 2 * MARGIN_CELLS + 2
    ny = int(math.ceil((max(lons) - min(lons)) / dvz - 1e-9)) + 1 + 2 * MARGIN_CELLS + 2
    return dict(
        nx=nx, ny=ny, goxd=max(lats) + MARGIN_CELLS * dvx, gozd=min(lons) - MARGIN_CELLS * dvz, dvxd=dvx, dvzd=dvz
    )


def node_coords(g):
    """Latitudes [nx] and longitudes [ny] of all nodes, the outer boundary included (index 1 at goxd, gozd)."""
    lat = g["goxd"] - (np.arange(g["nx"]) - 1) * g["dvxd"]
    lon = g["gozd"] + (np.arange(g["ny"]) - 1) * g["dvzd"]
    return lat, lon


def write_control(path, g, nz, nsrc, inv, periods, synthetic=0, noise=0.0):
    def line(v, c):
        return "%-33s%s\n" % (v, "c: " + c)

    from .start_model import MINTHK

    with open(path, "w") as fh:
        fh.write("c" * 69 + "\nc INPUT PARAMETERS (written by lant)\n" + "c" * 69 + "\n")
        fh.write(line("surfdata.dat", "data file"))
        fh.write(line("%d %d %d" % (g["nx"], g["ny"], nz), "nx ny nz (grid number in lat lon and depth direction)"))
        fh.write(line("%.6f %.6f" % (g["goxd"], g["gozd"]), "goxd gozd (upper left point,[lat,lon])"))
        fh.write(line("%.6f %.6f" % (g["dvxd"], g["dvzd"]), "dvxd dvzd (grid interval in lat and lon direction)"))
        fh.write(line("%d" % nsrc, "max(sources, receivers)"))
        fh.write(line("%.6g %.6g" % (inv["weight"], inv["damping"]), "weight damp (lant: of the model, as means)"))
        fh.write(line("%d" % MINTHK, "sublayers (for computing depth kernel, 2~5)"))
        fh.write(line("%.4f %.4f" % (inv["vs_min"], inv["vs_max"]), "minimum velocity, maximum velocity"))
        fh.write(line("%d" % inv["iterations"], "maximum iteration"))
        fh.write(line("0.100", "sparsity fraction (not used by lant)"))
        for kind, name in (("phase", "kmaxRc"), ("group", "kmaxRg")):
            ps = periods.get(kind, [])
            fh.write(line("%d" % len(ps), name + " (followed by periods)" if ps else name))
            if ps:
                fh.write(" ".join("%.6f" % t for t in ps) + "\n")
        for k in ("kmaxLc", "kmaxLg"):
            fh.write(line("0", k))
        fh.write(line("%d" % synthetic, "synthetic flag(0:real data,1:synthetic)"))
        fh.write(line("%.3f" % noise, "noiselevel"))
        fh.write(line("%.3f" % inv["outlier_mad"], "threshold (lant: k of the Huber weights beyond k x 1.4826 MAD)"))


def write_model(path, z, vs, g, header=True, pattern=None, depth_sign=None):
    """1-D model on every node; pattern [ny, nx] (a fraction) applied as vs (1 + s pattern), s = depth_sign[k]."""
    with open(path, "w") as f:
        if header:
            f.write(" ".join("%7.3f" % d for d in z) + "\n")
        for k in range(len(z)):
            s = 1.0 if depth_sign is None else depth_sign[k]
            for j in range(g["ny"]):
                row = vs[k] * (1 + s * pattern[j]) if pattern is not None else np.full(g["nx"], vs[k])
                f.write(" ".join("%.5f" % v for v in row) + "\n")


def checker_pattern(g, cell_km, amplitude, line=None):
    """[ny, nx] checkerboard: amplitude x sin(pi x / cell) sin(pi y / cell), x, y in km from the grid corner; for a
    line array (line: (name, (lon, lat) start, (lon, lat) end) of maps.section_lines) amplitude x sin(pi u / cell), u
    in km along the line from its start, so that the line sees the full pattern wherever it lies in the grid."""
    lat, lon = node_coords(g)
    if line is not None:
        (lon_a, lat_a), (lon_b, lat_b) = line[1], line[2]
        ky = KM_PER_DEG
        kx = KM_PER_DEG * math.cos(math.radians(0.5 * (lat_a + lat_b)))
        ux, uy = (lon_b - lon_a) * kx, (lat_b - lat_a) * ky
        LON, LAT = np.meshgrid(lon, lat, indexing="ij")
        u = ((LON - lon_a) * kx * ux + (LAT - lat_a) * ky * uy) / math.hypot(ux, uy)
        return amplitude * np.sin(np.pi * u / cell_km)
    x = (g["goxd"] - lat) * KM_PER_DEG
    y = (lon - g["gozd"]) * KM_PER_DEG * math.cos(math.radians(np.mean(lat)))
    return amplitude * np.outer(np.sin(np.pi * y / cell_km), np.sin(np.pi * x / cell_km))


def read_inverted(path, depths):
    """DSurfTomo's model output (lon lat depth Vs of the updated nodes) -> rows [lon, lat, depth, vs]."""
    a = np.loadtxt(path, ndmin=2)
    return a[:, :4]
