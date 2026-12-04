"""Maps and sections drawn with GMT (PyGMT): the station map, map panels (Vs slices, checkerboards, ray paths) and
vertical sections of the model.

Model values are resampled bilinearly for display (the node values are not changed) and blanked outside the convex
hull of the stations, over a pale hill-shaded relief when one is available; GMT "seis" (red slow, blue fast) for Vs,
red - white - blue for perturbations.
"""

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .. import geo
from . import gmt as G

SECTION_SAMPLES = (1000, 400)  # samples along and down a section for display: enough for any length (bilinear)
TOPO_GAP = 0.4  # cm between a section and the relief above it: room for the station symbols


def station_map(cfg, stations, out, log=print):
    """stations {name: dict(lon, lat)}."""
    import pygmt
    from pygmt.params import Box, Position

    lon = [s["lon"] for s in stations.values()]
    lat = [s["lat"] for s in stations.values()]
    W, E, S, N = G.region(lon, lat)
    width = min(12.0, 14.0 / G.mercator_height(1.0, W, E, S, N))
    R, J = [W, E, S, N], "M%gc" % width
    dx, dy = G.nice_step(E - W, 3), G.nice_step(N - S, 4)
    km = G.scale_km(W, E, S, N)
    sym = 0.2 if len(stations) < 120 else 0.15

    def make(cv, relief):
        fig = cv.fig
        if relief:
            fig.grdimage(relief["topo"], shading=relief["shade"], cmap=relief["cpt"], region=R, projection=J)
        fig.plot(
            x=lon,
            y=lat,
            style="t%.2fc" % sym,
            fill="white",
            pen="0.6p,black",
            region=R,
            projection=J,
            label="Stations (%d)" % len(stations),
        )
        with pygmt.config(**G.geo_format(dx, dy)):
            fig.basemap(region=R, projection=J, frame=["WSne", "xa%gf%g" % (dx, dx / 4), "ya%gf%g" % (dy, dy / 4)])
        fig.scalebar(
            length="%gk" % km,
            position=Position("BL", cstype="inside", offset=("0.4c", "0.4c")),
            scale_loc=0.5 * (S + N),
            label="%g km" % km,
            fancy=True,
            box=Box(fill="white@30", clearance="0.1c"),
        )
        fig.legend(position="jTR+o0.15c", box="+p0.3p,gray60+gwhite@10")
        if relief:
            cv.colorbar(6.0, cmap=relief["cpt"], position="JBC+w6c/0.25c+h+o0c/1.0c", frame=["xaf+lElevation (m)"])

    return G.draw(cfg, make, out, log, region=(W, E, S, N), palette="geo")


def hull_ring(lon, lat):
    """Closed convex hull [n + 1, 2] of the points (an areal spread; a line has no hull)."""
    from scipy.spatial import ConvexHull, QhullError

    from ..config import ConfigError

    xy = np.c_[lon, lat]
    try:
        h = ConvexHull(xy)
    except QhullError:
        raise ConfigError("the stations lie on a straight line: set data.array: line") from None
    return xy[np.r_[h.vertices, h.vertices[:1]]]


def inside_polygon(x, y, ring):
    """Points (x, y) inside the closed ring [n + 1, 2] (crossing-number rule)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    inside = np.zeros(x.shape, bool)
    for (x0, y0), (x1, y1) in zip(ring[:-1], ring[1:]):
        if y0 == y1:
            continue
        crosses = (y0 > y) != (y1 > y)
        inside ^= crosses & (x < x0 + (y - y0) * (x1 - x0) / (y1 - y0))
    return inside


def _image(lo, la, v, ring, factor=5):
    """A layer given at the nodes of a regular grid, resampled bilinearly `factor` times finer, blank outside the
    ring -> grid (xarray) for grdimage."""
    import xarray as xr

    ulo, ula = np.unique(np.round(lo, 6)), np.unique(np.round(la, 6))
    V = np.full((ula.size, ulo.size), np.nan)
    V[np.searchsorted(ula, np.round(la, 6)), np.searchsorted(ulo, np.round(lo, 6))] = v
    x = np.linspace(ulo[0], ulo[-1], factor * (ulo.size - 1) + 1)
    y = np.linspace(ula[0], ula[-1], factor * (ula.size - 1) + 1)
    X, Y = np.meshgrid(x, y)
    out = RegularGridInterpolator((ula, ulo), V)(np.c_[Y.ravel(), X.ravel()]).reshape(X.shape)
    out[~inside_polygon(X, Y, ring)] = np.nan
    return xr.DataArray(out, coords=dict(lat=y, lon=x), dims=("lat", "lon"))


def panels(
    cfg,
    layers,
    labels,
    stations,
    out,
    cpt=None,
    rng=None,
    annot=None,
    label=None,
    ncol=4,
    show_stations=False,
    overlay=None,
    reverse=False,
    log=print,
):
    """Map panels with the label above each; layers [(lon, lat, value) on a regular grid, or None for no image],
    images blank outside the station hull, one colour bar; or, with rng and annot lists, one colour range [lo, hi]
    and colour bar per panel.  overlay(k, canvas, R, J) draws on panel k."""
    import pygmt
    from pygmt.params import Position

    slon = np.array([s["lon"] for s in stations.values()])
    slat = np.array([s["lat"] for s in stations.values()])
    W, E, S, N = G.region(slon, slat)
    pw = 5.0
    PH = G.mercator_height(pw, W, E, S, N)
    n = len(labels)
    ncol = min(ncol, n)
    nrow = (n + ncol - 1) // ncol
    own = isinstance(annot, (list, tuple))  # a colour bar under every panel
    gx, gy, x0 = 0.45, 2.6 if own else 1.0, 1.8
    y0 = 2.6 if cpt else 1.2
    R, J = [W, E, S, N], "M%gc" % pw
    dx, dy = G.nice_step(E - W, 3), G.nice_step(N - S, 4)
    ring = hull_ring(slon, slat) if any(lay is not None for lay in layers) else None

    def make(cv, relief):
        fig = cv.fig
        if cpt:
            cpts = [cv.cpt("v%d" % k, cpt, *r, reverse) for k, r in enumerate(rng)] if own else None
            one = None if own else cv.cpt("v", cpt, *rng, reverse)
        for k in range(n):
            col, row = k % ncol, k // ncol
            cv.at(x0 + col * (pw + gx), y0 + (nrow - 1 - row) * (PH + gy))
            if relief:
                fig.grdimage(relief["topo"], shading=relief["shade"], cmap=relief["cpt"], region=R, projection=J)
            if layers[k] is not None:
                fig.grdimage(
                    _image(*layers[k], ring),
                    cmap=cpts[k] if own else one,
                    nan_transparent=True,
                    transparency=25 if relief else None,
                    region=R,
                    projection=J,
                )
            if overlay is not None:
                overlay(k, cv, R, J)
            if show_stations:
                fig.plot(x=slon, y=slat, style="t0.13c", pen="0.35p,black", region=R, projection=J)
            with pygmt.config(**G.geo_format(dx, dy)):
                fig.basemap(
                    region=R,
                    projection=J,
                    frame=[
                        "%s%sne" % ("W" if col == 0 else "w", "S" if row == nrow - 1 else "s"),
                        "xa%gf%g" % (dx, dx / 4),
                        "ya%gf%g" % (dy, dy / 4),
                    ],
                )
            if own and layers[k] is not None:
                cv.colorbar(
                    0.8 * pw,
                    cmap=cpts[k],
                    position="x%.3fc/%.3fc+w%.2fc/0.25c+h+jTC+e" % (pw / 2, -0.75, 0.8 * pw),
                    frame=["x%s+l%s" % (annot[k], label)],
                )
            fig.text(
                position="TC",
                text=labels[k],
                font="11p,%s" % G.FONT,
                justify="BC",
                offset="0/0.15c",
                no_clip=True,
                region=R,
                projection=J,
            )
        total = ncol * (pw + gx) - gx
        km = G.scale_km(W, E, S, N)  # scale bar below the panels, at the right
        below = 2.0 if own else 1.0 if cpt else 0.6
        cv.at(x0 + total - pw, y0 - PH - below)
        with pygmt.config(MAP_SCALE_HEIGHT="0.12c"):
            fig.basemap(region=R, projection=J, frame="+n")
            fig.scalebar(
                length="%gk" % km,
                position=Position("TR", cstype="inside", offset=0),
                scale_loc=0.5 * (S + N),
                unit=True,
            )
        if cpt and not own:
            cv.at(x0, y0)
            length = min(10.0, 0.6 * total)
            cv.colorbar(
                length,
                10,
                11,
                cmap=one,
                position="x%.3fc/%.3fc+w%.2fc/0.32c+h+jTC+e" % (total / 2, -1.0, length),
                frame=["x%s+l%s" % (annot, label)],
            )

    return G.draw(cfg, make, out, log, region=(W, E, S, N))


def line_overlay(lines):
    """Overlay for panels: the section lines [(name, (lon0, lat0), (lon1, lat1))] dashed, ends labelled."""

    def draw(k, cv, R, J):
        for nm, a, b in lines:
            cv.fig.plot(x=[a[0], b[0]], y=[a[1], b[1]], pen="1.0p,black,-", region=R, projection=J)
            for font in ("10p,%s,black=2p,white" % G.BOLD, "10p,%s,black" % G.BOLD):
                cv.fig.text(x=[a[0], b[0]], y=[a[1], b[1]], text=[nm, nm + "'"], font=font, justify="CM", no_clip=True)

    return draw


def section_lines(stations, line=False):
    """Two sections through the centre of the stations along the principal directions of their distribution, from
    the first to the last station projected on each (line=False); or one section along the principal direction
    (line=True, for data.array: line) -> [(name, (lon, lat) start, (lon, lat) end)]."""
    lon = np.array([s["lon"] for s in stations.values()])
    lat = np.array([s["lat"] for s in stations.values()])
    lon0, lat0 = float(lon.mean()), float(lat.mean())
    kx, ky = geo.km_per_degree(lat0)
    x, y = (lon - lon0) * kx, (lat - lat0) * ky
    w, v = np.linalg.eigh(np.cov(np.c_[x, y].T))
    out = []
    for name, u in (("A", v[:, 1]), ("B", v[:, 0]))[: 1 if line else 2]:
        if u[0] < 0:  # west to east (a north-south line south to north)
            u = -u
        if abs(u[0]) < 1e-6 and u[1] < 0:
            u = -u
        p = x * u[0] + y * u[1]
        s0, s1 = float(p.min()), float(p.max())
        out.append(
            (name, (lon0 + s0 * u[0] / kx, lat0 + s0 * u[1] / ky), (lon0 + s1 * u[0] / kx, lat0 + s1 * u[1] / ky))
        )
    return out


def _sample(relief, lo, la):
    """Relief (m) at the points (lo, la), bilinear."""
    t = relief["topo"]
    y, x = (t.coords[d].values for d in t.dims)
    return RegularGridInterpolator((y, x), t.values, bounds_error=False)(np.c_[la, lo])


def sections(
    cfg,
    model,
    stations,
    lines,
    vr,
    out,
    zmax=None,
    cpt="seis",
    reverse=False,
    label="Vs (km/s)",
    contours=True,
    titles=None,
    log=print,
):
    """Vertical sections of model (lon, lat, depth, V [nlon, nlat, nz]; or a list of them, one per line) along lines
    (section_lines), Vs in colour with contours, the relief along the line above each when available, the stations
    within half a station spacing of the line as triangles, titles above them if given; no vertical exaggeration
    unless the section would be flatter than 1:6."""
    import pygmt
    import xarray as xr

    models = model if isinstance(model, list) else [model] * len(lines)
    fs = [RegularGridInterpolator(m[:3], m[3], bounds_error=False, fill_value=np.nan) for m in models]
    zmax = float(models[0][2][-1]) if zmax is None else float(zmax)
    titles = titles or [None] * len(lines)
    slon = np.array([s["lon"] for s in stations.values()])
    slat = np.array([s["lat"] for s in stations.values()])
    lat0 = float(np.mean(slat))
    kx, ky = geo.km_per_degree(lat0)
    spacing = float(np.median(geo.nearest_neighbour_km(slon, slat)))
    lens = [float(np.hypot((b[0] - a[0]) * kx, (b[1] - a[1]) * ky)) for _, a, b in lines]
    cm = 16.0 / max(lens)
    ve = max(1.0, float(np.ceil(max(lens) / (6 * zmax))))
    topo_h, gap = 1.3, 1.5  # gap: between the end labels and titles of one section and the annotations of the next
    cstep = geo.nice_number((vr[1] - vr[0]) / 8, "nearest")
    zstep = geo.nice_number(zmax / 4, "nearest")
    is_line = cfg["data"]["array"] == "line"
    x0 = 2.0

    def make(cv, relief):
        fig = cv.fig
        vs_cpt = cv.cpt("vs", cpt, vr[0], vr[1], reverse)
        y = 1.6
        boxes = []
        for i, ((nm, a, b), L, f, title) in enumerate(reversed(list(zip(lines, lens, fs, titles)))):
            w, hgt = L * cm, zmax * cm * ve
            s = np.linspace(0, L, SECTION_SAMPLES[0])
            z = np.linspace(0, zmax, SECTION_SAMPLES[1])
            lo, la = a[0] + s / L * (b[0] - a[0]), a[1] + s / L * (b[1] - a[1])
            S_, Z_ = np.meshgrid(s, z)
            v = f(np.c_[np.tile(lo, z.size), np.tile(la, z.size), Z_.ravel()]).reshape(Z_.shape)
            grid = xr.DataArray(v, coords=dict(z=z, s=s), dims=("z", "s"))
            R, J = [0, L, 0, zmax], "X%.3fc/-%.3fc" % (w, hgt)
            cv.at(x0, y)
            fig.grdimage(grid, cmap=vs_cpt, nan_transparent=True, region=R, projection=J)
            if contours:
                with pygmt.config(FORMAT_FLOAT_MAP="%.4g"):
                    fig.grdcontour(
                        grid,
                        levels=cstep,
                        annotation="%g+f9p,%s,gray10" % (2 * cstep, G.FONT),
                        label_placement="d6c",
                        pen="0.4p,gray25",
                        region=R,
                        projection=J,
                    )
            # stations near the line (all stations along the line when data.array is line)
            x, yy = (slon - a[0]) * kx, (slat - a[1]) * ky
            ux, uy = (b[0] - a[0]) * kx / L, (b[1] - a[1]) * ky / L
            along, across = x * ux + yy * uy, np.abs(-x * uy + yy * ux)
            on = (along >= -1e-6) & (along <= L + 1e-6)
            near = on if is_line else (across <= 0.5 * spacing) & on
            if near.any():
                fig.plot(
                    x=along[near],
                    y=np.zeros(near.sum()),
                    style="i0.25c",
                    fill="white",
                    pen="0.5p,black",
                    offset="0/0.13c",
                    no_clip=True,
                    region=R,
                    projection=J,
                )
            xl = "+lDistance along the section (km)" if i == 0 else ""
            fig.basemap(region=R, projection=J, frame=["WSen", "xaf" + xl, "ya%gf%g+lDepth (km)" % (zstep, zstep / 2)])
            top = y + hgt
            if relief:
                el = _sample(relief, lo, la)
                d = max(10.0, float(np.nanmax(el) - np.nanmin(el)))
                zl, zh = np.floor(np.nanmin(el) - 0.15 * d - 1), np.ceil(np.nanmax(el) + 0.15 * d + 1)
                Rt, Jt = [0, L, zl, zh], "X%.3fc/%.3fc" % (w, topo_h)
                cv.at(x0, top + TOPO_GAP)
                fig.plot(x=np.r_[s, L, 0], y=np.r_[el, zl, zl], fill="gray85", region=Rt, projection=Jt)
                fig.plot(x=s, y=el, pen="0.8p,gray30", region=Rt, projection=Jt)
                fig.basemap(region=Rt, projection=Jt, frame=["Wsen", "xf", "yaf+lm"])
                top += topo_h + TOPO_GAP
            # end labels above the station symbols (or above the relief), the title above them
            cv.at(x0, top)
            lift = 0.15 if relief else 0.45
            fig.text(
                x=[0, L],
                y=[0, 0],
                text=[nm, nm + "'"],
                font="13p,%s" % G.BOLD,
                justify="BC",
                offset="0/%.2fc" % lift,
                no_clip=True,
                region=[0, L, 0, 1],
                projection="X%.3fc/1c" % w,
            )
            top += lift + 0.5
            if title:
                cv.at(x0, top)
                fig.text(
                    x=L / 2,
                    y=0,
                    text=title,
                    font="14p,%s" % G.BOLD,
                    justify="BC",
                    offset="0/0.1c",
                    no_clip=True,
                    region=[0, L, 0, 1],
                    projection="X%.3fc/1c" % w,
                )
                top += 0.65
            boxes.append((y, w))
            y = top + gap
        bottom, upper = boxes[0][0], y - gap
        length = min(6.0, 0.8 * (upper - bottom))
        cv.at(x0, 0)
        cv.colorbar(
            length,
            10,
            11,
            cmap=vs_cpt,
            position="x%.3fc/%.3fc+w%.2fc/0.35c+jML+e"
            % (max(w for _, w in boxes) + 0.5, 0.5 * (bottom + upper), length),
            frame=["xa%gf%g+l%s" % (2 * cstep, cstep, label)],
        )
        if ve > 1:
            cv.at(x0, 0.3)
            fig.text(
                position="BR",
                text="V.E. %g:1" % ve,
                font="10p,%s" % G.FONT,
                justify="BR",
                no_clip=True,
                region=[0, 1, 0, 1],
                projection="X%gc/1c" % boxes[0][1],
            )

    return G.draw(cfg, make, out, log, region=G.region(slon, slat))


def colorbar_ticks(lo, hi):
    a = geo.nice_number((hi - lo) / 4, "nearest")
    return "a%gf%g" % (a, a / 5)
