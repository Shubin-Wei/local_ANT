"""GMT through PyGMT for the map figures: theme, relief, placing panels, saving.

Relief (plots.relief): auto uses GMT's remote @earth_relief_03s (downloaded and cached by GMT; needs internet), a file
name uses that grid, null draws no relief.  When the relief cannot be had the map is drawn without it and the log
says so.
"""

import functools
import math
import os
import tempfile

import numpy as np

FONT = "Times-Roman"  # the serif type of the other figures (matplotlib STIX), as journals print figures
BOLD = "Times-Bold"
THEME = dict(
    FONT_ANNOT_PRIMARY="9p,%s" % FONT,
    FONT_LABEL="10p,%s" % FONT,
    FONT_TITLE="11p,%s" % FONT,
    MAP_FRAME_TYPE="plain",
    MAP_FRAME_PEN="0.5p",
    MAP_TICK_LENGTH_PRIMARY="0.07c",
    MAP_ANNOT_OFFSET_PRIMARY="0.06c",
    PS_LINE_JOIN="round",
)
CHECK_CPT = "polar"  # blue - white - red; reversed (reverse=True) for perturbations: red slow, blue fast


@functools.lru_cache(maxsize=None)
def available():
    """'PyGMT x, GMT y' or None when PyGMT (or the GMT library it needs) is missing."""
    try:
        import pygmt

        with pygmt.clib.Session() as lib:
            return "PyGMT %s, GMT %s" % (pygmt.__version__, lib.info["version"])
    except Exception:
        return None


def gmt_version():
    v = (available() or "GMT 0.0").split("GMT ")[-1]
    return tuple(int(x) for x in v.split(".")[:2])


def colorbar_fonts(length_cm, annot=9, label=10):
    """(GMT settings, extra colorbar options) for annotations and label of these sizes (points).  In modern mode GMT
    6.5 and 6.6 scale a colour bar's fonts by sqrt(length / 15 cm); the remedy the GMT developers give is to set the
    sizes divided by that factor, and GMT 6.7 adds -H, which turns the scaling off (GMT forum, "Multiple colorbars
    changes the annotation fontsize", 2024-2026)."""
    v = gmt_version()
    k = math.sqrt(length_cm / 15.0) if (6, 5) <= v < (6, 7) else 1.0
    fonts = dict(FONT_ANNOT_PRIMARY="%.3gp,%s" % (annot / k, FONT), FONT_LABEL="%.3gp,%s" % (label / k, FONT))
    return fonts, ({"H": True} if v >= (6, 7) else {})


class Canvas:
    """A PyGMT figure whose plot origin is moved to absolute positions (cm from the first origin)."""

    def __init__(self, tmp):
        import pygmt

        self.fig = pygmt.Figure()
        self.x = self.y = 0.0
        self.tmp = tmp

    def cpt(self, name, cmap, lo, hi, reverse=False):
        """A continuous colour table over [lo, hi] -> its file (in the figure's temporary folder)."""
        import pygmt

        path = os.path.join(self.tmp, name + ".cpt")
        if hi <= lo:  # one value everywhere (a uniform model): a range of 1 % around it
            w = 0.005 * max(abs(lo), 1e-6)
            lo, hi = lo - w, hi + w
        pygmt.makecpt(cmap=cmap, series=[lo, hi], reverse=reverse, background=True, output=path)
        return path

    def at(self, x, y):
        if (x, y) != (self.x, self.y):
            self.fig.shift_origin(xshift="%.4fc" % (x - self.x), yshift="%.4fc" % (y - self.y))
            self.x, self.y = x, y
        return self.fig

    def colorbar(self, length_cm, annot=9, label=10, **kw):
        import pygmt

        fonts, extra = colorbar_fonts(length_cm, annot, label)
        with pygmt.config(**fonts):
            self.fig.colorbar(**kw, **extra)


RELIEF_SAMPLES = 1000  # nodes across the relief of a map, at least (resampled for display)


def relief_source(setting):
    if setting in (None, False, "none", "null"):
        return None
    return (os.environ.get("LANT_RELIEF") or "@earth_relief_03s") if setting == "auto" else str(setting)


def relief(canvas, src, region, palette="pale"):
    """dict(topo, shade, cpt) of the relief cut to region (a little wider): when it has fewer than RELIEF_SAMPLES nodes
    across, smoothed (Gaussian, 5 nodes wide) and resampled (bicubic) to that, so that it shows no blocks; its hill
    shading and a grey colour table, pale under
    model maps (palette "pale"), darker under the station map ("gray")."""
    import pygmt

    W, E, S, N = region
    pad = 0.01
    topo = pygmt.grdcut(grid=src, region=[W - pad, E + pad, S - pad, N + pad])
    x = topo[topo.dims[-1]].values
    step = abs(float(x[1] - x[0]))
    if x.size < RELIEF_SAMPLES:  # zoomed in: the 1-arc-second steps and stripes of the DEM would show in the shading
        topo = pygmt.grdfilter(grid=topo, filter="g%.10g" % (5 * step * 111.195), distance="geo_flatearth1")  # km
        topo = pygmt.grdsample(grid=topo, spacing=step / math.ceil(RELIEF_SAMPLES / x.size))
    shade = pygmt.grdgradient(grid=topo, azimuth=315, normalize="t0.4")
    a, b = float(topo.min()), float(topo.max())
    b = b if b > a else a + 1
    if palette == "pale":
        cpt = canvas.cpt("relief", "gray", a - 2.5 * (b - a) - 1, b + 0.3 * (b - a) + 1)
    else:
        cpt = canvas.cpt("relief", "gray", a - 0.8 * (b - a), b + 0.15 * (b - a))
    return dict(topo=topo, shade=shade, cpt=cpt)


def draw(cfg, make, out, log=print, region=None, palette="pale"):
    """make(canvas, relief or None) draws the figure, with the relief of region (W, E, S, N) if possible, else without
    it (and said so) -> out.png."""
    import pygmt

    if not available():
        raise RuntimeError("PyGMT is not installed (conda install -c conda-forge pygmt): map not drawn")
    src = relief_source(cfg["plots"]["relief"]) if region else None
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    for attempt in [src, None] if src else [None]:
        with tempfile.TemporaryDirectory(prefix="lant_gmt_") as tmp:
            canvas = Canvas(tmp)
            try:
                with pygmt.config(**THEME):
                    make(canvas, attempt and relief(canvas, attempt, region, palette))
                    canvas.fig.savefig(out + ".png", dpi=int(cfg["plots"]["dpi"]), crop="+m0.1c")  # margin: descenders
                return out + ".png"
            except pygmt.exceptions.GMTError as exc:
                if attempt is None:
                    raise
                lines = [ln for ln in str(exc).splitlines() if ln.strip()] or ["?"]
                why = next((ln for ln in lines if "ERROR" in ln), lines[-1]).strip()
                log("  relief %s not available (%s): %s drawn without relief" % (attempt, why, os.path.basename(out)))


def region(lon, lat, pad=0.1, min_pad=0.005, min_aspect=0.4):
    """Map region around the points, the shorter side widened to min_aspect of the longer (a line is not a strip)."""
    W, E, S, N = min(lon), max(lon), min(lat), max(lat)
    px, py = max((E - W) * pad, min_pad), max((N - S) * pad, min_pad)
    W, E, S, N = W - px, E + px, S - py, N + py
    kx = np.cos(np.radians(0.5 * (S + N)))
    wx, wy = (E - W) * kx, N - S
    if wx < min_aspect * wy:
        d = 0.5 * (min_aspect * wy - wx) / kx
        W, E = W - d, E + d
    elif wy < min_aspect * wx:
        d = 0.5 * (min_aspect * wx - wy)
        S, N = S - d, N + d
    return W, E, S, N


def mercator_height(width, W, E, S, N):
    ys = lambda la: np.log(np.tan(np.pi / 4 + np.radians(la) / 2))
    return width * (ys(N) - ys(S)) / np.radians(E - W)


def nice_step(span, n=4):
    raw = span / n
    p = 10 ** np.floor(np.log10(raw))
    for m in (1, 2, 2.5, 5, 10):
        if m * p >= raw:
            return m * p
    return 10 * p


def scale_km(W, E, S, N):
    """Length of the scale bar: about a fifth of the map width, on 1-2-5 x 10^k km (any size of array)."""
    from ..geo import nice_number

    width_km = (E - W) * 111.195 * np.cos(np.radians(0.5 * (S + N)))
    return nice_number(width_km / 5, "down", (1.0, 2.0, 5.0))


def geo_format(*steps):
    """GMT settings for decimal-degree annotations with as many decimals as the steps need."""
    nd = max([2] + [len(("%.6f" % s).rstrip("0").split(".")[1]) for s in steps])
    return dict(FORMAT_GEO_MAP="DF", FORMAT_FLOAT_OUT="%%.%df" % nd, FORMAT_FLOAT_MAP="%%.%df" % nd)
