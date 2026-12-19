"""The configuration file: defaults, loading and checks.

The defaults are the values in config_template.yaml, which is also the documented list of every setting: a key that
is not in the template is an error (a typing mistake cannot silently fall back to a default).  Relative paths are
taken relative to the configuration file.  Each step checks only the keys it uses (`require`), so a configuration
can be filled in step by step.
"""

import copy
import datetime
import difflib
import math
import os

import numpy as np
import yaml

TEMPLATE = os.path.join(os.path.dirname(__file__), "config_template.yaml")
PATH_KEYS = [
    ("output_dir",),
    ("data", "raw_dir"),
    ("data", "station_file"),
    ("data", "response"),
    ("disp", "reference_file"),
    ("inv", "start_model_file"),
]


class ConfigError(ValueError):
    pass


# keys that hold a number when given (their template value is null); every key whose template value is a number
# must hold one as well, and the elements of these lists are numbers
NUMBERS = [
    "clean.fs_hz", "cc.fmin_hz", "cc.fmax_hz", "cc.maxlag_s", "cc.segment_s", "cc.max_distance_km", "disp.fmin_hz",
    "disp.fmax_hz", "disp.fj_max_distance_km", "disp.max_jackknife_rel", "inv.grid_km", "inv.vs_min_kms",
    "inv.vs_max_kms", "inv.vp_vs_ratio",
]  # fmt: skip
NUMBER_LISTS = [
    "data.velocity_range_kms", "cc.notch_hz", "disp.fj_band_hz", "disp.fj_points", "inv.band_hz", "inv.depths_km",
    "plots.vs_range_kms", "plots.slice_depths_km",
]  # fmt: skip


class _UniqueKeys(yaml.SafeLoader):
    """yaml.safe_load that stops on a key given twice in one mapping (YAML would keep the last one silently)."""


def _mapping(loader, node, deep=False):
    seen = set()
    for k, _ in node.value:
        key = loader.construct_object(k, deep=deep)
        if key in seen:
            raise ConfigError("key '%s' is given twice (line %d)" % (key, k.start_mark.line + 1))
        seen.add(key)
    return loader.construct_mapping(node, deep)


_UniqueKeys.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _mapping)


def _is_number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def _check_numbers(cfg):
    """The numeric settings are finite numbers (not text, not .nan or .inf), whole numbers where the template has one
    (a sub-stack length of 2.9 h would be taken as 2), and the lists of NUMBER_LISTS lists of them."""
    tpl = defaults()
    keys = set(NUMBERS)
    for sec, values in tpl.items():
        if isinstance(values, dict):
            keys |= {"%s.%s" % (sec, k) for k, v in values.items() if _is_number(v)}
    keys |= {k for k, v in tpl.items() if _is_number(v)}
    # null only where the template has null (lant derives the value); a number of the template has to stay one
    bad = [k for k in sorted(keys) if not _is_number(get(cfg, k)) and (get(cfg, k) is not None or k not in NUMBERS)]

    def flat(v):
        return [x for e in v for x in flat(e)] if isinstance(v, (list, tuple)) else [v]

    lists = [k for k in NUMBER_LISTS if get(cfg, k) is not None]
    bad += [k for k in lists if not isinstance(get(cfg, k), (list, tuple))]
    bad += [k for k in lists if not all(_is_number(x) for x in flat(get(cfg, k)))]
    if bad:
        raise ConfigError("%s must be finite numbers (a list where the template has one)" % ", ".join(bad))
    whole = [k for k in sorted(keys) if type(get(tpl, k)) is int and not float(get(cfg, k)).is_integer()]
    if whole:
        raise ConfigError("%s must be whole numbers" % ", ".join(whole))


def _check_dates(cfg):
    """data.start_date, end_date: YYYY-MM-DD (YAML reads it as a date; text in quotes is converted), the first not
    after the last.  lant cc compares the dates with the names of the cleaned days."""
    d = cfg["data"]
    for k in ("start_date", "end_date"):
        v = d[k]
        if isinstance(v, str) and len(v) == 10:
            try:
                v = datetime.date.fromisoformat(v)
            except ValueError:
                pass
        if v is not None and not (isinstance(v, datetime.date) and not isinstance(v, datetime.datetime)):
            raise ConfigError("data.%s must be a day YYYY-MM-DD (or null): %r" % (k, d[k]))
        d[k] = v
    if None not in (d["start_date"], d["end_date"]) and d["start_date"] > d["end_date"]:
        raise ConfigError("data.start_date is after data.end_date")


def template_text():
    with open(TEMPLATE) as fh:
        return fh.read()


def defaults():
    return yaml.safe_load(template_text())


def _merge(base, over, where=""):
    if not isinstance(over, dict):
        raise ConfigError("'%s' must be a mapping (key: value)" % (where.rstrip(".") or "the file"))
    for k, v in over.items():
        if k not in base:
            close = difflib.get_close_matches(str(k), [str(b) for b in base], n=1, cutoff=0.7)
            raise ConfigError(
                "unknown key '%s%s'%s (the template lant/config_template.yaml lists every key)"
                % (where, k, "; did you mean '%s'?" % close[0] if close else "")
            )
        if isinstance(base[k], dict):
            _merge(base[k], v, where + k + ".")
        else:
            base[k] = v
    return base


def get(cfg, key):
    """cfg value of a dotted key such as 'clean.fs_hz'."""
    v = cfg
    for part in key.split("."):
        v = v[part]
    return v


def load(path):
    """Configuration file -> dict (defaults filled in, paths absolute)."""
    if not os.path.exists(path):
        raise ConfigError("configuration file %s not found (write one with `lant init`)" % path)
    with open(path) as fh:
        try:
            user = yaml.load(fh, Loader=_UniqueKeys) or {}
        except yaml.YAMLError as exc:
            raise ConfigError("%s is not valid YAML: %s" % (path, exc)) from exc
    cfg = _merge(defaults(), user)
    base = os.path.dirname(os.path.abspath(path))
    if cfg["plots"]["relief"] is not None and not isinstance(cfg["plots"]["relief"], str):
        raise ConfigError("plots.relief must be auto, a grid file or null")
    paths = PATH_KEYS + ([("plots", "relief")] if cfg["plots"]["relief"] != "auto" else [])  # auto: GMT's own
    for key in paths:
        d = cfg
        for part in key[:-1]:
            d = d[part]
        if d[key[-1]] == "":
            raise ConfigError("%s is empty: give a path, or null" % ".".join(key))
        if d[key[-1]] is not None:
            d[key[-1]] = os.path.normpath(os.path.join(base, os.path.expanduser(str(d[key[-1]]))))
    _check_numbers(cfg)
    _check_dates(cfg)
    ex = cfg["data"]["exclude_stations"]
    if not isinstance(ex, list) or not all(isinstance(n, str) for n in ex):
        raise ConfigError(  # a bare string would be taken letter by letter, 001 read by YAML as the number 1
            'data.exclude_stations must be a list of station names in quotes, e.g. ["XX.A01", "XX.A02"]'
        )
    cfg["_file"] = os.path.abspath(path)
    return cfg


def require(cfg, *keys):
    """Stop with one message listing every required key that is still empty."""
    missing = [k for k in keys if get(cfg, k) is None]
    if missing:
        raise ConfigError(
            "%s: fill in %s (the comments in the file say what each one is; `lant init` suggests values)"
            % (cfg.get("_file", "configuration"), ", ".join(missing))
        )


def _check_band(cfg):
    f0, f1 = float(cfg["cc"]["fmin_hz"]), float(cfg["cc"]["fmax_hz"])
    if not 0 < f0 < f1:
        raise ConfigError("cc.fmin_hz must be positive and below cc.fmax_hz")
    return f0, f1


def check_fs(fs, fmax, where="clean.fs_hz"):
    if fmax > 0.4 * fs:
        raise ConfigError(
            "cc.fmax_hz %g Hz is above 0.4 x %s = %g Hz: the anti-alias low-pass (0.8 x Nyquist) cuts it"
            % (fmax, where, 0.4 * fs)
        )


def _check_array(cfg):
    if cfg["data"]["array"] not in ("areal", "line"):
        raise ConfigError("data.array must be areal or line")


def check_samples(cfg, fs):
    """The correlation settings at the sampling rate fs of the cleaned days: a lag of at least one sample, and at
    least three frequencies of a segment's spectrum inside the band (the cosine edges of the band are zero at its first
    and last frequency: with two, every correlation would be zero)."""
    c = cfg["cc"]
    n = int(round(float(c["segment_s"]) * fs))
    lag = int(round(float(c["maxlag_s"]) * fs))
    if lag < 1:
        raise ConfigError("cc.maxlag_s %g s is shorter than one sample at %g Hz" % (float(c["maxlag_s"]), fs))
    if n <= 2 * lag:
        raise ConfigError(
            "at %g Hz cc.segment_s rounds to %d samples and cc.maxlag_s to %d: the circular correlation needs "
            "at least %d samples for distinct lags. Increase cc.segment_s or reduce cc.maxlag_s"
            % (fs, n, lag, 2 * lag + 1)
        )
    f = np.arange(n // 2 + 1) * fs / n
    nband = int(np.count_nonzero((f >= float(c["fmin_hz"])) & (f <= float(c["fmax_hz"]))))
    if nband < 3:
        raise ConfigError(
            "cc.fmin_hz-cc.fmax_hz holds %d frequencies of a %g s segment (steps of %.3g Hz): widen the band or "
            "lengthen cc.segment_s" % (nband, float(c["segment_s"]), fs / n)
        )


def check_clean(cfg):
    """Settings of lant clean; the correlation band is needed only to remove responses (the pre-filter)."""
    require(cfg, "output_dir", "data.raw_dir", "data.station_file", "clean.fs_hz")
    _check_array(cfg)
    if float(cfg["clean"]["fs_hz"]) <= 0:
        raise ConfigError("clean.fs_hz must be positive")
    if cfg["data"]["response"]:
        require(cfg, "cc.fmin_hz", "cc.fmax_hz")
        check_fs(float(cfg["clean"]["fs_hz"]), _check_band(cfg)[1])


def check_cc(cfg):
    """Consistency of the correlation settings, with the reason of each rule (the sampling rate is that of the
    cleaned days, checked by lant cc)."""
    require(cfg, "output_dir", "cc.fmin_hz", "cc.fmax_hz", "cc.maxlag_s", "cc.segment_s", "data.velocity_range_kms")
    check_velocity_range(cfg)  # the correlation figures draw the arrivals of these velocities
    c = cfg["cc"]
    f0, _ = _check_band(cfg)
    lag, seg = float(c["maxlag_s"]), float(c["segment_s"])
    if lag <= 0:
        raise ConfigError("cc.maxlag_s must be positive")
    if seg <= 2 * lag:
        raise ConfigError(
            "cc.segment_s %g s is not longer than 2 x cc.maxlag_s: the correlation of a segment computed with the FFT "
            "is circular and its lags would wrap around (at 2 x, the lags -maxlag and +maxlag are one sample)" % seg
        )
    if seg * f0 < 2:
        raise ConfigError("cc.segment_s %g s holds fewer than 2 periods of cc.fmin_hz" % seg)
    if not 0 <= float(c["overlap"]) < 1:
        raise ConfigError("cc.overlap must be in [0, 1)")
    if int(c["substack_hours"]) < 1 or 24 % int(c["substack_hours"]):
        raise ConfigError("cc.substack_hours must divide 24 (1, 2, 3, 4, 6, 8, 12 or 24)")
    if float(c["max_over_std"]) < 0:
        raise ConfigError("cc.max_over_std must be >= 0 (0: no segment left out for its amplitude)")
    if c["stack_method"] not in ("robust", "linear"):
        raise ConfigError("cc.stack_method must be robust or linear")
    if c["max_distance_km"] is not None and float(c["max_distance_km"]) <= 0:
        raise ConfigError("cc.max_distance_km must be positive (or null: all pairs)")
    nh = c["notch_hz"]
    if nh is not None:
        if not (isinstance(nh, (list, tuple)) and all(isinstance(q, (list, tuple)) and len(q) == 2 for q in nh)):
            raise ConfigError("cc.notch_hz must be null or a list of [f_Hz, half_width_Hz] pairs")
        if not all(float(fc) > 0 and float(hw) > 0 for fc, hw in nh):
            raise ConfigError("cc.notch_hz: frequencies and half-widths must be positive")


def check_velocity_range(cfg):
    v = cfg["data"]["velocity_range_kms"]
    if not (isinstance(v, (list, tuple)) and len(v) == 2 and 0 < float(v[0]) < float(v[1])):
        raise ConfigError("data.velocity_range_kms must be [slowest, fastest] in km/s")


def check_vp_vs(cfg):
    r = cfg["inv"]["vp_vs_ratio"]
    if r is not None and not float(r) >= math.sqrt(2):
        raise ConfigError("inv.vp_vs_ratio must be at least 1.414 (a Poisson ratio >= 0), or null: Brocher (2005)")


def check_disp(cfg):
    require(cfg, "output_dir", "data.velocity_range_kms")
    check_velocity_range(cfg)
    d = cfg["disp"]
    if d["reference"] not in ("fj", "model", "file"):
        raise ConfigError("disp.reference must be fj, model or file")
    if d["fj_method"] not in ("mfj", "fj"):
        raise ConfigError("disp.fj_method must be mfj or fj")
    if d["alpha_mode"] not in ("wavelength", "distance"):
        raise ConfigError("disp.alpha_mode must be wavelength or distance")
    if not isinstance(d["phase_match_isolate"], bool):
        raise ConfigError("disp.phase_match_isolate must be true or false")
    if d["branch"] not in ("symmetric", "stronger"):
        raise ConfigError("disp.branch must be symmetric or stronger")
    if d["reference"] != "fj" and not d["reference_file"]:
        raise ConfigError("disp.reference = %s needs disp.reference_file" % d["reference"])
    if d["reference"] != "fj" and not os.path.isfile(d["reference_file"]):
        raise ConfigError("disp.reference_file not found: %s" % d["reference_file"])
    out = os.path.realpath(cfg["output_dir"]) + os.sep
    if d["reference"] != "fj" and os.path.realpath(d["reference_file"]).startswith(out):
        raise ConfigError(
            "disp.reference_file is inside output_dir, where later runs rewrite it (lant inv: vs_model.csv): "
            "use a copy beside the configuration"
        )
    if d["reference"] == "model":  # the phase velocities of the reference model
        check_vp_vs(cfg)
    if d["fj_smoothness"] < 0:
        raise ConfigError("disp.fj_smoothness must be non-negative")
    band = d["fj_band_hz"]
    if band is not None and not (
        isinstance(band, (list, tuple))
        and len(band) == 2
        and all(_is_number(f) for f in band)
        and 0 < band[0] < band[1]
    ):
        raise ConfigError("disp.fj_band_hz must be [lowest, highest] frequency in Hz (or null)")
    p = d["fj_points"]
    if p is not None and not (
        isinstance(p, (list, tuple)) and p and all(isinstance(q, (list, tuple)) and len(q) == 2 for q in p)
    ):
        raise ConfigError("disp.fj_points must be a list of [frequency_Hz, c_kms] pairs, e.g. [[1.0, 2.5], [4.0, 1.4]]")
    if p is not None and not all(float(f) > 0 and float(v) > 0 for f, v in p):
        raise ConfigError("disp.fj_points: frequencies and velocities must be positive")
    if not 0 < float(d["reference_error"]) <= 0.5:
        raise ConfigError("disp.reference_error must be in (0, 0.5]")
    if not 0 < float(d["group_window"]) < 1:
        raise ConfigError("disp.group_window must be in (0, 1)")
    if d["fj_max_distance_km"] is not None and float(d["fj_max_distance_km"]) <= 0:
        raise ConfigError("disp.fj_max_distance_km must be positive (or null: all pairs)")
    if float(d["min_wavelengths"]) <= 0 or float(d["group_min_wavelengths"]) <= 0:
        raise ConfigError("disp.min_wavelengths and disp.group_min_wavelengths must be positive")
    if int(d["min_points"]) < 2:
        raise ConfigError("disp.min_points must be >= 2")


def check_inv(cfg):
    require(cfg, "output_dir")
    _check_array(cfg)
    v = cfg["inv"]
    if v["data"] not in ("phase", "group", "both"):
        raise ConfigError("inv.data must be phase, group or both")
    if int(v["iterations"]) < 1:
        raise ConfigError("inv.iterations must be at least 1")
    if float(v["weight"]) < 0 or float(v["damping"]) < 0:
        raise ConfigError("inv.weight and inv.damping must be >= 0 (0: no smoothing / no damping)")
    if float(v["outlier_mad"]) <= 0:
        raise ConfigError("inv.outlier_mad must be positive")
    b = v["band_hz"]
    if b is not None and not (isinstance(b, (list, tuple)) and len(b) == 2 and 0 < float(b[0]) < float(b[1])):
        raise ConfigError("inv.band_hz must be [lowest, highest] frequency in Hz (or null: all measurements)")
    if v["grid_km"] is not None and float(v["grid_km"]) <= 0:
        raise ConfigError("inv.grid_km must be positive (or null: from the wavelengths)")
    z = v["depths_km"]
    if z is not None and not (len(z) >= 2 and float(z[0]) == 0 and all(b > a for a, b in zip(z[:-1], z[1:]))):
        raise ConfigError("inv.depths_km must start at 0 and increase (or null: from the wavelengths)")
    lo, hi = v["vs_min_kms"], v["vs_max_kms"]
    if any(v is not None and float(v) <= 0 for v in (lo, hi)) or (None not in (lo, hi) and float(hi) <= float(lo)):
        raise ConfigError("inv.vs_min_kms must be positive and below inv.vs_max_kms")
    check_vp_vs(cfg)
    if not isinstance(cfg["plots"]["sections"], bool):
        raise ConfigError("plots.sections must be true or false")


def check_checker(cfg, size, flip=None):
    """The resolution test: the inversion's settings, the cell size, the pattern's amplitude and noise."""
    check_inv(cfg)
    if not size > 0:
        raise ConfigError("lant checker --size must be a positive cell size in km")
    if flip is not None and not flip > 0:
        raise ConfigError("lant checker --flip-depth must be a positive depth in km")
    k = cfg["checker"]
    if not 0 < float(k["amplitude"]) < 1:
        raise ConfigError("checker.amplitude must be a fraction of the starting model in (0, 1), e.g. 0.1")
    if k["noise"] != "auto" and float(k["noise"]) < 0:
        raise ConfigError("checker.noise must be auto or a standard deviation in s (>= 0)")


def snapshot(cfg, sections):
    """The parts of the configuration a step used (for its params.yaml)."""
    out = {}
    for s in sections:
        out[s] = copy.deepcopy(cfg[s])
    return out
