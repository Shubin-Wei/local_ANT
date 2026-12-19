"""Every step's folder, OUTPUT/<n_step>:

figures/      its figures
params.yaml   the settings it used (the sections of the configuration), the values it derived, each with the
              rule that gave it, the fixed constants of its methods with their basis, and its status (running,
              finished or stopped) with the times it started and finished, when each earlier step finished (the
              results it used) and the versions of Python and the packages; a later step uses its results only when
              it finished, after the steps before it, with the settings of the present configuration
log.txt       everything it printed (standard output and errors), with the time, and its key numbers at the end;
              when it stops on an error, the full traceback
data/         its results, the input of the next steps (listed in each step's module)
"""

import datetime
import hashlib
import os
import sys
import time
import traceback

import yaml

from . import __version__


class _Tee:
    """A stream that also writes into the log; everything else (encoding, isatty, fileno ...) is the stream's."""

    def __init__(self, stream, fh):
        self.stream, self.fh = stream, fh

    def __getattr__(self, name):
        return getattr(self.stream, name)

    def write(self, text):
        self.stream.write(text)
        if not self.fh.closed:
            self.fh.write(text)
        return len(text)

    def flush(self):
        self.stream.flush()
        if not self.fh.closed:
            self.fh.flush()


def data_dir(cfg, folder, *parts):
    """A result of the step folder (e.g. "2_cc"): OUTPUT/folder/data/parts."""
    return os.path.join(cfg["output_dir"], folder, "data", *parts)


STEPS = {"1_clean": "clean", "2_cc": "cc", "3_disp": "disp", "4_inv": "inv"}  # folder: command, in order
INPUTS = {  # the settings each step's results depend on: a change makes them out of date
    "1_clean": {
        "data": [
            "raw_dir",
            "station_file",
            "channel",
            "response",
        ],  # the day and station selection may narrow: _widened
        "clean": None,  # None: the whole section
    },
    "2_cc": {"data": ["response", "start_date", "end_date", "exclude_stations"], "cc": None},
    "3_disp": {"data": ["velocity_range_kms"], "disp": None},
    "4_inv": {"data": ["array"], "inv": None},
}


def step_inputs(cfg, folder):
    """INPUTS[folder]; lant disp with a model reference also depends on inv.vp_vs_ratio (the reference's phase
    velocities)."""
    out = dict(INPUTS.get(folder, {}))
    if folder == "3_disp" and cfg["disp"]["reference"] == "model":
        out["inv"] = ["vp_vs_ratio"]
    return out


class StepError(RuntimeError):
    pass


def files_sha1(files):
    h = hashlib.sha1()
    for f in files:
        h.update(f.encode())
        with open(f, "rb") as fh:
            h.update(hashlib.sha1(fh.read()).digest())
    return h.hexdigest()


def input_files(cfg, folder="1_clean"):
    """SHA-1 of the files a step reads besides the configuration: edited in place under the same name, they make its
    results out of date.  lant clean: the station table and the response files (its station coordinates are used by
    the later steps); lant disp: a model or curve reference."""
    from .records import response_files

    d = cfg["data"]
    out = {}
    if folder == "3_disp" and cfg["disp"]["reference"] != "fj":
        out["disp.reference_file"] = files_sha1([cfg["disp"]["reference_file"]])
    if folder != "1_clean":
        return out
    if d["station_file"]:  # (the later steps do not need the settings of lant clean)
        out["data.station_file"] = files_sha1([d["station_file"]])
    if d["response"]:
        out["data.response"] = files_sha1(response_files(d["response"]))
    return out


def _widened(cleaned, now):
    """The data.* selection keys by which the present one (now) takes days or stations that lant clean (cleaned) left
    out; a narrower selection needs no new cleaning."""
    out = []
    if cleaned.get("start_date") is not None and (
        now["start_date"] is None or now["start_date"] < cleaned["start_date"]
    ):
        out.append("data.start_date")
    if cleaned.get("end_date") is not None and (now["end_date"] is None or now["end_date"] > cleaned["end_date"]):
        out.append("data.end_date")
    if not set(cleaned.get("exclude_stations") or []) <= set(now["exclude_stations"]):
        out.append("data.exclude_stations")
    return out


def _now():
    return datetime.datetime.now().isoformat(timespec="milliseconds")


def _environment():
    """Python, the packages the results depend on, and the machine."""
    import importlib
    import platform

    out = {"python": platform.python_version(), "platform": platform.platform()}
    for name in ("numpy", "scipy", "numba", "h5py", "obspy"):
        out[name] = importlib.import_module(name).__version__
    return out


def _finished(cfg, folder):
    """When the step in folder finished (its params.yaml), or why there is no such time."""
    path = os.path.join(cfg["output_dir"], folder, "params.yaml")
    if not os.path.exists(path):
        return "not run"
    with open(path) as fh:
        rec = yaml.safe_load(fh)
    return rec.get("finished") if rec.get("status") == "finished" else rec.get("status", "unknown")


class Step:
    """One step's folder, log, parameters and summary:

    with Step(cfg, "1_clean", ["data", "clean"]) as s:
        s.dir, s.fig(name), s.derive(key, value, rule), s.constant(key, value, basis), s.say(text), s.number(key, value)
    """

    def __init__(self, cfg, folder, sections):
        self.cfg = cfg
        self.dir = os.path.join(cfg["output_dir"], folder)
        self.figures = os.path.join(self.dir, "figures")
        self.data = os.path.join(self.dir, "data")
        self.sections = sections
        self.derived = {}
        self.constants = {}
        self.numbers = {}
        self.status, self.started, self.finished = "running", _now(), None
        self.environment = _environment()
        before = list(STEPS)[: list(STEPS).index(folder)] if folder in STEPS else list(STEPS)  # 5_checker: all
        self.upstream = {f: _finished(cfg, f) for f in before}
        self.folder = folder
        self.files = input_files(cfg, folder)

    def __enter__(self):
        os.makedirs(self.figures, exist_ok=True)
        os.makedirs(self.data, exist_ok=True)
        for name in os.listdir(self.figures):  # the figures of an earlier run of this step
            if name.endswith((".png", ".pdf")):
                os.remove(os.path.join(self.figures, name))
        self._log = open(os.path.join(self.dir, "log.txt"), "a")
        if self._log.tell():  # the runs before this one stay above a dividing line
            self._log.write("\n%s\n" % ("=" * 116))
        self._out, self._err = sys.stdout, sys.stderr
        sys.stdout, sys.stderr = _Tee(sys.stdout, self._log), _Tee(sys.stderr, self._log)
        self.t0 = time.time()
        self.say(
            "lant %s %s, %s  (configuration %s)"
            % (__version__, os.path.basename(self.dir), datetime.date.today().isoformat(), self.cfg["_file"])
        )
        self._write_params()
        return self

    def __exit__(self, kind, value, tb):
        dt = time.time() - self.t0
        self.status, self.finished = ("finished" if kind is None else "stopped"), _now()
        self._write_params()
        if kind is None:
            self.numbers["run time (s)"] = round(dt, 1)
            print("summary\n" + summary_text(self.numbers), end="", flush=True)
            self.say("done in %.0f s; figures in %s" % (dt, self.figures))
        else:
            self.say("STOPPED after %.0f s: %s" % (dt, value or "interrupted"))
            self._log.write("".join(traceback.format_exception(kind, value, tb)))
            value.lant_log = os.path.join(self.dir, "log.txt")  # where the command line points for the details
        sys.stdout, sys.stderr = self._out, self._err
        self._log.close()
        return False

    def say(self, text):
        stamp = datetime.datetime.now().strftime("%H:%M:%S")
        print("[%s] %s" % (stamp, text), flush=True)

    def fig(self, name):
        return os.path.join(self.figures, name)

    def path(self, *parts):
        """A result file of this step: in its data/ folder."""
        return os.path.join(self.data, *parts)

    def derive(self, key, value, rule):
        """A value the step computed from the data: kept in params.yaml with its rule, and printed."""
        self.derived[key] = dict(value=value, rule=rule)
        self.say("%s = %s   (%s)" % (key, value, rule))
        self._write_params()
        return value

    def constant(self, key, value, basis):
        """A fixed constant of the method (not a setting): kept in params.yaml with its basis."""
        self.constants[key] = dict(value=value, basis=basis)
        self._write_params()

    def number(self, key, value):
        self.numbers[key] = value

    def _write_params(self):
        out = {s: self.cfg[s] for s in self.sections}
        for sec, keys in step_inputs(self.cfg, self.folder).items():
            if keys and sec not in out:  # single keys of another section (lant disp: inv.vp_vs_ratio)
                out[sec] = {k: self.cfg[sec][k] for k in keys}
        out["derived"] = self.derived
        if self.constants:
            out["constants"] = self.constants
        if self.files:
            out["input_files_sha1"] = self.files
        out["lant_version"] = __version__
        out["status"], out["started"], out["finished"] = self.status, self.started, self.finished
        out["upstream"] = self.upstream  # when each earlier step finished: which of its results this run used
        out["environment"] = self.environment
        with open(os.path.join(self.dir, "params.yaml"), "w") as fh:
            yaml.safe_dump(_plain(out), fh, sort_keys=False, allow_unicode=True)


def summary_text(numbers):
    """The step's numbers, one per line with the values aligned; a dict as indented lines below its key."""
    width = max([len(k) for k in numbers] + [len(k) + 2 for v in numbers.values() if isinstance(v, dict) for k in v])
    lines = []
    for key, value in numbers.items():
        if isinstance(value, dict):
            lines.append(key + ":")
            lines += ["  %-*s  %s" % (width - 1, k.replace("_", " ") + ":", _text(v)) for k, v in value.items()]
        else:
            lines.append("%-*s  %s" % (width + 1, key + ":", _text(value)))
    return "\n".join(lines) + "\n"


def _text(value):
    if isinstance(value, (list, tuple)) and len(value) == 2:
        return "%s-%s" % tuple(_text(v) for v in value)
    return str(_plain(value))


def _plain(x):
    """numpy scalars and tuples -> plain YAML types."""
    import numpy as np

    if isinstance(x, dict):
        return {k: _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if isinstance(x, np.generic):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    return x


def need(cfg, folder, *parts):
    """A result of an earlier step (OUTPUT/folder/data/parts), when that step and every step before it finished,
    each after the one before it, with the settings of the present configuration; otherwise a message which step to
    run (again)."""
    path = data_dir(cfg, folder, *parts)
    chain = list(STEPS)[: list(STEPS).index(folder) + 1]
    started = None  # of the later step of the chain
    for f in reversed(chain):
        run = "run `lant %s`" % STEPS[f]
        params = os.path.join(cfg["output_dir"], f, "params.yaml")
        if not os.path.exists(params):
            raise StepError("%s not found: %s first" % (params, run))
        with open(params) as fh:
            rec = yaml.safe_load(fh)
        if rec.get("status") != "finished":
            raise StepError("the last `lant %s` did not finish (%s): %s again" % (STEPS[f], params, run))
        changed = [
            "%s.%s" % (sec, k)
            for sec, keys in step_inputs(cfg, f).items()
            for k in (keys or cfg[sec])
            if rec.get(sec, {}).get(k) != _plain(cfg[sec][k])
        ]
        if f == "1_clean":
            changed += _widened(rec.get("data", {}), _plain(cfg["data"]))
        was = rec.get("input_files_sha1", {})  # (not recorded before lant 3.4.2, for lant disp before 3.6.0)
        changed += ["%s (its contents)" % k for k, v in input_files(cfg, f).items() if k in was and was[k] != v]
        if changed:
            raise StepError("%s changed since `lant %s` ran: %s again" % (", ".join(changed), STEPS[f], run))
        if started is not None and rec["finished"] > started:
            raise StepError("`lant %s` ran after the steps that use its results: run them again" % STEPS[f])
        started = rec["started"]
    if not os.path.exists(path):
        raise StepError("%s not found: run `lant %s`" % (path, STEPS[folder]))
    return path
