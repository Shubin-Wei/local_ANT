"""Every step's folder, OUTPUT/<n_step>:

figures/      its figures
params.yaml   the settings it used (the sections of the configuration), the values it derived, each with the
              rule that gave it, and the fixed constants of its methods with their basis
log.txt       everything it printed (standard output and errors), with the time, and its key numbers at the end;
              when it stops on an error, the full traceback
data/         its results, the input of the next steps (listed in each step's module)
"""

import datetime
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
        if kind is None:
            self.numbers["run time (s)"] = round(dt, 1)
            print("summary\n" + summary_text(self.numbers), end="", flush=True)
            self.say("done in %.0f s; figures in %s" % (dt, self.figures))
        else:
            self.say("STOPPED after %.0f s: %s" % (dt, value))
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
        out["derived"] = self.derived
        if self.constants:
            out["constants"] = self.constants
        out["lant_version"] = __version__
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


def need(path, step):
    """A result of an earlier step, or a clear message which step to run first."""
    if not os.path.exists(path):
        raise FileNotFoundError("%s not found: run `lant %s` first" % (path, step))
    return path
