"""Set values in a lant configuration, keeping its comments.

    python set_config.py CONFIG [SETTINGS.yaml ...] [section.key=value ...]

SETTINGS.yaml: {section: {key: value}} or {key: value} for top-level keys; section.key=value (or key=value) on the
command line, the value in YAML (e.g. disp.fj_points="[[7, 1.1]]").  Each value replaces the one on the key's line
of CONFIG; a key that is not there is an error.
"""

import re
import sys

import yaml


def flatten(d):
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out.update({"%s.%s" % (k, kk): vv for kk, vv in v.items()})
        else:
            out[k] = v
    return out


def main():
    path, args = sys.argv[1], sys.argv[2:]
    new = {}
    for a in args:
        if "=" in a:
            k, v = a.split("=", 1)
            new[k] = yaml.safe_load(v)
        else:
            new.update(flatten(yaml.safe_load(open(a)) or {}))
    set_values(path, new)


def set_values(path, new):
    """Replace the values of the keys new {"section.key" or "key": value} on their lines of the file path."""
    new = dict(new)
    lines = open(path).read().split("\n")
    section = None
    for i, line in enumerate(lines):
        m = re.match(r"^(\s*)([A-Za-z_]\w*):(\s*)(.*)$", line)
        if not m:
            continue
        indent, key, rest = m.group(1), m.group(2), m.group(4)
        if not indent:
            section = key
        name = key if not indent else "%s.%s" % (section, key)
        if name not in new:
            continue
        value = yaml.safe_dump(new.pop(name), default_flow_style=True, width=1000).strip().removesuffix("...").strip()
        comment = rest[rest.index("#") :] if "#" in rest else ""
        text = "%s%s: %s" % (indent, key, value)
        lines[i] = "%-29s %s" % (text, comment) if comment else text
    if new:
        sys.exit("%s: no such keys: %s" % (path, ", ".join(new)))
    open(path, "w").write("\n".join(lines))


if __name__ == "__main__":
    main()
