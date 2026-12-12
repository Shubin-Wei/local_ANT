"""The station table: names and coordinates.

Accepted forms
  * a text table (comma, tab or space separated) with a header line naming the columns: network (optional),
    station, longitude, latitude, elevation (optional).  Short names are accepted: net, sta, lon, lat, elev;
    case does not matter.  Coordinates in decimal degrees (WGS84).
  * a StationXML file (.xml), read with ObsPy.
Every station is called NET.STA from then on.  When the table has no network column, the network is taken from the
record headers (lant.records matches the station code alone and refuses codes that two networks share).

Instruments moved during the survey (rolling deployments): the optional columns start and end (UTC, e.g. 2026-09-15
or 2026-09-15T08:30:00; empty: open) give the time a row was at its place, like the epochs of a StationXML station.
Only the records within it are used.  A station code may then appear on several rows whose times do not overlap;
each row becomes a station of its own, NET.STA@1, NET.STA@2 ... in time order.
"""

import csv
import math
import os

from .step import data_dir

COLUMNS = {
    "network": ("network", "net"),
    "station": ("station", "sta", "name"),
    "longitude": ("longitude", "lon"),
    "latitude": ("latitude", "lat"),
    "elevation": ("elevation", "elev", "ele"),
    "start": ("start", "starttime", "start_time", "start_date"),
    "end": ("end", "endtime", "end_time", "end_date"),
}


class StationError(ValueError):
    pass


def _rows(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        lines = [ln for ln in fh.read().splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        raise StationError("%s is empty" % path)
    head = lines[0]
    if "," in head:
        rows = list(csv.reader(lines))
    elif "\t" in head:
        rows = [ln.split("\t") for ln in lines]
    else:
        rows = [ln.split() for ln in lines]
    return [[c.strip() for c in r] for r in rows]


def read_table(path):
    """-> {name: dict(network, station, lon, lat, elev)}; name is NET.STA, or STA when there is no network column."""
    if not path or not os.path.exists(path):
        raise StationError("station file %s not found" % path)
    if path.lower().endswith(".xml"):
        return _read_stationxml(path)
    rows = _rows(path)
    header = [h.lower() for h in rows[0]]
    col = {}
    for key, names in COLUMNS.items():
        hit = [i for i, h in enumerate(header) if h in names]
        if hit:
            col[key] = hit[0]
    missing = [k for k in ("station", "longitude", "latitude") if k not in col]
    if missing:
        raise StationError(
            "%s: the header line must name the columns %s (found: %s)" % (path, ", ".join(missing), " ".join(rows[0]))
        )
    import obspy

    epochs = {}
    for n, r in enumerate(rows[1:], start=2):
        try:
            lon, lat = float(r[col["longitude"]]), float(r[col["latitude"]])
            elev = float(r[col["elevation"]]) if "elevation" in col and r[col["elevation"]] else float("nan")
            t = {
                k: obspy.UTCDateTime(r[col[k]]).timestamp if k in col and r[col[k]] else None for k in ("start", "end")
            }
        except (ValueError, IndexError, TypeError) as exc:
            raise StationError("%s line %d: %s" % (path, n, exc)) from exc
        if not (-180 <= lon <= 360 and -90 <= lat <= 90):
            raise StationError("%s line %d: longitude %g / latitude %g out of range" % (path, n, lon, lat))
        lon = lon - 360 if lon > 180 else lon
        net = r[col["network"]] if "network" in col else ""
        sta = r[col["station"]]
        name = "%s.%s" % (net, sta) if net else sta
        s = dict(network=net, station=sta, lon=lon, lat=lat, elev=elev, line="line %d" % n)
        if "start" in col or "end" in col:
            s.update(
                start=-math.inf if t["start"] is None else t["start"],  # (a time of 0, 1970-01-01, is a time)
                end=math.inf if t["end"] is None else t["end"],
            )
            if s["start"] >= s["end"]:
                raise StationError("%s line %d: start is not before end" % (path, n))
        epochs.setdefault(name, []).append(s)
    return _named(epochs, path)


def _named(epochs, path):
    """{name: [rows of that code]} -> {name: station}; a code on several rows (moved): NAME@1, NAME@2 ... by time."""
    out = {}
    for name, rows in epochs.items():
        if len(rows) == 1:
            out[name] = rows[0]
            continue
        if "start" not in rows[0]:
            raise StationError(
                "%s: station %s appears twice (moved? give the start and end of each row)" % (path, name)
            )
        rows = sorted(rows, key=lambda s: s["start"])
        for a, b in zip(rows, rows[1:]):
            if b["start"] < a["end"]:
                raise StationError(
                    "%s: the times of station %s overlap (%s and %s)" % (path, name, a["line"], b["line"])
                )
        out.update(("%s@%d" % (name, k), s) for k, s in enumerate(rows, start=1))
    for s in out.values():
        del s["line"]
    if len(out) < 2:
        raise StationError("%s: fewer than two stations" % path)
    return out


def _read_stationxml(path):
    import obspy

    inv = obspy.read_inventory(path)
    epochs = {}
    for net in inv:
        for sta in net:
            epochs.setdefault("%s.%s" % (net.code, sta.code), []).append(
                dict(
                    network=net.code,
                    station=sta.code,
                    lon=sta.longitude,
                    lat=sta.latitude,
                    elev=sta.elevation,
                    line="the epoch from %s" % sta.start_date,
                    start=sta.start_date.timestamp if sta.start_date else -math.inf,
                    end=sta.end_date.timestamp if sta.end_date else math.inf,
                )
            )
    return _named(epochs, path)


def write_csv(path, stations, extra=None):
    """stations {NET.STA: dict(lon, lat, elev)} -> CSV (extra: {name: {column: value}})."""
    extra = extra or {}
    cols = sorted({k for v in extra.values() for k in v})
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "longitude", "latitude", "elevation"] + cols)
        for name in sorted(stations):
            s = stations[name]
            el = "" if s["elev"] != s["elev"] else "%.1f" % s["elev"]
            w.writerow(
                [name, "%.7f" % s["lon"], "%.7f" % s["lat"], el] + [extra.get(name, {}).get(c, "") for c in cols]
            )


def read_csv(path):
    out = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            out[r["name"]] = dict(
                lon=float(r["longitude"]),
                lat=float(r["latitude"]),
                elev=float(r["elevation"]) if r["elevation"] else float("nan"),
            )
    return out


def used(cfg):
    """The stations of lant cc and the steps after it: those of the cleaned days (1_clean/data/stations_used.csv)
    without data.exclude_stations."""
    sta = read_csv(data_dir(cfg, "1_clean", "stations_used.csv"))
    return {k: v for k, v in sta.items() if k not in set(cfg["data"]["exclude_stations"])}
