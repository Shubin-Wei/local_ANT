"""The steps end to end on small inputs (seconds): records -> lant clean -> cc -> export-sac with responses removed,
a setting changed and a step that stopped; exact correlations -> lant disp -> inv (phase, both, a given starting
model) -> checker with --flip-depth.  They check the orchestration (files, caches, the checks between steps), not
the accuracy (test_measurement and the benchmark do)."""

import os

import h5py
import numpy as np
import pytest
import yaml

from lant import clean, config, correlate, disp_run, export
from lant.correlate import pairs_of
from lant.inversion import checker
from lant.inversion import run as inv
from lant.signal import grid_freqs
from lant.step import Step, StepError, need
from tests.test_measurement import C_TRUE, FS, MAXLAG, j0_correlations

T0 = 1704067200.0  # 2024-01-01 00:00 UTC


def _config(tmp_path, **sections):
    cfg = dict(output_dir="out", cores=2, plots=dict(relief=None, dpi=50))
    for key, value in sections.items():
        cfg[key] = value
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return config.load(str(path))


def _response():
    from obspy.core.inventory import Response

    return Response.from_paz(
        zeros=[0j, 0j], poles=[-0.444 + 0.444j, -0.444 - 0.444j], stage_gain=1000.0, input_units="M/S",
        output_units="COUNTS", normalization_frequency=5.0,
    )  # fmt: skip


def _records(tmp_path, names, xy_km, fs=20.0):
    """One UTC day of noise per station (miniSEED), the station table and a StationXML of their responses."""
    import obspy
    from obspy.core.inventory import Channel, Inventory, Network, Station

    raw = tmp_path / "raw"
    raw.mkdir()
    rng = np.random.default_rng(0)
    common = rng.standard_normal(int(86400 * fs))
    stations, rows = [], ["network,station,longitude,latitude,elevation"]
    for name, (x, y) in zip(names, xy_km):
        lon, lat = 117.0 + x / 85.0, 40.0 + y / 111.0
        data = (common + rng.standard_normal(common.size)).astype(np.float32)
        tr = obspy.Trace(data, dict(network="XX", station=name, channel="DPZ", sampling_rate=fs))
        tr.stats.starttime = obspy.UTCDateTime(T0)
        tr.write(str(raw / ("%s.mseed" % name)), format="MSEED")
        rows.append("XX,%s,%.6f,%.6f,0" % (name, lon, lat))
        cha = Channel("DPZ", "", lat, lon, 0.0, 0.0, sample_rate=fs, response=_response(),
                      start_date=obspy.UTCDateTime(T0 - 86400))  # fmt: skip
        stations.append(Station(name, lat, lon, 0.0, channels=[cha]))
    (tmp_path / "stations.csv").write_text("\n".join(rows) + "\n")
    Inventory(networks=[Network("XX", stations=stations)], source="test").write(
        str(tmp_path / "resp.xml"), format="STATIONXML"
    )


def test_records_to_sac_with_responses_a_changed_setting_and_a_stopped_step(tmp_path, monkeypatch):
    _records(tmp_path, ["A", "B", "C"], [(0, 0), (1, 0), (0, 3)])
    data = dict(raw_dir="raw", station_file="stations.csv", response="resp.xml", velocity_range_kms=[1.5, 3.5])
    cc = dict(fmin_hz=0.2, fmax_hz=1.5, maxlag_s=20, segment_s=120, substack_hours=8)
    cfg = _config(tmp_path, data=data, clean=dict(fs_hz=5), cc=cc)
    clean.run(cfg)
    clean.run(cfg)  # again: every day reused
    log = (tmp_path / "out" / "1_clean" / "log.txt").read_text().split("=" * 116)
    assert "instrument responses: removed" in log[0] and "reused" in log[1]
    correlate.run(cfg)
    assert export.run(cfg, str(tmp_path / "sac")) == 3  # A-B, A-C, B-C
    with pytest.raises(FileExistsError, match="new folder"):  # the pairs no longer exported would stay there
        export.run(cfg, str(tmp_path / "sac"))
    figures = sorted(os.listdir(tmp_path / "out" / "2_cc" / "figures"))
    with pytest.raises(config.ConfigError, match="fmax"):  # a mistake found before the step starts
        correlate.run(_config(tmp_path, data=data, clean=dict(fs_hz=5), cc=dict(cc, fmax_hz=2.5)))
    assert sorted(os.listdir(tmp_path / "out" / "2_cc" / "figures")) == figures and figures
    need(cfg, "2_cc", "stack.h5")  # still the finished step
    narrow = _config(  # with a notch: the sub-stacks of the figures get it as well
        tmp_path, data=dict(data, exclude_stations=["XX.C"]), clean=dict(fs_hz=5), cc=dict(cc, notch_hz=[[1.0, 0.05]])
    )
    correlate.run(narrow)  # a station left out without cleaning again (tutorial)
    assert export.run(narrow, str(tmp_path / "sac_ab")) == 1
    table = tmp_path / "stations.csv"
    text = table.read_text()
    table.write_text(text.replace("117.000000", "117.020000"))  # a coordinate corrected in place
    with pytest.raises(StepError, match=r"data.station_file \(its contents\) changed since `lant clean`"):
        export.run(narrow, str(tmp_path / "sac_ab2"))
    table.write_text(text)

    cfg = _config(tmp_path, data=data, clean=dict(fs_hz=5), cc=dict(cc, max_distance_km=2.0))
    with pytest.raises(StepError, match="cc.max_distance_km.* changed since `lant cc` ran"):
        export.run(cfg, str(tmp_path / "sac2"))
    correlate.run(cfg)  # the day for the remaining pair: computed again, not reused
    assert "reused" not in (tmp_path / "out" / "2_cc" / "log.txt").read_text().split("=" * 116)[-1]
    with h5py.File(need(cfg, "2_cc", "stack.h5"), "r") as h:
        assert h["sta1"][:].astype(str).tolist() == ["XX.A"] and h["sta2"][:].astype(str).tolist() == ["XX.B"]
        assert h["count"][0] > 0

    with pytest.raises(config.ConfigError, match="leaves no pair"):  # it ran through every day to an empty stack
        correlate.run(_config(tmp_path, data=data, clean=dict(fs_hz=5), cc=dict(cc, max_distance_km=0.5)))

    def stop(*args):
        raise RuntimeError("disk full")

    monkeypatch.setattr(correlate, "stack_days", stop)
    with pytest.raises(RuntimeError, match="disk full"):
        correlate.run(cfg)
    with pytest.raises(StepError, match="the last `lant cc` did not finish"):  # the old stack is not exported
        export.run(cfg, str(tmp_path / "sac3"))


def test_a_narrower_selection_needs_no_new_cleaning():
    from lant.step import _widened

    cleaned = dict(start_date="2026-03-15", end_date=None, exclude_stations=["XX.A"])
    now = dict(cleaned, start_date="2026-03-20", exclude_stations=["XX.A", "XX.B"])
    assert _widened(cleaned, now) == []
    now = dict(start_date=None, end_date="2026-04-01", exclude_stations=[])
    assert _widened(cleaned, now) == ["data.start_date", "data.exclude_stations"]


def test_clean_stalled_progress_names_all_active_station_days(tmp_path, monkeypatch):
    from multiprocessing import Barrier, Event

    from lant import records
    from lant.plotting import clean_figures
    from tests.test_inputs import _row

    (tmp_path / "stations.csv").write_text(
        "network,station,longitude,latitude\nXX,A,100,30\nXX,B,100.1,30\nXX,C,100,30.1\n"
    )
    rows = [_row("XX", s, fs=1.0, start=T0, end=T0 + 2 * records.DAY) for s in ("A", "B", "C")]
    monkeypatch.setattr(records, "build_index", lambda *args, **kwargs: (rows, []))
    monkeypatch.setattr(clean_figures, "make", lambda *args: None)
    monkeypatch.setattr(clean.resources, "parallel", lambda *args: 2)  # two days, two readers each
    arrived = Barrier(5)
    resume = Event()

    def read_day(rows, *args):
        if rows[0]["station"] != "C":
            arrived.wait(timeout=10)
            assert resume.wait(timeout=10)
        return np.zeros(int(records.DAY), np.float32), np.ones(int(records.DAY), bool)

    monkeypatch.setattr(records, "read_day", read_day)
    wait = clean.wait
    first = True

    def poll(pending, **kwargs):
        nonlocal first
        if first:
            first = False
            arrived.wait(timeout=10)  # all four readers have started; no station-day has finished
            return set(), pending  # simulate a progress timeout without waiting a minute
        resume.set()
        return wait(pending, **kwargs)

    monkeypatch.setattr(clean, "wait", poll)
    cfg = _config(
        tmp_path,
        cores=4,
        data=dict(raw_dir="raw", station_file="stations.csv", velocity_range_kms=[1, 3]),
        clean=dict(fs_hz=1),
        cc=dict(fmin_hz=0.1, fmax_hz=0.4),
    )
    clean.run(cfg)
    log = (tmp_path / "out" / "1_clean" / "log.txt").read_text()
    assert (
        "instrument responses: not removed (data.response is empty: the same instrument is assumed everywhere)" in log
    )
    assert "station-days read: 0 / 6" in log
    assert [
        line.split("]", 1)[1].strip() for line in log.splitlines() if "currently reading station-days:" in line
    ] == ["currently reading station-days: 2024-01-01 XX.A, 2024-01-01 XX.B, 2024-01-02 XX.A, 2024-01-02 XX.B"]
    assert "day 2024-01-01: 3 stations" in log and "day 2024-01-02: 3 stations" in log


def test_lant_clean_names_the_stations_it_cannot_decimate_before_reading(tmp_path):
    _records(tmp_path, ["A", "B"], [(0, 0), (1, 0)])
    data = dict(raw_dir="raw", station_file="stations.csv", velocity_range_kms=[1.5, 3.5])
    cc = dict(fmin_hz=0.2, fmax_hz=1.2, maxlag_s=20, segment_s=120)
    with pytest.raises(ValueError, match=r"clean.fs_hz = 3 Hz .*A \(20 Hz\), .*B \(20 Hz\)"):
        clean.run(_config(tmp_path, data=data, clean=dict(fs_hz=3), cc=cc))
    assert not list((tmp_path / "out" / "1_clean" / "data").rglob("*.h5"))  # no day read


def test_a_model_reference_edited_in_place_or_another_vp_vs_makes_the_measurements_out_of_date(tmp_path):
    model = tmp_path / "reference_model.csv"
    model.write_text("0 1.0\n1 2.0\n")
    data, disp = dict(velocity_range_kms=[1.0, 3.0]), dict(reference="model", reference_file="reference_model.csv")
    cfg = _config(tmp_path, data=data, disp=disp)
    for folder, sec in (("1_clean", "clean"), ("2_cc", "cc"), ("3_disp", "disp")):
        with Step(cfg, folder, ["data", sec]):
            pass
    need(cfg, "3_disp")
    with pytest.raises(StepError, match=r"inv.vp_vs_ratio changed since `lant disp`"):
        need(_config(tmp_path, data=data, disp=disp, inv=dict(vp_vs_ratio=1.8)), "3_disp")
    model.write_text("0 1.1\n1 2.0\n")
    with pytest.raises(StepError, match=r"disp.reference_file \(its contents\) changed since `lant disp`"):
        need(cfg, "3_disp")
    inside = tmp_path / "out" / "4_inv" / "data" / "vs_model.csv"
    inside.parent.mkdir(parents=True)
    inside.write_text("0 1.0\n")  # rewritten by every lant inv: a reference only as a copy
    with pytest.raises(config.ConfigError, match="inside output_dir"):
        config.check_disp(_config(tmp_path, data=data, disp=dict(disp, reference_file=str(inside))))


def test_sac_files_start_at_the_lag_of_their_first_sample(tmp_path):
    """b was -maxlag from the settings: with maxlag x fs not whole (2.1 s at 4 Hz: 8 samples, 2.0 s) zero lag fell
    0.1 s off its sample."""
    from obspy import read

    cfg = _config(tmp_path, data=dict(velocity_range_kms=[1.5, 3.5]))
    for folder, sec in (("1_clean", "clean"), ("2_cc", "cc")):
        with Step(cfg, folder, ["data", sec]):
            pass
    x = np.zeros((1, 17), np.float32)
    x[0, 8] = 1.0  # zero lag
    with h5py.File(str(tmp_path / "out" / "2_cc" / "data" / "stack.h5"), "w") as h:
        h["ccf"], h["count"], h["sta1"], h["sta2"] = x, np.array([5]), np.array([b"XX.A"]), np.array([b"XX.B"])
        for k in ("lon1", "lat1", "lon2", "lat2", "dist_km", "az_deg"):
            h[k] = np.array([1.0])
        h.attrs.update(fs=4.0, maxlag=2.1)
    assert export.run(cfg, str(tmp_path / "sac")) == 1
    tr = read(str(tmp_path / "sac" / "XX.A_XX.B.sac"))[0]
    assert tr.stats.sac.b == -2.0 and tr.data.argmax() == 8


@pytest.fixture(scope="module")
def correlations(tmp_path_factory):
    """Exact correlations of 9 stations (3 sub-stacks with a little noise) in place of lant cc, the steps before it
    recorded as finished."""
    tmp = tmp_path_factory.mktemp("chain")
    km = np.array([[0, 0], [6, 1], [2, 7], [9, 8], [4, 3.5], [11, 2], [7, 11], [1, 11], [10, 5]], float)
    names = ["S%d" % k for k in range(len(km))]
    coords = {s: dict(lon=117.0 + x / 85.0, lat=40.0 + y / 111.0) for s, (x, y) in zip(names, km)}
    iu, ju, dist, az = pairs_of(names, coords)
    subs = j0_correlations(dist)[None] + 0.01 * np.random.default_rng(2).standard_normal(
        (3, len(dist), 2 * int(MAXLAG * FS) + 1)
    )
    cc = tmp / "out" / "2_cc" / "data"
    (cc / "days").mkdir(parents=True)
    with h5py.File(str(cc / "stack.h5"), "w") as h:
        h["ccf"], h["count"], h["dist_km"], h["az_deg"] = subs.mean(0), np.full(len(dist), 30), dist, az
        h["sta1"], h["sta2"] = np.array([names[i] for i in iu], "S"), np.array([names[j] for j in ju], "S")
        for k, idx in (("1", iu), ("2", ju)):
            h["lon" + k] = np.array([coords[names[i]]["lon"] for i in idx])
            h["lat" + k] = np.array([coords[names[i]]["lat"] for i in idx])
        h.attrs.update(fs=FS, maxlag=MAXLAG, fmin=0.4, fmax=16.0)
        h["days"] = np.array(["2026-01-0%d.h5" % (d + 1) for d in range(3)], "S")
    for d in range(3):
        with h5py.File(str(cc / "days" / ("2026-01-0%d.h5" % (d + 1))), "w") as h:
            h["pair"], h["ccf"], h["count"] = np.arange(len(dist)), subs[d][None], np.full((1, len(dist)), 10)
    clean_dir = tmp / "out" / "1_clean" / "data"
    clean_dir.mkdir(parents=True)
    with open(clean_dir / "stations_used.csv", "w") as fh:
        fh.write("name,network,station,longitude,latitude,elevation\n")
        for s in names:
            fh.write("%s,,%s,%.6f,%.6f,0\n" % (s, s, coords[s]["lon"], coords[s]["lat"]))
    f = grid_freqs(0.5, 10.0)
    np.savetxt(str(tmp / "curve.txt"), np.c_[f, C_TRUE(f)])
    return tmp


def _chain_config(tmp, **inv_settings):
    disp = dict(fmin_hz=1.0, fmax_hz=4.0, reference="file", reference_file="curve.txt", max_jackknife_rel=None)
    settings = dict(iterations=1, grid_km=2.0, depths_km=[0.0, 0.5, 1.0, 2.0])
    settings.update(inv_settings)
    return _config(tmp, data=dict(velocity_range_kms=[1.5, 3.5]), disp=disp, inv=settings, checker=dict(noise=0.001))


def test_correlations_to_a_model_and_a_checkerboard(correlations):
    tmp = correlations
    cfg = _chain_config(tmp)
    for folder, sec in (("1_clean", "clean"), ("2_cc", "cc")):
        with Step(cfg, folder, ["data", sec]):
            pass
    disp_run.run(cfg)
    inv.run(cfg)
    data = tmp / "out" / "4_inv" / "data"
    a = np.loadtxt(data / "vs_model.csv", delimiter=",", skiprows=1)
    assert np.unique(a[:, 2]).tolist() == [0.0, 0.5, 1.0, 2.0] and (a[:, 5] > 0).any()
    from lant.inversion import lcurve

    lcurve.run(cfg, [0.1, 0.5, 2.0])
    lc = np.loadtxt(tmp / "out" / "5_lcurve" / "data" / "lcurve.csv", delimiter=",", skiprows=1)
    assert lc.shape == (3, 4) and lc[0, 2] > lc[-1, 2]  # smoother with a larger weight
    assert (tmp / "out" / "5_lcurve" / "figures" / "lcurve.png").exists()
    assert "travel times kept by every weight" in (tmp / "out" / "5_lcurve" / "log.txt").read_text()
    with pytest.raises(config.ConfigError, match="three different positive weights"):  # the corner divided by zero
        lcurve.run(cfg, [0.1, 0.5, 0.5])
    with pytest.raises(config.ConfigError, match="twice the grid spacing"):  # before the step: no folder made
        checker.run(cfg, 2.0)
    assert not (tmp / "out" / "5_checker_2km").exists()
    checker.run(cfg, 4.0, flip=0.7)
    rec = np.loadtxt(tmp / "out" / "5_checker_4km_flip0.7km" / "data" / "recovery.csv", delimiter=",", skiprows=1)
    assert rec.shape == (3, 4) and (rec[:, 1] > 0).all()  # the inverted depths, all with data

    start = tmp / "start.csv"
    start.write_text((data / "start_model.csv").read_text())
    for settings in (dict(data="both"), dict(start_model_file=str(start))):
        cfg = _chain_config(tmp, **settings)
        inv.run(cfg)
        fit = inv.read_table(str(data / "start_fit.csv"), ("velocity",))
        assert set(fit["velocity"]) == ({"phase", "group"} if "data" in settings else {"phase"})
        if "start_model_file" in settings:
            assert np.isnan(fit["v_start_model_kms"]).all()
    assert os.path.exists(data / "vs_model.csv")
    with pytest.raises(config.ConfigError, match="not below"):  # vs_max from the starting model, below the vs_min given
        inv.run(_chain_config(tmp, vs_min_kms=6.0))


def test_pairs_without_data_are_not_measured_nor_counted(correlations, tmp_path):
    """The progress counted the pairs without data (no_data at once) with those measured: 36 / 36 for 31 measured."""
    import shutil

    from lant import dispersion as D
    from lant.reference import group_velocity

    stack = tmp_path / "stack.h5"
    shutil.copy(correlations / "out" / "2_cc" / "data" / "stack.h5", stack)
    with h5py.File(str(stack), "r+") as h:
        h["count"][:5] = 0
        npair = h["count"].size
    days = sorted(str(p) for p in (correlations / "out" / "2_cc" / "data" / "days").iterdir())
    f = grid_freqs(1.0, 4.0)
    said = []
    p = disp_run.settings(_chain_config(correlations))
    m = D.measure_all(str(stack), days, f, C_TRUE(f), group_velocity(f, C_TRUE(f)), p, [3.5, 1.5], 2, said.append)
    assert said[-1] == "  pairs measured: %d / %d" % (npair - 5, npair - 5)
    assert (m["reason"][:5] == D.REASONS["no_data"]).all() and (m["reason_u"][:5] == D.REASONS["no_data"]).all()
    assert np.isfinite(m["c"][5:]).any()
