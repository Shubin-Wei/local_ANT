"""Station table, record index, station matching, reading a station-day, configuration and lant init."""

import numpy as np
import pytest

from lant import clean, config, correlate, init, records, stations


def test_stations_after_lant_cc_leave_out_the_excluded(tmp_path):
    (tmp_path / "1_clean" / "data").mkdir(parents=True)
    stations.write_csv(
        str(tmp_path / "1_clean" / "data" / "stations_used.csv"),
        {n: dict(lon=100.0 + k, lat=30.0, elev=0.0) for k, n in enumerate(("XX.A1", "XX.A2", "XX.A3"))},
    )
    cfg = {"output_dir": str(tmp_path), "data": {"exclude_stations": ["XX.A2"]}}
    assert sorted(stations.used(cfg)) == ["XX.A1", "XX.A3"]


def test_station_table_forms(tmp_path):
    p = tmp_path / "a.csv"
    p.write_text("network,station,longitude,latitude,elevation\nXX,A1,100.0,30.0,12\nXX,A2,100.01,30.01,\n")
    t = stations.read_table(str(p))
    assert set(t) == {"XX.A1", "XX.A2"} and t["XX.A1"]["elev"] == 12 and np.isnan(t["XX.A2"]["elev"])
    p.write_text("# comment\nsta lon lat\nB1 359.0 -10\nB2 0.5 -10.1\n")
    t = stations.read_table(str(p))
    assert set(t) == {"B1", "B2"} and t["B1"]["lon"] == -1.0 and t["B1"]["network"] == ""
    p.write_text("name x y\nA 1 2\nB 1 2\n")
    with pytest.raises(stations.StationError, match="must name the columns"):
        stations.read_table(str(p))
    p.write_text("sta lon lat\nA 1 2\nA 1 3\n")
    with pytest.raises(stations.StationError, match="twice"):
        stations.read_table(str(p))


def _row(net, sta, cha="DPZ", fs=100.0, start=0.0, end=3600.0, loc=""):
    return dict(
        file="f",
        size=1,
        mtime=1,
        network=net,
        station=sta,
        location=loc,
        channel=cha,
        fs=fs,
        start=start,
        end=end,
        cmpinc="",
    )


def test_matching_is_exact_and_reports_what_does_not_match():
    rows = [_row("XX", "A"), _row("XX", "B"), _row("YY", "B"), _row("XX", "C", cha="DPE"), _row("XX", "D")]
    rows += [_row("XX", "A", cha="DPZ", fs=500.0, end=600.0)]
    table = {
        "XX.A": dict(network="XX", station="A"),
        "B": dict(network="", station="B"),
        "XX.C": dict(network="XX", station="C"),
        "E": dict(network="", station="E"),
    }
    found, notes = records.match(rows, table, "*Z")
    assert set(found) == {"XX.A"}  # B: two networks share the code; C: no vertical channel; E: no records
    assert all(r["fs"] == 100.0 for r in found["XX.A"])  # the sensor with most data
    text = " ".join(notes)
    assert "networks XX, YY" in text and "not in the table" in text and "XX.D" in text and "without *Z" in text


def _mseed(path, sta, data, fs, t0, net="XX", cha="DPZ"):
    import obspy

    tr = obspy.Trace(np.asarray(data, np.float32))
    tr.stats.update(dict(network=net, station=sta, channel=cha, sampling_rate=fs, starttime=obspy.UTCDateTime(t0)))
    tr.write(str(path), format="MSEED")


def test_index_and_station_day(tmp_path):
    raw = tmp_path / "raw"
    (raw / "sub").mkdir(parents=True)
    fs, t0 = 20.0, 1.7e9 - (1.7e9 % 86400)
    rng = np.random.default_rng(0)
    x = rng.standard_normal(int(3600 * fs))
    _mseed(raw / "a.mseed", "A", x[: len(x) // 2], fs, t0)
    _mseed(raw / "sub" / "a2.mseed", "A", x[len(x) // 2 + 2000 :], fs, t0 + (len(x) // 2 + 2000) / fs)  # a gap
    (raw / "notes.txt").write_text("not seismic data")
    idx = str(tmp_path / "out" / "record_index.csv")
    rows, bad = records.build_index(str(raw), idx, 1, log=lambda s: None)
    assert len(rows) == 2 and len(bad) == 1 and bad[0][0].endswith("notes.txt")
    msgs = []
    rows2, bad2 = records.build_index(str(raw), idx, 1, log=msgs.append)  # read again from the index
    assert [r["start"] for r in rows2] == [r["start"] for r in rows]
    assert len(bad2) == 1 and "0 to read" in msgs[0] and "cached" in bad2[0][1]
    y, ok = records.read_day(rows, t0, 5.0)  # valid only beyond the guard of max(1 s, 50 samples) = 10 s
    assert (
        y.size == 86400 * 5 and ok[60:1000].all() and not ok[:40].any() and not ok[int(1900 * 5)] and ok[int(2400 * 5)]
    )
    assert not ok[int(3700 * 5) :].any()
    assert records.days({"A": rows}) == [t0]
    with pytest.raises(records.DataError, match="whole multiple"):
        records.read_day(rows, t0, 3.0)


def test_nonfinite_overlap_can_be_recovered_but_conflicting_samples_remain_a_gap(tmp_path):
    fs, t0 = 20.0, 1.7e9 - (1.7e9 % 86400)
    x = np.random.default_rng(4).normal(size=6000).astype(np.float32)
    missing = x.copy()
    missing[2000:2200] = np.nan
    missing[2200:2400] = np.inf
    _mseed(tmp_path / "a.mseed", "A", missing, fs, t0)
    _mseed(tmp_path / "b.mseed", "A", x[1800:2600], fs, t0 + 1800 / fs)
    _mseed(tmp_path / "c.mseed", "A", x[4000:4400] + 1, fs, t0 + 4000 / fs)
    rows, _ = records.build_index(str(tmp_path), str(tmp_path / "index.csv"), 1, log=lambda s: None)
    y, ok = records.read_day(rows, t0, 5.0)
    assert ok[450:650].all() and np.isfinite(y[450:650]).all()
    assert not ok[1000:1100].any()


def test_files_off_the_sample_grid_and_with_their_own_offsets_are_aligned_before_merging(tmp_path):
    fs, t0, dt = 20.0, 1.7e9 - (1.7e9 % 86400), 0.3 / 20.0

    def wave(t):
        return sum(np.sin(2 * np.pi * f * t + f) for f in (0.5, 1.3, 2.1))

    n = 6000
    _mseed(tmp_path / "a.mseed", "A", 1e3 + wave(np.arange(n) / fs), fs, t0)
    t = 7000 / fs + dt + np.arange(n) / fs  # after a gap, 0.3 sample off the grid
    _mseed(tmp_path / "b.mseed", "A", -1e3 + wave(t), fs, t0 + t[0])
    rows, _ = records.build_index(str(tmp_path), str(tmp_path / "index.csv"), 1, log=lambda s: None)
    y, ok = records.read_day(rows, t0, 10.0)
    for a, b in ((200, 2800), (3800, 6400)):  # within the two pieces (10 Hz samples)
        assert ok[a:b].all() and abs(y[a:b].mean()) < 0.2  # each piece without its own offset
        err = y[a:b] - y[a:b].mean() - wave(np.arange(a, b) / 10.0)
        assert np.sqrt(np.mean(err**2)) < 0.01  # on its true times


def test_the_index_is_read_again_for_another_table_or_channel(tmp_path):
    import obspy

    raw = tmp_path / "raw"
    raw.mkdir()
    fs, t0 = 20.0, 1.7e9 - (1.7e9 % 86400)
    x = np.zeros(int(600 * fs), np.float32)
    st = obspy.Stream()
    for a in (t0, t0 + 1200):  # one file, two records with a gap between them
        st += obspy.Trace(x.copy(), dict(network="XX", station="A", channel="DPZ", sampling_rate=fs, starttime=a))
    st.write(str(raw / "a.mseed"), format="MSEED")
    idx = str(tmp_path / "record_index.csv")
    table_b = {"XX.B": dict(network="XX", station="B")}
    table_ab = dict(table_b, **{"XX.A": dict(network="XX", station="A")})
    assert len(records.build_index(str(raw), idx, 1, lambda s: None, table_b, "*Z")[0]) == 1  # one span: not in table
    msgs = []
    rows, _ = records.build_index(str(raw), idx, 1, msgs.append, table_ab, "*Z")  # station A added to the table
    assert "1 to read" in msgs[0] and len(rows) == 2
    for channel, read in (("*Z", "0 to read"), ("*N", "1 to read")):
        msgs = []
        records.build_index(str(raw), idx, 1, msgs.append, table_ab, channel)
        assert read in msgs[0]


def test_a_sensor_pointing_down_is_flipped_file_by_file_and_by_the_stationxml_dip(tmp_path):
    """Polarity was read from the station's first file only (SAC cmpinc) and never from the response file: a
    station whose second file was recorded pointing down kept that half reversed."""
    import obspy
    from obspy.core.inventory import Channel, Inventory, Network, Station

    raw = tmp_path / "raw"
    raw.mkdir()
    fs, t0 = 20.0, 1.7e9 - (1.7e9 % 86400)
    x = np.random.default_rng(4).standard_normal(int(7200 * fs))
    half = x.size // 2
    for k, (part, inc) in enumerate(((x[:half], 0.0), (-x[half:], 180.0))):  # the second hour pointing down
        tr = obspy.Trace(part.astype(np.float32), dict(network="XX", station="A", channel="DPZ", sampling_rate=fs))
        tr.stats.starttime = obspy.UTCDateTime(t0 + k * half / fs)
        tr.stats.sac = obspy.core.AttribDict(cmpinc=inc)
        tr.write(str(raw / ("a%d.sac" % k)), format="SAC")
    rows, _ = records.build_index(str(raw), str(tmp_path / "index.csv"), 1, log=lambda s: None)
    y, ok = records.read_day(rows, t0, 5.0)
    ref, _ = records.read_day([dict(r, cmpinc="") for r in rows], t0, 5.0)  # both halves as recorded
    first, second = slice(int(100 * 5), int(3500 * 5)), slice(int(3700 * 5), int(7100 * 5))
    assert ok[first].all() and ok[second].all()
    r = [np.corrcoef(y[h], ref[h])[0, 1] for h in (first, second)]  # the day's median differs: correlation
    assert r[0] > 0.999 and r[1] < -0.999

    tr = obspy.Trace(np.zeros(10), dict(network="XX", station="A", channel="DPZ", starttime=obspy.UTCDateTime(t0)))
    for dip, down in ((90.0, True), (-90.0, False), (None, False)):
        cha = Channel("DPZ", "", 0, 0, 0, 0, dip=dip, start_date=obspy.UTCDateTime(t0 - 1))
        inv = Inventory(networks=[Network("XX", stations=[Station("A", 0, 0, 0, channels=[cha])])], source="t")
        assert records.points_down(tr, 0.0, inv) == down  # the response file's dip, when it gives one
    assert records.points_down(tr, 180.0, inv)  # no dip: the SAC header


def test_response_found_on_a_day_the_station_was_installed():
    """The response epoch starts at installation, 09:00: a record of that day is looked up at its own start."""
    import obspy
    from obspy.core.inventory import Channel, Inventory, Network, Response, Station

    on = obspy.UTCDateTime("2026-01-01T09:00:00")
    resp = Response.from_paz([0j, 0j], [-4.44 + 4.44j, -4.44 - 4.44j], 1000.0, input_units="M/S", output_units="COUNTS")
    cha = Channel("DPZ", "", 30.0, 100.0, 0.0, 0.0, start_date=on, sample_rate=100.0, response=resp)
    inv = Inventory([Network("XX", [Station("A1", 30.0, 100.0, 0.0, start_date=on, channels=[cha])])])
    tr = obspy.Trace(np.random.default_rng(0).normal(size=60000), dict(network="XX", station="A1", channel="DPZ"))
    tr.stats.sampling_rate, tr.stats.starttime = 100.0, on + 1800
    records.remove_response(tr, inv, (1.0, 10.0))
    assert np.isfinite(tr.data).all()
    tr.stats.starttime = on - 3600
    with pytest.raises(records.DataError, match="no response for XX.A1..DPZ"):
        records.remove_response(tr, inv, (1.0, 10.0))


def test_moved_station_with_responses_cut_to_its_time_and_its_epochs_first(tmp_path):
    """The record ran from 00:00, the station was installed at 01:00 and its gain changed at 02:00 (the response file
    has one epoch for each).  The response was looked up at the start of the merged record (00:00: no response), and a
    continuous piece took the response of its start on both sides of a change; a piece cut to a few samples by the
    station's time crashed the low-pass."""
    import obspy
    from obspy.core.inventory import Channel, Inventory, Network, Response, Station

    fs, t0, h = 20.0, 1.7e9 - (1.7e9 % 86400), 3600.0
    x = np.random.default_rng(5).standard_normal(int(4 * h * fs))
    x[int(2 * h * fs) :] *= 4  # counts: the gain 4 times larger from 02:00
    _mseed(tmp_path / "a.mseed", "A", x, fs, t0)
    epochs = []
    for start, end, gain in ((t0 + h, t0 + 2 * h, 1000.0), (t0 + 2 * h, None, 4000.0)):
        resp = Response.from_paz(
            [0j, 0j], [-4.44 + 4.44j, -4.44 - 4.44j], gain, input_units="M/S", output_units="COUNTS"
        )
        epochs.append(
            Channel(
                "DPZ",
                "",
                30,
                100,
                0,
                0,
                dip=-90,
                start_date=obspy.UTCDateTime(start),
                end_date=None if end is None else obspy.UTCDateTime(end),
                sample_rate=fs,
                response=resp,
            )
        )
    inv = Inventory([Network("XX", [Station("A", 30, 100, 0, channels=epochs)])])
    rows, _ = records.build_index(str(tmp_path), str(tmp_path / "index.csv"), 1, log=lambda s: None)
    found, _ = records.match(rows, {"XX.A": dict(network="XX", station="A", start=t0 + h, end=np.inf)}, "*Z")
    y, ok = records.read_day(found["XX.A"], t0, 5.0, inv, (1.0, 2.0))
    assert not ok[: int(h * 5)].any()
    a, b = y[int(1.2 * h * 5) : int(1.9 * h * 5)], y[int(2.1 * h * 5) : int(2.9 * h * 5)]
    assert ok[int(1.2 * h * 5) : int(2.9 * h * 5)].sum() >= 0.98 * 1.7 * h * 5  # the guards at 02:00 only
    assert abs(np.std(b) / np.std(a) - 1) < 0.05  # the same ground motion on both sides of the change
    found, _ = records.match(rows, {"XX.A": dict(network="XX", station="A", start=t0 + h, end=t0 + h + 0.5)}, "*Z")
    assert records.read_day(found["XX.A"], t0, 5.0) == (None, None)  # 10 samples


def test_guard_covers_the_response_taper():
    assert records.read_margin(100.0, 25.0)[1] == 200  # 2 s: 50 output samples
    assert records.read_margin(100.0, 25.0, (0.5, 10.0))[1] == 800  # 8 s: two periods of 0.25 Hz


def test_configuration_rules(tmp_path):
    p = tmp_path / "c.yaml"
    p.write_text("output_dir: out\nclean:\n  fs_hz: 50\ncc:\n  fmax_hz: 30\n")
    cfg = config.load(str(p))
    assert cfg["output_dir"] == str(tmp_path / "out") and cfg["cc"]["overlap"] == 0.5
    with pytest.raises(config.ConfigError, match="fill in"):
        config.check_clean(cfg)
    cfg["data"].update(raw_dir="r", station_file="s")
    config.check_clean(cfg)  # the band is needed only to remove responses
    cfg["data"]["array"] = "line"
    config.check_inv(cfg)
    cfg["data"]["array"] = "linear"
    with pytest.raises(config.ConfigError, match="data.array"):
        config.check_inv(cfg)
    cfg["data"]["array"] = "areal"
    for bad in ("XX.A01", "[001, 002]"):  # one name without a list (taken letter by letter); names read as numbers
        p.write_text("output_dir: out\ndata:\n  exclude_stations: %s\n" % bad)
        with pytest.raises(config.ConfigError, match="exclude_stations must be a list of station names"):
            config.load(str(p))
    p.write_text("output_dir: out\ndata:\n  exclude_stations: [XX.A01, '001']\n")
    assert config.load(str(p))["data"]["exclude_stations"] == ["XX.A01", "001"]
    for key, bad in (
        ("iterations", 0),
        ("weight", -1),
        ("grid_km", 0),
        ("depths_km", [0.1, 0.2]),
        ("vs_min_kms", 0),
        ("vs_max_kms", -1),
    ):
        good = cfg["inv"][key]
        cfg["inv"][key] = bad
        with pytest.raises(config.ConfigError, match="inv.%s" % key):
            config.check_inv(cfg)
        cfg["inv"][key] = good
    with pytest.raises(config.ConfigError, match="--size"):
        config.check_checker(cfg, 0)
    config.check_checker(cfg, 0.5, 0.2)
    cfg["data"]["response"] = "resp.xml"
    cfg["cc"].update(fmin_hz=0.5, maxlag_s=20, segment_s=60)
    with pytest.raises(config.ConfigError, match="0.4 x clean.fs_hz"):
        config.check_clean(cfg)
    cfg["cc"]["fmax_hz"] = 15
    config.check_clean(cfg)
    with pytest.raises(config.ConfigError, match="fill in data.velocity_range_kms"):  # the figures of lant cc
        config.check_cc(cfg)
    cfg["data"]["velocity_range_kms"] = [1.0, 4.0]
    for seg in (30, 40):  # 40 = 2 x maxlag: -maxlag and +maxlag the same sample of the circular correlation
        cfg["cc"]["segment_s"] = seg
        with pytest.raises(config.ConfigError, match="circular"):
            config.check_cc(cfg)
    cfg["cc"].update(segment_s=60, max_distance_km=0)
    with pytest.raises(config.ConfigError, match="cc.max_distance_km"):
        config.check_cc(cfg)
    assert cfg["disp"]["branch"] == "symmetric"
    config.check_disp(cfg)
    cfg["disp"]["branch"] = "stronger"
    config.check_disp(cfg)
    cfg["disp"]["branch"] = "positive"
    with pytest.raises(config.ConfigError, match="disp.branch"):
        config.check_disp(cfg)
    cfg["disp"]["branch"] = "symmetric"
    for key, bad, msg in (
        ("fj_method", "invalid", "disp.fj_method"),
        ("fj_smoothness", -1.0, "disp.fj_smoothness"),
        ("fj_band_hz", [3.0, 2.0], "disp.fj_band_hz"),
        ("fj_band_hz", [[1.0], [2.0]], "disp.fj_band_hz"),
        ("alpha_mode", "invalid", "disp.alpha_mode"),
        ("phase_match_isolate", "yes", "disp.phase_match_isolate"),
    ):
        prev = cfg["disp"][key]
        cfg["disp"][key] = bad
        with pytest.raises(config.ConfigError, match=msg):
            config.check_disp(cfg)
        cfg["disp"][key] = prev
    p.write_text("clean:\n  fs_hzz: 50\n")
    with pytest.raises(config.ConfigError, match="did you mean 'fs_hz'"):
        config.load(str(p))


def test_values_types_duplicates_paths_and_samples_are_checked(tmp_path):
    p = tmp_path / "c.yaml"
    base = "output_dir: out\ndata:\n  velocity_range_kms: [1, 3]\n"
    cc = "cc:\n  fmin_hz: 1\n  fmax_hz: 4\n  maxlag_s: 5\n  segment_s: 20\n"
    for text, why in (
        (base + "data:\n  channel: DPZ\n", "key 'data' is given twice"),
        (base + "clean:\n  fs_hz: fifty\n", "clean.fs_hz must be finite numbers"),
        (base + "cc:\n  overlap: .nan\n", "cc.overlap must be finite numbers"),
        ("output_dir: out\ndata:\n  velocity_range_kms: [1, .inf]\n", "data.velocity_range_kms must be finite"),
    ):
        p.write_text(text)
        with pytest.raises(config.ConfigError, match=why):
            config.load(str(p))
    p.write_text("output_dir: out\ndata:\n  raw_dir: ''\n")
    with pytest.raises(config.ConfigError, match="data.raw_dir is empty"):
        config.load(str(p))
    p.write_text("output_dir: out\nplots:\n  relief: grids/relief.nc\n")
    assert config.load(str(p))["plots"]["relief"] == str(tmp_path / "grids" / "relief.nc")  # beside the file
    for old, new, why in (
        ("maxlag_s: 5", "maxlag_s: 0", "maxlag_s must be positive"),
        ("segment_s: 20", "segment_s: 20\n  substack_hours: 0", "divide 24"),  # was a division by zero
        ("segment_s: 20", "segment_s: 20\n  stack_method: pws", "stack_method must be robust or linear"),
    ):
        p.write_text(base + cc.replace(old, new))
        with pytest.raises(config.ConfigError, match=why):
            config.check_cc(config.load(str(p)))
    p.write_text(base + cc.replace("fmax_hz: 4", "fmax_hz: 1.04"))  # one frequency of a 20 s segment in the band
    cfg = config.load(str(p))
    config.check_cc(cfg)
    with pytest.raises(config.ConfigError, match="holds 1 frequencies"):
        config.check_samples(cfg, 10.0)
    with pytest.raises(config.ConfigError, match="shorter than one sample"):
        config.check_samples(dict(cfg, cc=dict(cfg["cc"], maxlag_s=0.01, fmax_hz=4)), 10.0)
    with pytest.raises(config.ConfigError, match="holds 2 frequencies"):  # both on the zero ends of the band taper
        config.check_samples(dict(cfg, cc=dict(cfg["cc"], fmax_hz=1.05)), 10.0)
    f = np.arange(11) * 0.05
    assert correlate.band_taper(f, 2, 4).tolist() == [0.0, 0.0]  # 0.1 and 0.15 Hz: a zero correlation
    assert correlate.band_taper(f, 2, 5)[1] > 0


def test_cleaned_day_file(tmp_path):
    rng = np.random.default_rng(1)
    x = rng.standard_normal((3, 1000)).astype(np.float32)
    ok = np.ones_like(x, bool)
    ok[1, 200:300] = False
    path = str(tmp_path / "d.h5")
    opt = dict(fs=10.0, response="none", prefilter_hz=[], response_sha1="", format=clean.DAY_FORMAT)
    clean.save_day(path, ["A", "B", "C"], x, ok, dict(opt, sources="abc"))
    names, y, ok2, attrs = clean.load_day(path, ["C", "B"])
    assert names == ["B", "C"] and (ok2 == ok[1:]).all() and (y[ok2] == x[1:][ok[1:]]).all() and (y[~ok2] == 0).all()
    assert attrs["fs"] == 10.0 and clean._reusable(path, opt, "abc")  # same settings and raw files: reused
    assert not clean._reusable(path, opt, "abd") and not clean._reusable(path, dict(opt, fs=20.0), "abc")
    assert not clean._reusable(path, dict(opt, prefilter_hz=[0.5, 10.0]), "abc")
    assert not clean._reusable(path, dict(opt, response_sha1="x"), "abc")
    clean.save_day(path, ["C", "A", "B"], x, ok, dict(opt, sources="abc"))  # not in alphabetical order (by hand)
    names, y, ok2, _ = clean.load_day(path)
    assert names == ["A", "B", "C"] and (ok2 == ok[[1, 2, 0]]).all() and (y[ok2] == x[[1, 2, 0]][ok2]).all()


def test_a_cleaned_day_is_read_again_when_its_stations_channels_or_responses_change(tmp_path):
    t0 = 86400.0
    day = lambda **kw: dict(_row("XX", "A", start=t0, end=2 * t0), **kw)  # noqa: E731
    recs = {"XX.A": [day()], "XX.B": [day(station="B")]}
    key = clean._sources(recs, ["XX.A", "XX.B"], t0, 10.0)
    renamed = {"XX.A": [day()], "XX.C": [day(station="B")]}  # the same file under another table name
    assert clean._sources(renamed, ["XX.A", "XX.C"], t0, 10.0) != key
    other = {"XX.A": [day(channel="DPN")], "XX.B": [day(station="B")]}  # another channel of a multi-channel file
    assert clean._sources(other, ["XX.A", "XX.B"], t0, 10.0) != key
    before = {"XX.A": [day(), day(file="g", start=t0 - 3600, end=t0 - 5)], "XX.B": [day(station="B")]}
    assert clean._sources(before, ["XX.A", "XX.B"], t0, 10.0) != key  # ends 5 s before the day: the low-pass reads it

    resp = tmp_path / "resp.xml"
    resp.write_text("a")
    cfg = {"clean": {"fs_hz": 10}, "data": {"response": str(resp)}, "cc": {"fmin_hz": 0.5, "fmax_hz": 4}}
    first = clean.settings(cfg)["response_sha1"]
    resp.write_text("b")  # an edited gain
    assert clean.settings(cfg)["response_sha1"] != first


def test_init_suggestions_and_written_file(tmp_path):
    rng = np.random.default_rng(3)
    table = {"S%d" % k: dict(lon=100 + 0.05 * a, lat=30 + 0.05 * b) for k, (a, b) in enumerate(rng.random((30, 2)))}
    sug, geom = init.suggest(table, [100.0, 250.0], (1.0, 3.0))
    v = {k: x for k, (x, _) in sug.items()}
    assert v["clean.fs_hz"] == 50  # the highest whole rate reachable from 100 and 250 Hz by integer factors
    assert v["cc.fmax_hz"] == 0.4 * 50  # Nyquist, with the anti-alias low-pass at 0.8 x Nyquist
    odd = {k: x for k, (x, _) in init.suggest(table, [12.34], (1.0, 3.0))[0].items()}
    assert odd["cc.fmax_hz"] == 4.93  # 0.4 x 12.34 = 4.936 rounded down: within the limit of check_fs
    config.check_fs(odd["clean.fs_hz"], odd["cc.fmax_hz"])
    with pytest.raises(ValueError, match="no common rate"):  # 12.345 Hz is no whole multiple of 10.123 Hz
        init.suggest(table, [10.123, 12.345], (1.0, 3.0))
    with pytest.raises(ValueError, match="too narrow"):  # records too coarse for the longest pair
        init.suggest(table, [1.0], (1.0, 3.0))
    assert v["cc.segment_s"] >= 2 * v["cc.maxlag_s"] and 0 < v["cc.fmin_hz"] < v["cc.fmax_hz"]
    path = tmp_path / "c.yaml"
    values = {"output_dir": str(tmp_path), "data.velocity_range_kms": [1.0, 3.0]}
    values.update(v)
    init.write(str(path), values, {k: r for k, (_, r) in sug.items()})
    cfg = config.load(str(path))
    assert cfg["clean"]["fs_hz"] == v["clean.fs_hz"] and cfg["data"]["velocity_range_kms"] == [1.0, 3.0]
    assert "lant init:" in path.read_text() and set(cfg) - {"_file"} == set(config.defaults())


@pytest.mark.parametrize("cores", [None, 3])
def test_init_cli_writes_requested_cores(tmp_path, monkeypatch, cores):
    import yaml

    from lant import cli, resources

    table = tmp_path / "stations.csv"
    table.write_text("network,station,longitude,latitude\nXX,A,100,30\nXX,B,100.1,30\n")
    path = tmp_path / "c.yaml"
    monkeypatch.setattr(resources, "usable_cpus", lambda: 4)
    monkeypatch.setattr(resources.os, "getloadavg", lambda: (1.0, 1.0, 1.0))

    def index(raw_dir, index_csv, n_cores, **kwargs):
        assert n_cores == (2 if cores is None else cores)
        return [_row("XX", s, end=4 * 3600.0) for s in ("A", "B")], []

    monkeypatch.setattr(records, "build_index", index)
    args = [
        "init",
        "-o",
        str(path),
        "--raw",
        str(tmp_path),
        "--stations",
        str(table),
        "--out",
        str(tmp_path / "out"),
        "--velocity",
        "1",
        "3",
    ]
    if cores is not None:
        args += ["--cores", str(cores)]
    assert cli.main(args) == 0
    expected = "auto" if cores is None else cores
    assert yaml.safe_load(path.read_text())["cores"] == expected
    assert config.load(str(path))["cores"] == expected


def test_init_reports_daily_station_counts_for_the_selected_deployment(tmp_path, monkeypatch, capsys):
    table = tmp_path / "stations.csv"
    table.write_text("network,station,longitude,latitude\nXX,A,100,30\nXX,B,100.1,30\nXX,C,100,30.1\n")
    day = records.DAY
    rows = [
        _row("XX", "A", start=0.0, end=day),  # an isolated day outside the deployment
        _row("XX", "A", start=3 * day, end=6 * day),
        _row("XX", "A", start=3 * day, end=4 * day),  # overlap: count A only once
        _row("XX", "B", start=3 * day, end=5 * day),
        _row("XX", "C", start=3 * day, end=3 * day + 3600),  # a partial day
        _row("XX", "C", cha="DPN", start=4 * day, end=6 * day),  # not a vertical record
        _row("XX", "D", start=3 * day, end=6 * day),  # not in the station table
    ]
    monkeypatch.setattr(records, "build_index", lambda *args, **kwargs: (rows, []))
    path = tmp_path / "c.yaml"
    init.run(str(path), str(tmp_path), str(table), str(tmp_path / "out"), (1.0, 3.0), n_cores=1)
    output = capsys.readouterr().out
    assert "selected deployment: stations with records per UTC day (estimated from record headers)" in output
    assert [line.strip() for line in output.splitlines() if " / " in line and line.endswith("stations")] == [
        "1970-01-04: 3 / 3 stations",
        "1970-01-05: 2 / 3 stations",
        "1970-01-06: 1 / 3 stations",
    ]
    cfg = config.load(str(path))
    assert str(cfg["data"]["start_date"]) == "1970-01-04" and str(cfg["data"]["end_date"]) == "1970-01-06"


def test_init_refuses_an_existing_file_and_a_wrong_velocity_range_before_reading(tmp_path):
    table = tmp_path / "stations.txt"
    table.write_text("XX.A 100 30\nXX.B 100.1 30\n")
    before = table.read_text()
    with pytest.raises(ValueError, match="exists"):  # -o the station table by mistake
        init.run(str(table), str(tmp_path), str(table), str(tmp_path / "out"), (1.0, 3.0))
    assert table.read_text() == before
    for v in ((3.0, 1.0), (0.0, 3.0)):
        with pytest.raises(ValueError, match="SLOW < FAST"):
            init.run(str(tmp_path / "c.yaml"), str(tmp_path), str(table), str(tmp_path / "out"), v)
    assert not (tmp_path / "out").exists()  # nothing read or written


def test_example_configuration_is_complete_and_valid():
    import os

    path = os.path.join(os.path.dirname(__file__), "..", "examples", "example.yaml")
    import yaml

    with open(path) as fh:
        example = yaml.safe_load(fh)
    defaults = config.defaults()
    assert example.keys() == defaults.keys()
    for key, values in defaults.items():
        if isinstance(values, dict):
            assert example[key].keys() == values.keys()
    cfg = config.load(path)
    assert set(cfg) - {"_file"} == set(defaults)
    for check in (config.check_clean, config.check_cc, config.check_disp, config.check_inv):
        check(cfg)


def test_a_step_logs_its_errors_and_traceback_and_keeps_its_constants(tmp_path):
    import sys

    from lant.step import Step

    cfg = {"output_dir": str(tmp_path), "_file": "my.yaml", "data": {}, "disp": {"reference": "fj"}}
    with pytest.raises(ValueError) as e:
        with Step(cfg, "3_disp", ["data"]):
            print("a warning", file=sys.stderr)
            assert sys.stderr.encoding and sys.stderr.isatty() in (True, False)  # the stream's own attributes
            float("")
    log = (tmp_path / "3_disp" / "log.txt").read_text()
    assert "a warning" in log and "STOPPED" in log and "Traceback" in log and 'float("")' in log
    assert e.value.lant_log == str(tmp_path / "3_disp" / "log.txt")
    with Step(cfg, "3_disp", ["data"]):  # a second run: below a dividing line
        pass
    runs = (tmp_path / "3_disp" / "log.txt").read_text().split("=" * 116)
    assert len(runs) == 2 and "STOPPED" in runs[0] and "done in" in runs[1] and "STOPPED" not in runs[1]
    with Step(cfg, "4_inv", ["data"]) as s:
        s.constant("grid margin (cells)", 3, "nodes beyond the stations")
    assert "constants:\n  grid margin (cells):\n    value: 3" in (tmp_path / "4_inv" / "params.yaml").read_text()


def test_a_result_is_used_only_after_its_steps_finished_in_order_with_the_present_settings(tmp_path):
    from lant.step import Step, StepError, need

    data = dict.fromkeys(["raw_dir", "station_file", "channel", "response", "start_date", "end_date"])
    cfg = {"output_dir": str(tmp_path), "_file": "c.yaml", "data": dict(data, exclude_stations=[]), "clean": {}}
    cfg["cc"] = {"fmax_hz": 4.0}

    def run(folder, sec, fail=False):
        with Step(cfg, folder, ["data", sec]) as s:
            open(s.path("result"), "w").close()
            if fail:
                raise ValueError("stop")

    run("1_clean", "clean")
    run("2_cc", "cc")
    assert need(cfg, "2_cc", "result").endswith("result")
    with pytest.raises(ValueError):
        run("2_cc", "cc", fail=True)  # stopped: its old results stay, but are not used
    with pytest.raises(StepError, match="last `lant cc` did not finish"):
        need(cfg, "2_cc", "result")
    run("2_cc", "cc")
    cfg["cc"]["fmax_hz"] = 5.0
    with pytest.raises(StepError, match="cc.fmax_hz changed since `lant cc` ran"):
        need(cfg, "2_cc", "result")
    cfg["cc"]["fmax_hz"] = 4.0
    cfg["data"]["channel"] = "*N"  # an input of lant clean: checked when the result of cc is used
    with pytest.raises(StepError, match="data.channel changed since `lant clean` ran"):
        need(cfg, "2_cc", "result")
    run("1_clean", "clean")
    with pytest.raises(StepError, match="`lant clean` ran after the steps that use its results"):
        need(cfg, "2_cc", "result")
    run("2_cc", "cc")
    assert need(cfg, "2_cc", "result")
    import yaml

    rec = yaml.safe_load((tmp_path / "2_cc" / "params.yaml").read_text())  # where its inputs came from
    clean_rec = yaml.safe_load((tmp_path / "1_clean" / "params.yaml").read_text())
    assert rec["upstream"] == {"1_clean": clean_rec["finished"]} and rec["environment"]["numpy"] == np.__version__


def test_summary_lines_align_their_values():
    from lant.step import summary_text

    text = summary_text({"pairs": 12, "reasons": {"path_short": 3}, "Vs range (km/s)": [0.5, 2.9]})
    lines = text.splitlines()
    assert lines[1] == "reasons:" and "path short:" in lines[2] and lines[3].endswith("0.5-2.9")
    assert len({line.index(v) for line, v in ((lines[0], "12"), (lines[2], "3"), (lines[3], "0.5"))}) == 1


def test_inversion_records_keep_only_the_given_periods():
    from lant.inversion import project as P

    rows = [("A", "B", 2.0, 0.5, 1.0, 1.0, 2.0, 2.0, 2.1), ("A", "C", 2.0, 0.5, 1.0, 1.0, 3.0, 3.0, 2.2)]
    rows += [("A", "B", 4.0, 0.25, 1.0, 1.0, 2.0, 2.0, 1.5), ("A", "B", 2.2, 1 / 2.2, 1.0, 1.0, 2.0, 2.0, 2.0)]
    names = ("frequency_hz", "period_s", "lat1", "lon1", "lat2", "lon2", "c_kms")
    dtype = [("sta1", "U8"), ("sta2", "U8")] + [(n, float) for n in names]
    tab = np.array(rows, dtype=dtype)
    recs, periods, merged = P.records(tab)  # 2.2 Hz is not on the inversion grid
    assert periods == {"phase": [0.25, 0.5]} and merged == 0
    recs, periods, _ = P.records(tab, only={"phase": {0.5}})
    assert periods == {"phase": [0.5]} and len(recs) == 2
    assert all(set(r["values"]) == {("phase", 0.5)} for r in recs)

    rows = [
        ("A", "C", 2.0, 0.5, 1.0, 1.0, 3.0, 3.0, 2.0),
        ("B", "C", 2.0, 0.5, 1.0, 1.0, 3.0, 3.0, 2.4),
    ]  # A, B: one place
    for order in (rows, rows[::-1]):  # the same whatever the order of the rows
        recs, _, merged = P.records(np.array(order, dtype=dtype))
        assert merged == 1 and len(recs) == 1 and np.isclose(recs[0]["values"][("phase", 0.5)], 2.2)


def test_node_model_from_lant_csv_or_two_columns(tmp_path):
    from lant.inversion.start_model import read_node_model

    (tmp_path / "a.csv").write_text("depth_km,vs_kms\n0.0000,1.5\n0.2000,2.0\n")
    (tmp_path / "b.txt").write_text("# model\n0 1.5\n0.2 2.0\n")
    for name in ("a.csv", "b.txt"):
        z, vs = read_node_model(str(tmp_path / name))
        assert np.allclose(z, [0, 0.2]) and np.allclose(vs, [1.5, 2.0])
    (tmp_path / "c.txt").write_text("0.1 1.5\n0.2 2.0\n")
    with pytest.raises(ValueError):
        read_node_model(str(tmp_path / "c.txt"))


def test_sections_of_an_areal_and_a_line_array():
    """Two sections for an areal array (line=False), one along the principal direction for a line array."""
    from lant.plotting import maps

    rng = np.random.default_rng(0)
    g = np.arange(6) * 0.01
    X, Y = np.meshgrid(g, g)
    grid = {"S%d" % k: {"lon": 100 + x, "lat": 30 + y} for k, (x, y) in enumerate(zip(X.ravel(), Y.ravel()))}
    t = np.arange(40) * 0.001
    line = {"L%d" % k: {"lon": 100 + v + rng.uniform(-2e-4, 2e-4), "lat": 30 - 0.5 * v} for k, v in enumerate(t)}
    assert [s[0] for s in maps.section_lines(grid, line=False)] == ["A", "B"]
    assert len(maps.section_lines(line, line=False)) == 2
    ((name, a, b),) = maps.section_lines(line, line=True)
    assert name == "A" and a[0] < b[0] and b[1] < a[1]  # west to east along the line


def test_stations_on_a_straight_line_have_no_hull():
    from lant.plotting import maps

    with pytest.raises(config.ConfigError, match="data.array: line"):
        maps.hull_ring([100.0, 100.01, 100.02], [30.0, 30.01, 30.02])


def test_a_line_array_checkerboard_follows_its_line():
    """With data.array = line (line=True), even a line with stations offset from it gets one section along the
    line and a checkerboard varying along it with the full amplitude."""
    from lant.inversion import project as P
    from lant.plotting import maps

    rng = np.random.default_rng(1)
    v = np.arange(100) * 0.03 / 111.2  # 30 m apart, north-south
    line = {"L%d" % k: {"lon": 100 + rng.uniform(-7e-4, 7e-4), "lat": 30 + y} for k, y in enumerate(v)}
    assert len(maps.section_lines(line, line=False)) == 2
    (ln,) = maps.section_lines(line, line=True)
    g = dict(nx=40, ny=6, goxd=30 + v[-1] + 0.002, gozd=100 - 0.004, dvxd=0.15 / P.KM_PER_DEG, dvzd=0.0016)
    pat = P.checker_pattern(g, 0.5, 0.1, ln)
    assert pat.shape == (6, 40)
    assert np.isclose(np.abs(pat).max(), 0.1, atol=0.005)
    assert np.allclose(pat[0], pat[-1], atol=0.02)  # nearly the same across the line


def test_grid_nodes_follow_dsurftomo_and_reach_as_far_beyond_the_stations_on_every_side():
    """(goxd, gozd) is DSurfTomo's first inner node (index 1, as model_lines writes it): the checkerboard and the
    true models put their values where the forward modelling reads them, and the inner nodes reach MARGIN_CELLS
    cells beyond the stations on all four sides."""
    from lant.inversion import project as P

    pts = [(30.0, 100.0), (30.013, 100.021), (30.004, 100.009)]
    g = P.grid(pts, 0.25)
    lat, lon = P.node_coords(g)
    assert lat[1] == g["goxd"] and lon[1] == g["gozd"]
    cells = np.array(
        [
            (lat[1] - 30.013) / g["dvxd"],  # north
            (30.0 - lat[-2]) / g["dvxd"],  # south
            (100.0 - lon[1]) / g["dvzd"],  # west
            (lon[-2] - 100.021) / g["dvzd"],  # east
        ]
    )
    assert np.all(cells >= P.MARGIN_CELLS - 1e-6) and np.all(cells < P.MARGIN_CELLS + 1)


def test_checker_keeps_the_true_and_recovered_model(tmp_path):
    """lant checker's model.csv: true and recovered dVs (% of the starting model) and DWS of every inverted node;
    recovery.csv per depth from the nodes with data: a pattern recovered at half its amplitude has slope 0.5."""
    from lant.inversion import checker

    lon, lat, dep = (a.ravel() for a in np.meshgrid([100.0, 100.01, 100.02], [30.0, 30.01], [0.0, 0.5]))
    z, vs1d = np.array([0.0, 0.5]), np.array([1.0, 2.0])
    pat = np.sin(lon * 300.0) * np.cos(lat * 200.0)
    b = np.interp(dep, z, vs1d)
    for name, a in (("Vs_model.real", 0.1), ("DSurfTomo.inSyn.dat", 0.05)):
        np.savetxt(tmp_path / name, np.c_[lon, lat, dep, b * (1 + a * pat)])
    np.savetxt(tmp_path / "dws.txt", np.c_[lon, lat, dep, np.where(dep > 0, 1.0, 0.0)])
    m = checker.model_rows(str(tmp_path), z, vs1d)
    assert np.allclose(m[:, 3], 10 * pat) and np.allclose(m[:, 4], 5 * pat)
    rec = checker.recovery(m)
    assert rec[0, 1] == 0 and np.isnan(rec[0, 2])  # no data at 0 km
    assert rec[1, 1] == 6 and np.isclose(rec[1, 2], 1.0) and np.isclose(rec[1, 3], 0.5)


def test_the_checkerboard_leaves_the_fixed_nodes_and_has_at_least_two_nodes_per_cell():
    from lant.inversion import checker
    from lant.inversion import project as P

    assert checker.folder(1.5, None) == "5_checker_1.5km"
    assert checker.folder(1.5, 0.3) == "5_checker_1.5km_flip0.3km"
    g = P.grid([(30.0, 100.0), (30.02, 100.02)], 0.25)
    z = np.array([0.0, 0.2, 0.5, 1.0])
    with pytest.raises(config.ConfigError, match="at least twice the grid spacing"):
        checker.true_pattern(g, z, 0.25, 0.1)  # sin(pi x / s) = 0 at every node x = n s
    pattern, sign = checker.true_pattern(g, z, 0.5, 0.1, flip=0.3)
    assert not pattern[[0, -1]].any() and not pattern[:, [0, -1]].any()  # the outer boundary stays
    assert np.abs(pattern[1:-1, 1:-1]).max() > 0.09 and list(sign) == [1, 1, -1, 0]  # and the half-space


def test_tables_with_an_empty_column_or_one_row(tmp_path):
    from lant.inversion.run import read_table

    p = tmp_path / "dispersion.csv"
    p.write_text("sta1,sta2,frequency_hz,c_kms,u_kms\n001,002,2.0,1.5,\n")  # one row; no group velocity at all
    t = read_table(str(p))
    assert t.shape == (1,) and t["sta1"][0] == "001" and np.isnan(t["u_kms"][0]) and t["c_kms"][0] == 1.5
    p = tmp_path / "start_fit.csv"
    p.write_text("period_s,velocity,pairs,v_average_kms,v_start_model_kms\n0.5,phase,9,1.5,\n0.25,phase,8,1.2,\n")
    t = read_table(str(p), ("velocity",))  # inv.start_model_file given: no prediction
    assert list(t["velocity"]) == ["phase", "phase"] and np.isnan(t["v_start_model_kms"]).all()


def test_round_frequencies_and_depths():
    """Measurement frequencies: steps of a tenth of the lower end of each 1-2-5 segment; inversion frequencies: every
    fifth of them; depth nodes 1-2-5 steps and then 1, 1.5, 2, 3, 4, 5, 7.5 x 10^k."""
    from lant import disp_run
    from lant.config import defaults
    from lant.inversion import project as P
    from lant.inversion.start_model import depth_nodes
    from lant.signal import grid_freqs, grid_step, on_grid

    cfg = defaults()
    cfg["disp"].update(fmin_hz=1.0, fmax_hz=10.0)

    class Quiet:
        def derive(self, key, value, rule):
            return value

    f = disp_run.measurement_band(cfg, Quiet())
    assert len(f) == 36 and list(f[[0, 9, 10, 11, 24, 25, 26, 34, 35]]) == [1, 1.9, 2, 2.2, 4.8, 5, 5.5, 9.5, 10]
    assert list(f[on_grid(f, P.INV_EVERY)]) == [1, 1.5, 2, 3, 4, 5, 7.5, 10]
    assert np.allclose(grid_freqs(0.12, 0.3), np.r_[np.arange(12, 20), np.arange(20, 31, 2)] / 100)
    assert np.allclose(grid_step(np.array([1.0, 1.9, 2.0, 9.5, 10.0])), [0.1, 0.1, 0.2, 0.5, 1.0])
    z = depth_nodes(np.array([[0.08, 0.8], [1.5, 0.9]]))  # wavelengths 0.064 and 1.35 km
    assert list(z) == [0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.75]


def test_the_1d_starting_model_of_group_velocities_increases_with_depth():
    """Average group velocities of the areal example with structures (part 2): from a uniform start the 1-D inversion
    ended in a fast lid (2.9 km/s) over a slow half-space (0.65 km/s), whose slowest root fitted the 0.70 km/s at
    10-14 Hz only to +11 %; from the wavelength-depth start the model increases with depth and fits within 5 %."""
    from lant.inversion.start_model import invert1d

    T = np.array([0.071429, 0.1, 0.133333, 0.2, 0.25, 0.333333, 0.5, 0.666667, 0.769231])
    u = np.array([0.70508, 0.69251, 0.69619, 0.86924, 0.93919, 1.13071, 1.44985, 1.65101, 1.71816])
    z = np.array([0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.75])
    vs, pred, _ = invert1d(T, u, z, log=lambda s: None, group=True)
    assert (
        np.all(vs[1:-1] > 0.95 * vs[:-2]) and vs[-1] > 2 * vs[0] and np.max(np.abs(pred / u - 1)) < 0.05
    )  # no fast lid


def test_start_model_regularization_is_independent_of_velocity_scale_and_sample_count(monkeypatch):
    from lant.inversion import start_model

    def velocity(z, vs, periods, group, vp_vs=0.0):
        sensitivity = np.exp(-z / z[-1] / periods[:, None])
        return (sensitivity @ vs) / sensitivity.sum(axis=1)

    monkeypatch.setattr(start_model, "velocity", velocity)
    depths = np.array([0.0, 0.05, 0.1, 0.2, 0.4])
    periods = np.array([0.08, 0.15, 0.25, 0.4])
    observed = velocity(depths, np.array([0.8, 1.3, 1.3, 2.1, 2.5]), periods, False)
    vs, _, _ = start_model.invert1d(periods, observed, depths)
    doubled, _, _ = start_model.invert1d(np.repeat(periods, 2), 2 * np.repeat(observed, 2), 2 * depths)
    np.testing.assert_allclose(doubled / 2, vs, rtol=1e-10)


def test_correlation_figure_bands_and_bins():
    """Sub-bands cut at the periods on 1-2-5 inside the correlation band, periods below 0.5 s in one band (a piece
    narrower than 1.5 left out); distance bins of the station spacing rounded to 1-2-5, doubled until at most 250;
    lags to 20 periods or the slowest arrival at the longest distance, distances to where the slowest velocity gets
    in that lag."""
    from lant.plotting.cc_figures import bands, bin_width, window

    assert bands(0.1, 20.0) == [(0.1, 0.2), (0.2, 0.5), (0.5, 1), (1, 2), (2, 20)]
    assert bands(0.5, 20.0) == [(0.5, 1), (1, 2), (2, 20)]
    assert bands(0.3, 25.0) == [(0.3, 0.5), (0.5, 1), (1, 2), (2, 25)]
    assert bands(0.45, 8.0) == [(0.5, 1), (1, 2), (2, 8)]
    assert bands(1.0, 1.4) == [(1.0, 1.4)]  # too narrow to cut
    assert bin_width(0.13, 15.0) == 0.1 and bin_width(0.018, 3.5) == 0.02 and bin_width(0.01, 15.0) == 0.1
    assert window((5, 10), 15.6, 1.0, 70) == (5.0, 5.0) and window((1, 2), 15.6, 1.0, 70) == (20.0, 15.6)
    assert window((0.1, 0.2), 15.6, 1.0, 15) == (15, 15.0)


def test_moved_instruments_are_one_station_per_place_and_time(tmp_path):
    p = tmp_path / "a.csv"
    p.write_text(
        "net,sta,lon,lat,start,end\n"
        "XX,A,100.0,30.0,2026-09-20,\n"
        "XX,A,100.1,30.0,2026-09-15,2026-09-18T12:00:00\n"
        "XX,B,100.0,30.1,,\n"
    )
    t = stations.read_table(str(p))
    assert sorted(t) == ["XX.A@1", "XX.A@2", "XX.B"]  # @1, @2 in time order
    assert t["XX.A@1"]["lon"] == 100.1 and t["XX.A@2"]["end"] == np.inf and t["XX.B"]["start"] == -np.inf
    p.write_text("net,sta,lon,lat,start,end\nXX,A,100,30,2026-09-15,2026-09-18\nXX,A,100.1,30,2026-09-17,\n")
    with pytest.raises(stations.StationError, match="overlap"):
        stations.read_table(str(p))
    p.write_text("net,sta,lon,lat,start,end\nXX,A,100,30,2026-09-18,2026-09-15\n")  # the dates swapped
    with pytest.raises(stations.StationError, match="line 2: start is not before end"):
        stations.read_table(str(p))
    p.write_text("net,sta,lon,lat,start,end\nXX,A,100,30,1970-01-01,1970-01-02\nXX,A,100,30,,1970-01-01\n")
    assert sorted(stations.read_table(str(p))) == ["XX.A@1", "XX.A@2"]  # 1970-01-01 (time 0) was taken for no time

    day = 86400.0
    rows = [_row("XX", "A", start=0.0, end=10 * day), _row("XX", "B", start=0.0, end=10 * day)]
    table = {
        "XX.A@1": dict(network="XX", station="A", start=day, end=3 * day),
        "XX.A@2": dict(network="XX", station="A", start=5 * day, end=np.inf),
        "XX.B": dict(network="XX", station="B"),
    }
    found, notes = records.match(rows, table, "*Z")
    assert [(r["start"], r["end"]) for r in found["XX.A@1"]] == [(day, 3 * day)]
    assert [(r["start"], r["end"]) for r in found["XX.A@2"]] == [(5 * day, 10 * day)]
    assert found["XX.B"] == [rows[1]] and "1 station with records outside" in " ".join(notes)
    assert "XX.A (72.0 h)" in " ".join(notes)


def test_index_relative_path_and_outside_summary(tmp_path, monkeypatch):
    raw = tmp_path / "raw"
    raw.mkdir()
    fs, t0 = 20.0, 1.7e9 - (1.7e9 % 86400)
    _mseed(raw / "a.mseed", "A", np.random.default_rng(0).standard_normal(int(600 * fs)), fs, t0)
    (raw / "PAR.INI").write_text("cfg")
    idx = str(tmp_path / "out" / "record_index.csv")
    monkeypatch.chdir(tmp_path)
    records.build_index("raw", idx, 1, log=lambda s: None)
    msgs = []
    rows2, bad2 = records.build_index(str(raw), idx, 1, log=msgs.append)
    assert len(rows2) == 1 and len(bad2) == 1 and "0 to read" in msgs[0]

    # Outside summary: ignore < 0.001 h dust, and summarize > 5 stations into one line with "...".
    rows = [_row("XX", "S%d" % k, start=0.0, end=10000.0) for k in range(7)]
    table = {
        "XX.S%d" % k: dict(network="XX", station="S%d" % k, start=0.0, end=10000.0 if k == 0 else 5000.0)
        for k in range(7)
    }
    rows[0]["end"] = 10001.0  # 1 s (< 0.001 h) dust
    _, notes = records.match(rows, table, "*Z")
    assert len(notes) == 1 and "6 stations with records outside" in notes[0] and notes[0].endswith(" ...")
    assert "XX.S0" not in notes[0]


def test_station_day_only_within_the_station_time(tmp_path):
    fs, t0 = 20.0, 1.7e9 - (1.7e9 % 86400)
    _mseed(tmp_path / "a.mseed", "A", np.random.default_rng(0).standard_normal(int(7200 * fs)), fs, t0)
    rows, _ = records.build_index(str(tmp_path), str(tmp_path / "index.csv"), 1, log=lambda s: None)
    found, _ = records.match(rows, {"XX.A": dict(network="XX", station="A", start=t0 + 3600, end=np.inf)}, "*Z")
    y, ok = records.read_day(found["XX.A"], t0, 5.0)
    assert not ok[: 3600 * 5].any() and (y[: 3600 * 5] == 0).all()  # before the start: nothing
    assert ok[(3600 + 10) * 5 : (7200 - 10) * 5].all() and not ok[(3600 + 9) * 5]  # the guard of 10 s at the start


def test_init_substack_from_the_hours_pairs_recorded_together():
    h = 3600.0
    recs = {
        "A": [dict(start=0.0, end=96 * h)],  # 4 days
        "B": [dict(start=0.0, end=96 * h)],
        "C": [dict(start=82 * h, end=200 * h)],  # 14 h with A and B: 4-h sub-stacks give it 3
        "D": [dict(start=95 * h, end=96 * h)],  # 1 h: cannot give 3 sub-stacks of an hour
    }
    names = sorted(recs)
    common, per_day = init.common_hours(recs, names)
    assert common[0, 1] == 96 and common[0, 2] == 14 and common[0, 3] == 1 and common[2, 3] == 1
    assert per_day == {0: 2, 1: 2, 2: 2, 3: 4, 4: 1, 5: 1, 6: 1, 7: 1, 8: 1}
    sub, rule, table = init.substack(common, per_day, nlag=101)
    assert sub == 2 and "median pair recorded together for 8 h" in rule  # hours 96, 14, 14, 1, 1, 1
    assert table[0][:2] == (24, 5) and table[4][:2] == (4, 3)  # 24 h: all but A-B; 4 h: the 1-h pairs
    assert init.deployment({0: 160, 2300: 5, 2301: 6, 2302: 6}) == (0, 0)
    assert init.deployment({0: 160, 2300: 100, 2301: 100}) == (2300, 2301)
    assert "1970-01-01 (1 station); 1970-01-03 to 1970-01-04 (2 days, 2-3 stations)" == init.day_runs(
        {0: 1, 2: 2, 3: 3}
    )


def test_round_derived_parameters_and_clean_path_periods():
    from lant import disp_run, geo
    from lant.plotting import inv_figures

    assert geo.round_step(0.85, "down") == 0.8
    assert geo.round_step(4.619, "up") == 5.0
    assert geo.round_step(1.27, "down") == 1.2

    rng = np.random.default_rng(3)
    table = {"S%d" % k: dict(lon=100 + 0.05 * a, lat=30 + 0.05 * b) for k, (a, b) in enumerate(rng.random((30, 2)))}
    sug, _ = init.suggest(table, [100.0, 250.0], (1.0, 3.0))
    assert sug["cc.maxlag_s"][0] in (10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 75.0)
    assert sug["cc.segment_s"][0] in (30.0, 40.0, 50.0, 75.0, 100.0, 150.0)

    cfg = config.defaults()
    cfg["cc"].update(fmin_hz=1.0, fmax_hz=20.0)
    derived = {}

    class Rec:
        def derive(self, key, value, rule):
            derived[key] = value
            return value

    f = disp_run.measurement_band(cfg, Rec())
    assert derived["disp.fmin_hz"] == float(f[0]) == 1.6
    assert derived["disp.fmax_hz"] == float(f[-1]) == 14.0

    periods = [0.1, 0.133333, 0.2, 0.25, 0.333333, 0.5, 0.666667, 1.0, 1.333333]
    ks = np.arange(1, len(periods) + 1)
    picked = [periods[k - 1] for k in inv_figures._pick_periods(ks, periods)]
    assert picked == [0.1, 0.5, 1.0]


def test_plots_sections_relief_env_and_cli_cores(monkeypatch, tmp_path):
    from lant import cli
    from lant.plotting import gmt

    cfg = config.defaults()
    cfg["output_dir"] = str(tmp_path)
    cfg["plots"]["sections"] = False
    config.check_inv(cfg)
    cfg["plots"]["sections"] = "no"
    with pytest.raises(config.ConfigError, match="plots.sections"):
        config.check_inv(cfg)

    monkeypatch.delenv("LANT_RELIEF", raising=False)
    assert gmt.relief_source("auto") == "@earth_relief_03s"
    monkeypatch.setenv("LANT_RELIEF", "/tmp/local_relief.nc")
    assert gmt.relief_source("auto") == "/tmp/local_relief.nc"
    assert gmt.relief_source(None) is None

    assert cli.main(["inv", "-c", str(tmp_path / "missing.yaml"), "--cores", "0"]) == 1


def test_fragmented_index_collapse_inversion_freqs_and_period_fmt(tmp_path):
    from unittest.mock import patch

    import obspy

    from lant import records
    from lant.inversion import project as P
    from lant.plotting import cc_figures

    # 1. Fragmented miniSEED collapsing in build_index
    t0 = obspy.UTCDateTime("2026-01-01T00:00:00")
    st = obspy.Stream(
        [
            obspy.Trace(
                np.zeros(10),
                header=dict(network="AA", station="S1", channel="BHZ", sampling_rate=10.0, starttime=t0 + 10 * k),
            )
            for k in range(60)
        ]
    )
    extra = obspy.Stream(
        [
            obspy.Trace(
                np.zeros(10),
                header=dict(network="BB", station="EXTRA", channel="BHZ", sampling_rate=10.0, starttime=t0 + 10 * k),
            )
            for k in range(60)
        ]
    )
    f1, f2 = tmp_path / "s1.mseed", tmp_path / "extra.mseed"
    f1.write_bytes(b"x")
    f2.write_bytes(b"x")

    def fake_read(p, **kw):
        return st if str(p).endswith("s1.mseed") else extra

    table = {"AA.S1": dict(network="AA", station="S1", lon=100.0, lat=30.0)}
    with patch("lant.records.read_quiet", side_effect=fake_read):
        rows, _ = records.build_index(str(tmp_path), str(tmp_path / "idx.csv"), table=table, channel="*Z")
    s1_rows = [r for r in rows if r["station"] == "S1"]
    ex_rows = [r for r in rows if r["station"] == "EXTRA"]
    assert len(s1_rows) == 1 and len(ex_rows) == 1  # collapsed to 1 UTC-hour row and 1 summary row

    # 2. inversion_freqs endpoint anchoring
    f_all = np.array([0.48, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 5.5, 6.0, 6.5, 7.0])
    got = P.inversion_freqs(f_all)
    assert 0.5 in got and 5.0 in got and 7.0 in got and 0.48 not in got
    assert list(P.inversion_freqs([2.0, 2.2, 4.0])) == [2.0, 4.0]
    # frequencies from periods written to 6 decimals (1 / 0.333333 = 3.000003 Hz) stay on the grid
    t = np.round(1 / np.array([0.48, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0]), 6)
    assert np.allclose(P.inversion_freqs(1 / t), [0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 7], rtol=1e-5)

    # 3. clean period formatting
    assert cc_figures._fmt_period(1.0 / 0.3) == "3.3"
    assert cc_figures._fmt_period(2.0) == "2"


def test_slice_depths_include_deepest_inverted_node():
    """The depths drawn are those of the inverted nodes (vs_model.csv's last depth, the fixed half-space, is left out
    before): the deepest of them is drawn."""
    from lant.config import defaults
    from lant.plotting import inv_figures

    dep = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0, 1.5, 2.0])
    assert inv_figures.slice_depths(defaults(), dep) == list(dep)


def _kill_self():
    import os
    import signal

    os.kill(os.getpid(), signal.SIGKILL)


def _sleep(t):
    import time

    time.sleep(t)
    return t


def test_worker_processes_lost_or_stopped():
    """A worker killed (out of memory) left multiprocessing.Pool waiting for its task for ever; an error in the main
    process now stops the workers at once."""
    import multiprocessing
    import time
    from concurrent.futures.process import BrokenProcessPool

    from lant import resources

    with pytest.raises(RuntimeError, match="worker process died") as err:
        with resources.processes(2) as ex:
            ex.submit(_kill_self).result(timeout=60)
    assert isinstance(err.value.__cause__, BrokenProcessPool)
    t = time.time()
    with pytest.raises(RuntimeError, match="stop"):
        with resources.processes(2) as ex:
            futures = [ex.submit(_sleep, 30) for _ in range(4)]
            time.sleep(0.5)
            raise RuntimeError("stop")
    assert time.time() - t < 10 and len(futures) == 4  # not the 30 s of the tasks
    time.sleep(0.5)
    assert not multiprocessing.active_children()


def test_sigterm_stops_like_an_interrupt(monkeypatch, tmp_path):
    import os
    import signal

    from lant import cli

    def run(a):
        os.kill(os.getpid(), signal.SIGTERM)
        raise AssertionError("not stopped")

    before = signal.getsignal(signal.SIGTERM), signal.getsignal(signal.SIGHUP)
    monkeypatch.setattr(cli, "_run", run)
    try:
        assert cli.main(["check"]) == 128 + signal.SIGTERM
    finally:
        signal.signal(signal.SIGTERM, before[0])
        signal.signal(signal.SIGHUP, before[1])


def test_whole_numbers_lists_and_dates_of_the_configuration(tmp_path):
    import datetime

    p = tmp_path / "c.yaml"
    for text, why in (
        ("cc:\n  substack_hours: 2.9\n", "cc.substack_hours must be whole"),  # was taken as 2
        ("inv:\n  iterations: null\n", "inv.iterations must be finite numbers"),
        ("inv:\n  depths_km: 1.0\n", "inv.depths_km must be finite numbers"),
        ("data:\n  start_date: '2024-1-1'\n", "data.start_date must be a day"),  # lant cc compared it as text
        ("data:\n  start_date: 2024-01-05\n  end_date: 2024-01-01\n", "after"),
        ("plots:\n  relief: false\n", "plots.relief"),  # was read as a file named False
    ):
        p.write_text("output_dir: out\n" + text)
        with pytest.raises(config.ConfigError, match=why):
            config.load(str(p))
    p.write_text("output_dir: out\ndata:\n  start_date: '2024-01-01'\n  end_date: 2024-01-03\n")
    d = config.load(str(p))["data"]
    assert d["start_date"] == datetime.date(2024, 1, 1) and d["end_date"] == datetime.date(2024, 1, 3)


def test_progress_past_the_99th_iteration():
    """DSurfTomo's I2 prints ** from the 100th iteration; the progress lines took the number from it."""
    from lant.inversion.run import Progress

    said = []
    p = Progress(said.append)
    for _ in range(100):
        p.write("computing sensitivity matrix...\n")
    p.write("**th iteration...\n mean,std_devs and rms of residual after weighting:   1.0  2.0  3.0\n")
    assert said[-1].startswith("  iteration 100: residuals")


def test_a_day_cut_into_many_overlapping_records_merges_in_one_pass():
    """Identical overlaps are joined and differing ones become gaps, as Stream.merge; 20 000 records of 1 s take
    well under a second (Stream.merge copies the growing trace at every join: minutes)."""
    import time

    import obspy

    fs, t0 = 20.0, 1.7e9 - (1.7e9 % 86400)
    x = np.arange(20000 * 20 + 40, dtype=np.float64)
    head = dict(network="XX", station="A", location="", channel="DPZ", sampling_rate=fs)
    traces = [obspy.Trace(x[20 * i : 20 * i + 22].copy(), dict(head, starttime=obspy.UTCDateTime(t0 + i))) for i in
              range(20000)]  # fmt: skip
    traces[100].data[-1] += 1  # a disagreeing sample in the overlap of records 100 and 101
    start = time.time()
    pieces = records.merge_on_grid(traces, t0, fs)
    assert time.time() - start < 5
    assert [(round(p.stats.starttime.timestamp - t0, 3), p.stats.npts) for p in pieces] == [(0, 2020), (101.1, 397980)]
    assert np.array_equal(pieces[1].data, x[2022:400002])
