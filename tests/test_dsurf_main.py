"""DSurfTomo's main program in Python: outputs and the synthetic branch (the identity with the native binary was
shown with comparison tools kept outside the repository)."""

import io

import numpy as np
import pytest

pytest.importorskip("numba")
from lant.inversion import dsurf_input, dsurf_main  # noqa: E402
from tests.test_dsurf_forward import uniform_kernels, write_project  # noqa: E402


def project(tmp_path, iterations=2, synthetic=False):
    folder = write_project(tmp_path / "p")
    text = (
        (folder / "DSurfTomo.in")
        .read_text()
        .replace("1                                c: iterations", "%d c" % iterations)
    )
    if synthetic:
        text = text.replace("0                                c: synthetic flag", "1 c")
        model = (folder / "MOD").read_text().splitlines()
        (folder / "MOD.true").write_text("\n".join(model[1:]) + "\n")
    (folder / "DSurfTomo.in").write_text(text)
    return folder


def fake_kernels(folder):
    p = dsurf_input.read_project(folder)

    def kernels(depths, vs):
        k = uniform_kernels(p, phase=2.0)
        k.phase = k.phase + 0.1 * (vs[0] - 2.0)[None]  # depends on the model, so iterations change
        return k

    return kernels


def test_writes_native_files_and_log_lines(tmp_path):
    folder = project(tmp_path)
    screen = io.StringIO()
    timings = dsurf_main.run(folder, "DSurfTomo.in", kernels=fake_kernels(folder), screen=screen)
    assert len(timings) == 2 and {"senk", "traveltime", "lsmr"} <= set(timings[0])
    names = {p.name for p in folder.iterdir()}
    assert {"DSurfTomo.inMeasure.dat", "DSurfTomo.inMeasure.dat.iter001", "DSurfTomo.inMeasure.dat.iter002"} <= names
    assert {"residualFirst.dat", "residualLast.dat", "DSurfTomo.in.log"} <= names
    rows = (folder / "DSurfTomo.inMeasure.dat").read_text().splitlines()
    assert len(rows) == 5 * 6 * 3 and len(rows[0]) == 40
    log = (folder / "DSurfTomo.in.log").read_text()
    assert log.count("mean,std_devs and rms of residual:") == 3 and "Maximum and Average DWS values:" in log
    assert log.count("final model: mean,std_devs and rms of residual:") == 1  # and one per iteration
    assert " mean,std_devs and rms of residual after weighting: " in screen.getvalue()
    residual = np.loadtxt(folder / "residualFirst.dat")
    assert residual.shape == (12, 6) and np.all((residual[:, 5] >= 0.0) & (residual[:, 5] <= 1.0))


def test_the_last_residuals_and_dws_are_those_of_the_delivered_model(tmp_path):
    """main.f90 writes residualLast.dat in its last iteration, before the update: with one iteration it equals
    residualFirst.dat.  lant computes it, and the DWS, again for the model it delivers."""
    folder = project(tmp_path, iterations=1)
    dsurf_main.run(folder, "DSurfTomo.in", kernels=fake_kernels(folder), screen=io.StringIO(), dws_file="dws.txt")
    first, last = np.loadtxt(folder / "residualFirst.dat"), np.loadtxt(folder / "residualLast.dat")
    assert np.array_equal(first[:, 2], last[:, 2]) and not np.allclose(first[:, 1], last[:, 1])
    p = dsurf_input.read_project(folder)
    _, vs = dsurf_input.read_model(folder / "MOD", p.control.nx, p.control.ny, p.control.nz)
    final = np.loadtxt(folder / "DSurfTomo.inMeasure.dat")[:, 3]
    p.vs[:-1, 1:-1, 1:-1] = final.reshape(p.control.nz - 1, p.control.ny - 2, p.control.nx - 2)
    times = dsurf_main.forward(p, dsurf_main.REAL_FORWARD, 1, fake_kernels(folder)(p.depths, p.vs)).times
    assert np.allclose(last[: len(times), 1], times, rtol=1e-5)
    assert (folder / "dws.txt").exists()


def test_vs_model_keeps_the_fixed_half_space_below_the_inverted_nodes(tmp_path):
    from lant.inversion.run import model_table, with_half_space

    folder = project(tmp_path, iterations=1)
    dsurf_main.run(folder, "DSurfTomo.in", kernels=fake_kernels(folder), screen=io.StringIO(), dws_file="dws.txt")
    p = dsurf_input.read_project(folder)
    a, dws = model_table(folder, "DSurfTomo.inMeasure.dat")
    full, dws_full = with_half_space(folder, a, dws)
    assert np.allclose(np.unique(full[:, 2]), p.depths)  # every depth node, the last one too
    n = (p.control.nx - 2) * (p.control.ny - 2)
    assert full.shape[0] == n * p.control.nz
    assert (np.unique(full[:, 2], return_counts=True)[1] == n).all()
    assert np.array_equal(full[-n:, :2], a[:n, :2]) and np.allclose(full[-n:, 3], p.vs[-1, 1:-1, 1:-1].ravel())
    assert np.array_equal(dws_full[-n:], np.zeros(n))


def test_synthetic_branch_writes_true_and_inverted_models(tmp_path):
    folder = project(tmp_path, iterations=1, synthetic=True)
    dsurf_main.run(folder, "DSurfTomo.in", kernels=fake_kernels(folder), screen=io.StringIO())
    names = {p.name for p in folder.iterdir()}
    assert {"Vs_model.real", "DSurfTomo.inSyn.dat", "velmap2dRc.dat"} <= names
    assert "DSurfTomo.inMeasure.dat" not in names
    # velmap2dRc.dat: one line per interior node and period, columns apart (lant; CalSurfG's 5f8.4 ran into each other)
    assert np.loadtxt(folder / "velmap2dRc.dat").shape == (2 * 5 * 6, 4)


def test_sparsity_line_is_read_but_not_used(tmp_path):
    """lant sizes the arrays from the data: a sparsity fraction that would stop native DSurfTomo does not stop it."""
    folder = project(tmp_path)
    text = (folder / "DSurfTomo.in").read_text().replace("0.5                              c: sparsity", "0.001 c")
    (folder / "DSurfTomo.in").write_text(text)
    dsurf_main.run(folder, "DSurfTomo.in", kernels=fake_kernels(folder), screen=io.StringIO())
    assert "Program finishes successfully" in (folder / "DSurfTomo.in.log").read_text()


def test_noise_per_period_in_seconds(tmp_path):
    """lant's checkerboard noise: the standard deviation of the row's period (NOISE_FILE), not a fraction of t."""
    d = project(tmp_path)
    p = dsurf_input.read_project(d)
    c, k, true_vs = p.control, fake_kernels(d), p.vs.copy()
    clean = dsurf_main.synthetic_data(p, true_vs, 1, None, k)  # noiselevel 0
    np.savetxt(d / dsurf_main.NOISE_FILE, np.c_[c.periods_rc, 0.01 * np.arange(1, len(c.periods_rc) + 1)])
    noisy = dsurf_main.synthetic_data(p, true_vs, 1, None, k, noise_file=d / dsurf_main.NOISE_FILE)
    rows = p.measurements.row_periods()
    z = (noisy - clean) / (0.01 * rows)  # standard normal draws, whatever the period
    assert np.all(np.isfinite(z)) and 0 < np.abs(z).max() < 6
    np.savetxt(d / dsurf_main.NOISE_FILE, np.c_[[99.0], [0.01]])
    with pytest.raises(ValueError, match="no noise"):
        dsurf_main.synthetic_data(p, true_vs, 1, None, k, noise_file=d / dsurf_main.NOISE_FILE)


def test_progress_shows_the_stages_of_every_iteration():
    from lant.inversion.run import Progress

    said = []
    p = Progress(said.append)
    for it in (1, 2):
        p.write(" computing sensitivity matrix...\n Rayleigh wave phase velocity depth kernel\n")
        p.write(" solving the linear system (LSMR)...\n")
        p.write(" %dth iteration...\n mean,std_devs and rms of residual after weighting:   -2.4 33.5 0.034\n" % it)
    assert said[:3] == [
        "  iteration 1: depth kernels and ray tracing",
        "  iteration 1: solving the linear system (LSMR)",
        "  iteration 1: residuals after weighting, mean -2.4, standard deviation 33.5",
    ]
    assert said[3] == "  iteration 2: depth kernels and ray tracing" and len(said) == 6
    p.write(" forward modelling of the final model...\n")
    p.write(" final model: mean,std_devs and rms of residual after weighting:   -1.0 20.5 0.021\n")
    assert said[6:] == [
        "  final model: depth kernels and ray tracing",
        "  final model: residuals after weighting, mean -1.0, standard deviation 20.5",
    ]


def test_skip_iteration_model_files(tmp_path):
    folder = project(tmp_path, iterations=2)
    dsurf_main.run(folder, "DSurfTomo.in", kernels=fake_kernels(folder), screen=io.StringIO(), write_iterations=False)
    names = {p.name for p in folder.iterdir()}
    assert {"DSurfTomo.inMeasure.dat", "residualFirst.dat", "residualLast.dat", "DSurfTomo.in.log"} <= names
    assert not any(n.startswith("DSurfTomo.inMeasure.dat.iter") for n in names)


def test_an_lsmr_that_stops_at_its_iteration_limit_is_reported(tmp_path, monkeypatch):
    from lant.inversion import least_squares

    folder = project(tmp_path, iterations=1)
    monkeypatch.setattr(dsurf_main, "solve", lambda *a: least_squares.solve(*a, maxiter=1))
    screen = io.StringIO()
    timings = dsurf_main.run(folder, "DSurfTomo.in", kernels=fake_kernels(folder), screen=screen)
    assert timings[0]["lsmr_istop"] == 7 and "LSMR stopped before converging after 1 iterations" in screen.getvalue()


def test_the_smoothing_scale_follows_the_grid_spacing(tmp_path):
    from lant.inversion import dsurf_input
    from lant.inversion.model_regularization import smoothing_scale

    pr = dsurf_input.read_project(project(tmp_path))
    s = smoothing_scale(pr)
    pr.control.dvxd = pr.control.dvxd * 2  # a grid twice as coarse: half the scale
    assert s > 0 and np.isclose(smoothing_scale(pr), s / 2, rtol=1e-6)


def test_the_corner_of_an_l_curve():
    from lant.inversion.lcurve import corner, dominated

    misfit = np.array([1.0, 1.02, 1.08, 1.5, 4.0, 10.0])  # the weights increasing: misfit up, roughness down
    rough = np.array([10.0, 4.0, 1.6, 1.15, 1.04, 1.0])
    assert corner(misfit, rough) == 2
    # the synthetic areal example (weights 0.02 ... 2): at 0.02 the residual rises above that of 0.05 (not converged)
    misfit = np.array([0.0204, 0.0168, 0.0170, 0.0179, 0.0193, 0.0213, 0.0254])
    rough = np.array([0.143, 0.0824, 0.0455, 0.0230, 0.0115, 0.00776, 0.00473])
    assert dominated(misfit, rough).tolist() == [True] + [False] * 6
    assert corner(misfit, rough) == 4  # 0.5; with the dominated point the sharp turn at 0.05 was taken


def test_velmap_of_a_western_and_southern_grid(tmp_path):
    """-120.1234 did not fit CalSurfG's f8.4 (********) and -30.1234 ran into the longitude before it."""
    from types import SimpleNamespace

    c = SimpleNamespace(periods_rc=[1.0], gozd=-120.1234, dvzd=0.01, goxd=-30.1234, dvxd=0.01)
    dsurf_main._velmap(tmp_path / "v.dat", c, np.full((1, 3, 3), 2.5, np.float32))
    a = np.loadtxt(tmp_path / "v.dat", ndmin=2)
    assert np.allclose(a[0], [-120.1234, -30.1234, 1.0, 2.5], atol=1e-4)
