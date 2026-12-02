import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.special import erf

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
import fit_scurve as fsc  # noqa: E402

THR_DESC = np.arange(1400, 900 - 5, -5)
THR_ASC = THR_DESC[::-1]


def model(thr, flex, noise, A, cs, sgn):
    s = 1 if sgn else -1
    th = thr[:, None]
    return 0.5 * A * (1 + erf(s * (flex - th) / (noise * np.sqrt(2)))) * (1 + s * cs * (flex - th))


def synthetic(thr, sgn, nch=60, seed=0, poisson=False):
    """Scan with a noise explosion at the plateau end, five dead channels and
    one hot channel in front of nch good ones."""
    rng = np.random.default_rng(seed)
    flex = rng.normal(1180, 40, nch)
    noise = rng.normal(40, 5, nch)
    A = rng.normal(2500, 300, nch)
    cs = rng.normal(0.004, 0.001, nch).clip(0.0005)
    y = model(thr, flex, noise, A, cs, sgn)
    edge = 920 if sgn else 1380
    y = y + 3e5 * np.exp(-np.abs(thr[:, None] - edge) / 1.5)   # steep, so the fitted range is clean
    if poisson:
        y = rng.poisson(np.clip(y, 0, None))
    y = np.rint(y).astype(np.int32)
    dead = np.zeros((len(thr), 5), np.int32)
    hot = np.full((len(thr), 1), 50000, np.int32)
    return np.hstack([dead, hot, y]), flex, noise, A, cs


def with_baseline(thr, sgn):
    """synthetic() with a linear baseline p0 + p1*thr under the good channels."""
    data, flex, noise, A, cs = synthetic(thr, sgn)
    p0, p1 = 150.0, (-0.1 if sgn else 0.1)
    data = data.copy()
    data[:, 6:] += np.rint(p0 + p1 * thr[:, None]).astype(np.int32)
    return data, flex, noise, A, cs, p0, p1


@pytest.fixture(autouse=True)
def reset_sign():
    fsc.sign = True
    fsc.fit_baseline = True
    yield
    fsc.sign = True
    fsc.fit_baseline = True


@pytest.mark.parametrize("thr,sgn", [(THR_DESC, True), (THR_ASC, True), (THR_DESC, False), (THR_ASC, False)])
def test_recovers_parameters_and_rejects_bad_channels(thr, sgn):
    data, flex, noise, A, cs = synthetic(thr, sgn)
    fsc.sign = sgn
    fsc.fit_baseline = False                             # the data have none
    fsc.init_params(1500, 3000)
    f, n, a, c, counts = fsc.fit_all(thr, data, [])
    assert not f[:6].any(), "dead and hot channels must be rejected"
    good = f[6:] > 0
    assert good.all()
    assert np.abs(f[6:] - flex).max() < 0.2
    assert np.abs(n[6:] - noise).max() < 0.2
    assert np.abs(a[6:] - A).max() / A.mean() < 5e-3
    assert np.abs(c[6:] - cs).max() < 5e-5
    np.testing.assert_allclose(counts[6:], a[6:] / 2)


def test_chanmask_zeroes_channels():
    data, flex, *_ = synthetic(THR_DESC, True)
    fsc.init_params(1500, 3000)
    f, *_ = fsc.fit_all(THR_DESC, data, [7, 8])
    assert f[7] == 0 and f[8] == 0 and f[9] > 0


def test_fit_range_cuts_before_the_noise():
    data, *_ = synthetic(THR_DESC, True)
    valid = fsc.fit_range(THR_DESC, data, 6000)
    ch = 10
    first_bad = np.flatnonzero(data[:, ch] > 6000)[0]
    assert valid[:first_bad - 3, ch].all()
    assert not valid[first_bad - 1:, ch].any()
    assert not valid[-1].any()


def test_single_channel_result_api():
    data, flex, *_ = synthetic(THR_DESC, True)
    params = fsc.init_params(1500, 3000)
    r = fsc.fit_scurve(THR_DESC, data[:, 6], params)
    assert r.success
    assert abs(r.params["flex"].value - flex[0]) < 0.1
    assert r.best_fit.shape == THR_DESC.shape and r.init_fit.shape == THR_DESC.shape
    bad = fsc.fit_scurve(THR_DESC, data[:, 0], params)
    assert not bad.success and bad.params["flex"].value == 0


def test_fixed_amplitude_and_chargesharing():
    thr = THR_DESC
    y = np.rint(model(thr, np.array([1150.0]), np.array([30.0]), np.array([2000.0]), np.array([0.0]), True)).astype(np.int32)
    fsc.init_params(1500, 2000)
    fsc.init_fix_cs(0)
    fsc.init_fix_ampl(2000)
    f, n, a, c, counts = fsc.fit_all(thr, y)
    assert abs(f[0] - 1150) < 0.1 and abs(n[0] - 30) < 0.1 and a[0] == 2000 and c[0] == 0


def test_linear_fit():
    x = np.array([5.0, 8.0, 12.0, 17.0])
    r = fsc.linear_fit(x, 3.0 + 2.5 * x)
    assert abs(r.params["slope"].value - 2.5) < 1e-9
    assert abs(r.params["intercept"].value - 3.0) < 1e-9


def test_matches_lmfit_on_a_real_scan():
    ref = np.load(ROOT / "tests" / "data" / "mythen3_thrscan_lmfit.npz")
    fsc.fit_baseline = False                             # the model of the lmfit version
    fsc.init_params(1500, 3000)
    flex, noise, ampl, cs, counts = fsc.fit_all(ref["thr"], ref["data"], [])
    rejected_old = ref["flex"] == 0
    np.testing.assert_array_equal(flex == 0, rejected_old)
    assert rejected_old.sum() == 34
    ok = ~rejected_old
    assert np.abs(flex - ref["flex"])[ok].max() < 0.01
    assert np.abs(noise - ref["noise"])[ok].max() < 0.01
    assert np.abs(ampl - ref["ampl"])[ok].max() < 0.5
    assert np.abs(cs - ref["cs"])[ok].max() < 1e-5
    assert np.abs(counts - ref["counts"])[ok].max() < 0.25


def test_records_carry_the_fitted_range_and_evaluate_matches_the_model():
    data, flex, noise, A, cs = synthetic(THR_DESC, True)
    fsc.fit_baseline = False
    fsc.init_params(1500, 3000)
    rec = fsc.fit_all_records(THR_DESC, data, [])
    assert rec.dtype == fsc.FIT_DTYPE
    good = rec["flex"] > 0
    assert not good[:6].any() and good[6:].all()
    assert (rec["hi"][good] == 1400).all()                      # the baseline end is always fitted
    assert (rec["lo"][good] > 900).all()                        # the noise end is cut away
    assert (rec[~good]["lo"] == 0).all() and (rec[~good]["hi"] == 0).all()
    assert not rec["p0"].any() and not rec["p1"].any()          # the baseline is fixed at zero
    valid = fsc.fit_range(THR_DESC, data, 6000)
    np.testing.assert_array_equal(rec["lo"][good], [THR_DESC[valid[:, i]].min() for i in np.flatnonzero(good)])
    y = fsc.evaluate(THR_DESC, rec[6])
    np.testing.assert_allclose(y, fsc.scurve(THR_DESC.astype(float), 0, 0, rec["flex"][6], rec["noise"][6], rec["ampl"][6], rec["cs"][6]))
    f, n, a, c, counts = fsc.fit_all(THR_DESC, data, [])     # the tuple API is the same records
    np.testing.assert_array_equal(f, rec["flex"])


@pytest.mark.parametrize("thr,sgn", [(THR_DESC, True), (THR_ASC, True), (THR_DESC, False), (THR_ASC, False)])
def test_free_baseline_is_part_of_the_target_counts(thr, sgn):
    data, flex, noise, A, cs, p0, p1 = with_baseline(thr, sgn)
    fsc.sign = sgn
    fsc.fit_baseline = True
    fsc.init_params(1500, 3000)
    rec = fsc.fit_all_records(thr, data, [])
    assert not (rec["flex"][:6] > 0).any(), "dead and hot channels must be rejected"
    r = rec[6:]
    assert (r["flex"] > 0).all()
    assert np.abs(r["flex"] - flex).max() < 0.5
    # the target is the model value at the inflection point, baseline included
    np.testing.assert_allclose(r["counts"], r["ampl"] / 2 + r["p0"] + r["p1"] * r["flex"])
    assert np.abs(r["counts"] - (A / 2 + p0 + p1 * flex)).max() < 5
    assert (np.abs(r["counts"] - r["ampl"] / 2) > 20).all(), "A/2 alone misses the baseline"
    valid = fsc.fit_range(thr, data, 6000)[:, 6]
    truth = model(thr, flex[:1], noise[:1], A[:1], cs[:1], sgn)[:, 0] + p0 + p1 * thr
    assert np.abs(fsc.evaluate(thr, rec[6]) - truth)[valid].max() < 1
    f, n, a, c, counts = fsc.fit_all(thr, data, [])          # the tuple API carries the same target
    np.testing.assert_array_equal(counts, rec["counts"])


@pytest.mark.parametrize("sgn", [True, False])
def test_single_channel_result_carries_the_baseline(sgn):
    data, flex, noise, A, cs, p0, p1 = with_baseline(THR_DESC, sgn)
    fsc.sign = sgn
    fsc.fit_baseline = True
    params = fsc.init_params(1500, 3000)
    r = fsc.fit_scurve(THR_DESC, data[:, 6], params)
    assert r.success and r.params["pedestal"].value != 0
    rec = fsc.fit_all_records(THR_DESC, data[:, 6:7], [])[0]
    # pedestal / pedslope hold aare's p0 + p1*th in the sign convention of scurve()
    np.testing.assert_allclose(r.best_fit, fsc.evaluate(THR_DESC, rec))
    valid = fsc.fit_range(THR_DESC, data, 6000)[:, 6]
    truth = model(THR_DESC, flex[:1], noise[:1], A[:1], cs[:1], sgn)[:, 0] + p0 + p1 * THR_DESC
    assert np.abs(r.best_fit - truth)[valid].max() < 1


# ---------------------------------------------------------- automatic noise cut
def noisy_scan(thr, sgn, seed=3, nch=400, doubling=5.0):
    """Poisson S-curves on a baseline with a noise peak that doubles every
    ``doubling`` DAC towards the plateau end. The illumination changes by a
    factor five across the channels, so no single plateau value fits all."""
    rng = np.random.default_rng(seed)
    flex = rng.normal(1160, 22, nch)
    noise = rng.normal(37, 2, nch)
    A = np.linspace(400, 2000, nch)
    cs = rng.normal(0.003, 0.0004, nch).clip(0.001)
    s = 1 if sgn else -1
    x = thr if sgn else 2300 - thr                      # mirror for rising S-curves
    y = model(x, flex, noise, A, cs, True) + 0.08 * A
    onset = 920 + 0.5 * (flex - 1160) + rng.normal(0, 9, nch)
    y = y + np.minimum(300 * 2.0 ** ((onset - x[:, None]) / doubling), 3e6)
    truth = flex if sgn else 2300 - flex
    return rng.poisson(y).astype(np.int32), truth, onset if sgn else 2300 - onset


@pytest.mark.parametrize("thr,sgn", [(THR_DESC, True), (THR_ASC, True), (THR_DESC, False), (THR_ASC, False)])
def test_automatic_cut_needs_no_expected_plateau(thr, sgn):
    data, flex, onset = noisy_scan(thr, sgn)
    fsc.sign = sgn
    fsc.init_params(1500)
    rec = fsc.fit_all_records(thr, data)
    good = rec["flex"] > 0
    assert good.mean() > 0.99
    err = (rec["flex"] - flex)[good]
    assert abs(np.median(err)) < 0.6, "the noise must not pull the thresholds"
    assert np.percentile(np.abs(err), 95) < 8
    # the fitted range stops well before each channel's own noise
    end = rec["lo"] if sgn else rec["hi"]
    gap = (end - onset if sgn else onset - end)[good]
    assert np.percentile(gap, 5) > 5
    info = fsc.last_auto_info
    # true value 5; the uneven illumination makes the median curve read it a little long
    assert 4 < info["doubling"] < 9 and info["margin"] == pytest.approx(6 * info["doubling"])
    assert info["window"][0] < info["window"][1]


def test_expected_plateau_cut_is_biased_where_the_automatic_one_is_not():
    data, flex, _ = noisy_scan(THR_DESC, True)
    fsc.init_params(1500)
    auto = fsc.fit_all_records(THR_DESC, data)
    fsc.init_params(1500, 4000)                         # generous plateau: noise points get in
    fixed = fsc.fit_all_records(THR_DESC, data)
    both = (auto["flex"] > 0) & (fixed["flex"] > 0)
    assert np.median((fixed["flex"] - flex)[both]) > 2
    assert abs(np.median((auto["flex"] - flex)[both])) < 0.6
    assert (auto["flex"] > 0).sum() >= (fixed["flex"] > 0).sum()


def test_automatic_cut_keeps_a_scan_without_noise_whole():
    data, flex, _ = noisy_scan(np.arange(1400, 1000 - 5, -5), True)     # stops before the noise
    fsc.init_params(1500)
    rec = fsc.fit_all_records(np.arange(1400, 1000 - 5, -5), data)
    good = rec["flex"] > 0
    assert good.mean() > 0.99
    assert (rec["lo"][good] == 1000).mean() > 0.95
    assert fsc.last_auto_info["onset"] is None and fsc.last_auto_info["margin"] == fsc.NOISE_MARGIN_DEFAULT


@pytest.mark.parametrize("sgn", [True, False])
@pytest.mark.parametrize("dense", [False, True])
def test_automatic_cut_ignores_bursts_on_the_baseline(sgn, dense):
    """Frames in which every channel counts a burst, as seen on the empty
    baseline of a module, must not be taken for the S-curve edge: neither a
    few single ones nor so many that they come several in a row."""
    thr = np.arange(1700, 1000 - 5, -5)
    rng = np.random.default_rng(5)
    nch = 300
    flex = rng.normal(1370, 23, nch)
    x = thr if sgn else 2700 - thr                       # mirror for rising S-curves
    y = model(x, flex, rng.normal(39, 2, nch), rng.normal(2500, 200, nch), 0.003, True) + 1
    towards_plateau = np.argsort(-x)                     # frame numbers, from the baseline end
    if dense:                                            # half the baseline frames, from the first one on
        burst = (x > 1500) & (rng.random(len(thr)) < 0.5)
        burst[towards_plateau[0]] = True
    else:                                                # a few, single or two in a row, none at the start
        burst = np.zeros(len(thr), dtype=bool)
        burst[towards_plateau[[20, 21, 27, 33, 34]]] = True
    data = rng.poisson(y + 25 * burst[:, None]).astype(np.int32)
    truth = flex if sgn else 2700 - flex
    fsc.sign = sgn
    fsc.init_params(1500)
    rec = fsc.fit_all_records(thr, data)
    good = rec["flex"] > 0
    assert good.mean() > 0.99
    assert abs(np.median((rec["flex"] - truth)[good])) < 1
    # the steepest point of the median curve, a little below the inflection points
    assert abs(fsc.last_auto_info["edge"] - np.median(truth)) < 40


def test_automatic_cut_fits_channels_with_twice_the_counts():
    """The strips at the module edges count about twice as much as the
    others; the amplitude limit from the median must leave room for them."""
    thr = np.arange(1400, 1000 - 5, -5)
    data, flex, _ = noisy_scan(thr, True)
    edges = [0, data.shape[1] - 1]
    middle = data.shape[1] // 2
    rng = np.random.default_rng(7)
    for ich in edges:                                    # the median channel, with 2.3 times the counts
        data[:, ich] = rng.poisson(2.3 * data[:, middle])
    fsc.init_params(1500)
    rec = fsc.fit_all_records(thr, data)
    assert (rec["flex"][edges] > 0).all()
    np.testing.assert_allclose(rec["flex"][edges], rec["flex"][middle], atol=3)
    np.testing.assert_allclose(rec["ampl"][edges], 2.3 * rec["ampl"][middle], rtol=0.05)
    assert (rec["flex"] > 0).mean() > 0.99


def test_automatic_cut_without_an_edge_fits_nothing():
    rng = np.random.default_rng(0)
    flat = rng.poisson(20, (len(THR_DESC), 50)).astype(np.int32)
    fsc.init_params(1500)
    for data in (flat, np.zeros_like(flat)):
        rec = fsc.fit_all_records(THR_DESC, data)
        assert not rec["flex"].any() and fsc.last_auto_info is None
    assert fsc.auto_fit_range(THR_DESC, flat) is None


def test_automatic_cut_on_a_real_scan():
    ref = np.load(ROOT / "tests" / "data" / "mythen3_thrscan_lmfit.npz")
    fsc.init_params(1500)
    rec = fsc.fit_all_records(ref["thr"], ref["data"])
    good = rec["flex"] > 0
    assert good.sum() >= 1240
    assert (rec["lo"][good] > 900).mean() > 0.4, "the scan runs into the noise of many channels"
    both = good & (ref["flex"] > 0)
    assert abs(np.median(rec["flex"][both] - ref["flex"][both])) < 3


def test_init_params_selects_the_cut(capsys):
    assert fsc.init_params(1500)["ampl0"] is None
    assert fsc.init_params(1500, None)["ampl0"] is None
    assert fsc.init_params(1500, 3000)["ampl0"] == 3000
    capsys.readouterr()
    assert fsc.init_params(1500, 40)["ampl0"] == fsc.MIN_AMPL0
    assert "raised to 100" in capsys.readouterr().out
