"""The trimming steps on a simulated detector (fakedetector.py): the whole
trimming, single steps run again, and the analysis without detector."""
import contextlib
import io
import shutil

import numpy as np
import pytest

import thrScan
import trimanalysis
import trimming
from fakedetector import FakeMythen3
from trimrun import TrimRun, StepError, STEPS

NMOD = 2


def quiet(f, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*a, **k)


def detector(folder, **kwargs):
    d = FakeMythen3(nmod=NMOD, **kwargs)
    d.fpath = str(folder)
    d.findex = 7
    d.setGainCaps(2176)
    return d, d.receivers()


@pytest.fixture(autouse=True)
def fast_scans(monkeypatch):
    monkeypatch.setattr(thrScan, "DAC_SETTLE", 0)
    monkeypatch.setattr(thrScan, "tqdm", None)
    trimming.set_sign(True)


@pytest.fixture(scope="module")
def trimmed(tmp_path_factory):
    """A complete trimming of the simulated detector: folder, detector, results."""
    folder = tmp_path_factory.mktemp("trim")
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(thrScan, "DAC_SETTLE", 0)
        mp.setattr(thrScan, "tqdm", None)
        d, rx = detector(folder)
        result = quiet(trimming.trim, "fake", d, rx, 1400, 900, -5, None, 3, [[] for _ in range(NMOD)], 0)
    return folder, d, result


def copy_of(trimmed, tmp_path):
    """The run file and trimbit files of the trimming in a folder of the test's own."""
    folder = trimmed[0]
    for f in folder.iterdir():
        shutil.copy(f, tmp_path / f.name)
    return TrimRun(tmp_path / "fake_7.h5")


def test_trim_runs_all_steps_and_trims(trimmed):
    folder, d, (vth, vtrim, trimbits) = trimmed
    run = TrimRun(folder / "fake_7.h5")
    assert [run.status(s) for s in STEPS] == ["done"] * 5
    assert vth.shape == (3, NMOD) and vtrim.shape == (NMOD,) and trimbits.shape == (3 * 1280, NMOD)
    assert (vth[0] == vth[1]).all() and (trimbits[0::3] == trimbits[1::3]).all()
    np.testing.assert_array_equal(vth[0], run.read("threshold", "vth"))

    before = run.read("threshold", "fit")["flex"]
    after = run.read("verify", "fit")["flex"]
    assert (before > 0).mean() > 0.99 and (after > 0).mean() > 0.99
    for imod in range(NMOD):
        b, a = before[imod][before[imod] > 0], after[imod][after[imod] > 0]
        assert 15 < b.std() < 25                         # the simulated spread
        assert a.std() < b.std() / 4                     # trimmed
        assert abs(np.median(a) - vth[0, imod]) < 5      # onto the target threshold
        assert abs(np.median(b) - np.median(d.flex[imod])) < 2

    # scans are in the run file, the receiver wrote nothing
    assert d.fwrite == 0
    assert sorted(f.name for f in folder.iterdir()) == ["fake_7.h5", "fake_7.sn0100", "fake_7.sn0101"]
    values, data, valid = run.read_scan("vtrim")
    assert data.shape == (NMOD, 141, 1280) and valid.all() and values[0] == 0 and values[-1] == 2800
    np.testing.assert_array_equal(run.read("vtrim", "vth_used"), vth[0])
    np.testing.assert_array_equal(run.read("verify", "trimbits_used"), run.read("trimbits", "trimbits"))

    # the detector is left trimmed: the three thresholds on target, the trimbits loaded
    for imod in range(NMOD):
        assert d.dacs.vth1[imod] == d.dacs.vth2[imod] == d.dacs.vth3[imod] == vth[0, imod]
        assert d.dacs.vtrim[imod] == vtrim[imod]
    np.testing.assert_array_equal(d._trimbits[:, :, 2], run.read("trimbits", "trimbits"))
    assert d.counters == [0, 1, 2]

    # the trimbit file holds the gain, the dacs of the detector and three times the trimbits
    gain, dacs, tb = trimming.my3.read_my3_trimbits_new(str(folder / "fake_7.sn0101"))
    assert gain[0] == 2176
    assert dacs[trimming.my3.get_dac_index("vth2")] == vth[0, 1]
    assert dacs[trimming.my3.get_dac_index("vtrim")] == vtrim[1]
    np.testing.assert_array_equal(tb, trimbits[:, 1])


def test_config_is_recorded_from_the_detector(trimmed):
    run = TrimRun(trimmed[0] / "fake_7.h5")
    cfg = run.config
    assert cfg["name"] == "fake" and cfg["findex"] == 7 and cfg["gaincaps"] == 2176
    assert cfg["settings"] == "STANDARD" and cfg["highvoltage"] == 200 and cfg["vicin"] == 1000
    assert cfg["threshold_scan"] == (1400, 900, -5) and cfg["nsigma"] == 3 and cfg["nph"] == [None, None]
    assert cfg["write_raw"] is False
    assert run.dacs.shape == (16, NMOD) and list(run.serials) == [100, 101]


def test_analysis_from_the_file_reproduces_the_results(trimmed, tmp_path):
    run = copy_of(trimmed, tmp_path)
    ref = {(s, n): run.read(s, n) for s, n in (("threshold", "vth"), ("threshold", "counts"), ("threshold", "fit"),
                                                 ("vtrim", "vtrim"), ("trimbits", "trimbits"), ("verify", "fit"))}
    quiet(trimanalysis.analyze, run)
    for (step, name), value in ref.items():
        np.testing.assert_array_equal(run.read(step, name), value)
    # the trimbit files did not change, so they are written again without complaint
    quiet(trimanalysis.analyze_step, run, "trimfile")
    assert run.status("trimfile") == "done"


def test_changed_cut_makes_later_scans_unusable(trimmed, tmp_path):
    run = copy_of(trimmed, tmp_path)
    old = run.read("threshold", "vth")
    run.set_config(nsigma=1)
    quiet(trimanalysis.analyze_step, run, "threshold")
    assert (run.read("threshold", "vth") < old).all()
    assert [run.status(s) for s in STEPS] == ["done", "stale", "stale", "stale", "stale"]
    with pytest.raises(StepError, match="vtrim scan was taken with vth"):
        quiet(trimanalysis.analyze_step, run, "vtrim")
    with pytest.raises(StepError, match="'vtrim' has results from before"):
        quiet(trimanalysis.analyze_step, run, "trimbits")
    quiet(trimanalysis.analyze_step, run, "vtrim", force=True)      # at one's own risk
    assert run.status("vtrim") == "done"


def test_steps_run_again_on_a_fresh_detector(trimmed, tmp_path):
    """A new process: nothing on the detector is as the trimming left it."""
    run = copy_of(trimmed, tmp_path)
    tb_first = run.read("trimbits", "trimbits")
    d, rx = detector(tmp_path, seed=0)              # the same detector, switched on again
    d.highvoltage, d.exptime = 0, 5.0
    quiet(trimming.run_steps, d, rx, run, ["trimbits"], plot=False)
    assert d.highvoltage == 200 and d.exptime == 0.0 and d.getGainCaps()[0] == 2176
    assert [run.status(s) for s in STEPS] == ["done", "done", "done", "stale", "stale"]
    tb = run.read("trimbits", "trimbits")
    assert np.abs(tb - tb_first).max() <= 6 and (tb == tb_first).mean() > 0.3   # same up to counting noise

    with pytest.raises(StepError, match="'trimfile' has results from before"):
        quiet(trimming.run_steps, d, rx, run, ["verify"], plot=False)
    quiet(trimming.run_steps, d, rx, run, ["trimfile", "verify"], plot=False)
    assert [run.status(s) for s in STEPS] == ["done"] * 5
    after = run.read("verify", "fit")["flex"]
    before = run.read("threshold", "fit")["flex"]
    assert after[after > 0].std() < before[before > 0].std() / 2
    np.testing.assert_array_equal(d._trimbits[:, :, 0], tb)

    # the verification alone, again on a detector that knows nothing
    d2, rx2 = detector(tmp_path, seed=0)
    quiet(trimming.run_steps, d2, rx2, run, ["verify"], plot=False)
    np.testing.assert_array_equal(d2._trimbits[:, :, 1], tb)
    again = run.read("verify", "fit")["flex"]
    assert abs(np.median(again[again > 0]) - np.median(after[after > 0])) < 2


def test_running_vtrim_again_invalidates_what_follows(trimmed, tmp_path):
    run = copy_of(trimmed, tmp_path)
    d, rx = detector(tmp_path, seed=0)
    quiet(trimming.run_steps, d, rx, run, ["vtrim"], plot=False)
    assert [run.status(s) for s in STEPS] == ["done", "done", "stale", "stale", "stale"]
    quiet(trimming.run_steps, d, rx, run, STEPS[2:], plot=False)
    assert [run.status(s) for s in STEPS] == ["done"] * 5


def test_steps_need_their_inputs(tmp_path):
    d, rx = detector(tmp_path)
    run = quiet(trimming.new_run, d, "fake", 1400, 900, -5, None, 3, [[], []])
    for step in ("vtrim", "trimbits", "trimfile", "verify"):
        with pytest.raises(StepError, match="'threshold' has not been run"):
            quiet(trimming.run_step, d, rx, run, step, plot=False)
    with pytest.raises(StepError, match="no recorded scan"):
        quiet(trimanalysis.analyze_step, run, "threshold")
    with pytest.raises(ValueError, match="1 entries for 2 modules"):
        trimming.new_run(d, "fake", 1400, 900, -5, [1000], 3, [[], []])


def test_lost_frame_is_marked(tmp_path, capsys):
    d, rx = detector(tmp_path, lose=[(1, 40)])
    run = quiet(trimming.new_run, d, "fake", 1400, 900, -5, None, 3, [[], []])
    trimming.run_step(d, rx, run, "threshold", plot=False)
    out = capsys.readouterr().out
    assert "lost frame" in out and "module 1 step 40" in out
    values, data, valid = run.read_scan("threshold")
    assert not valid[1, 40] and valid.sum() == valid.size - 1 and (data[1, 40] == 0).all()
    assert "1 lost frame(s)" in run.summary()


def test_trimbit_files_without_detector(trimmed, tmp_path):
    run = copy_of(trimmed, tmp_path)
    online = [(tmp_path / f"fake_7.sn{sn:04d}").read_bytes() for sn in (100, 101)]
    other = tmp_path / "offline"
    other.mkdir()
    base = quiet(trimanalysis.write_trim_files, run, folder=other)
    assert base == f"{other}/fake_7"
    assert [(other / f"fake_7.sn{sn:04d}").read_bytes() for sn in (100, 101)] == online

    # other trimbits: an existing file is not replaced without being asked to
    tb = run.read("trimbits", "trimbits")
    run.write_results("trimbits", trimbits=np.clip(tb + 1, 0, 63))
    with pytest.raises(StepError, match="exists with other contents"):
        quiet(trimanalysis.write_trim_files, run)
    assert (tmp_path / "fake_7.sn0100").read_bytes() == online[0]
    quiet(trimanalysis.write_trim_files, run, force=True)
    assert (tmp_path / "fake_7.sn0100").read_bytes() != online[0]


def test_raw_files_on_request(tmp_path):
    d, rx = detector(tmp_path)
    run = quiet(trimming.new_run, d, "fake", 1400, 900, -5, None, 3, [[], []], write_raw=True)
    quiet(trimming.run_step, d, rx, run, "threshold", plot=False)
    assert d.fwrite == 1 and d.fname == "fake_TB0_c0" and d.findex == 7
