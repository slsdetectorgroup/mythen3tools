"""The trimming configuration file and scripts/trimAll.py driven by it, on
the simulated detector."""
import contextlib
import io

import numpy as np
import pytest

import thrScan
import trimAll
import trimconfig
import trimming
from fakedetector import FakeMythen3
from trimrun import TrimRun, STEPS

NMOD = 2
BASE = '''
energy = 8000
exptime = 0.1
findex = 5
fpath = "{fpath}"
maxthr = 900
thrstep = -5
plot = false
{extra}
steps = {steps}

[[gains]]
gain = "defaultGain"
settings = "standard"
minthr = 1400
'''
NAME = "standard_defaultGain_8000eV_200V_100ms"


def write(tmp_path, steps=STEPS, extra="", tail=""):
    f = tmp_path / "trim.toml"
    f.write_text(BASE.format(fpath=tmp_path / "data", steps=list(steps), extra=extra) + tail)
    return f


def quiet(f, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*a, **k)


@pytest.fixture
def det(monkeypatch):
    """trimAll.py talks to a simulated detector; no exposure time is waited for."""
    monkeypatch.setattr(thrScan, "DAC_SETTLE", 0)
    monkeypatch.setattr(thrScan, "tqdm", None)
    monkeypatch.setattr(thrScan, "wait", lambda seconds: None)
    made = []

    def make():
        d = FakeMythen3(nmod=NMOD)
        made.append(d)
        return d

    import slsdet
    monkeypatch.setattr(slsdet, "Mythen3", make)
    monkeypatch.setattr(trimming, "makeReceiver", lambda d: d.receivers())
    trimming.set_sign(True)
    return made


# ------------------------------------------------------------ the file
def test_load_config(tmp_path):
    cfg = trimconfig.load_config(write(tmp_path, steps=["verify", "vtrim"], extra='nph = [3000, "auto"]',
                                       tail='\n[chanmask]\n1 = [[10, 13], 700]\n'))
    assert cfg["steps"] == ["vtrim", "verify"]                 # in the order of the trimming
    assert cfg["nph"] == [3000, None] and cfg["nsigma"] == 3 and cfg["highvoltage"] == 200
    assert cfg["chanmask"] == {1: [10, 11, 12, 700]}
    assert trimconfig.chanmask_lists(cfg, 2) == [[], [10, 11, 12, 700]]
    assert cfg["analyze_only"] is False and cfg["plot"] is False
    gain = cfg["gains"][0]
    assert trimconfig.run_name(cfg, gain) == NAME
    assert trimconfig.run_path(cfg, gain) == tmp_path / "data" / "standard" / "defaultGain" / f"{NAME}_5.h5"
    assert "energy = 8000" in cfg["source"] and cfg["source_file"].endswith("trim.toml")
    with pytest.raises(trimconfig.ConfigError, match=r"module\(s\) \[1\] but there are 1 modules"):
        trimconfig.chanmask_lists(cfg, 1)
    with pytest.raises(trimconfig.ConfigError, match="2 entries for 3 modules"):
        trimconfig.per_module_nph(cfg, 3)


def test_the_example_configuration_is_valid():
    cfg = trimconfig.load_config(trimAll.ROOT / "scripts" / "trimAll.toml")
    assert cfg["steps"] == list(STEPS) and cfg["nph"] is None and cfg["chanmask"] == {}
    assert [g["gain"] for g in cfg["gains"]] == ["defaultGain"] and cfg["gains"][0]["minthr"] == 1400
    assert (cfg["exptime"], cfg["findex"], cfg["maxthr"], cfg["thrstep"], cfg["nsigma"]) == (0.1, 103, 900, -5, 3)


@pytest.mark.parametrize("change, message", [
    (("nsigma = 3", "nsgima = 3"), "unknown key"),
    (("findex = 5\n", ""), "missing key"),
    (("steps = ['threshold']", "steps = ['treshold']"), "unknown step"),
    (("steps = ['threshold']", "steps = []"), "at least one"),
    (('gain = "defaultGain"', 'gain = "mediumGain"'), "unknown gain"),
    (('settings = "standard"', 'settings = "std"'), "unknown settings"),
    (("thrstep = -5", "thrstep = 5"), "other sign of thrstep"),
    (("nsigma = 3", 'nsigma = "three"'), "must be a number"),
    (("nsigma = 3", 'nph = ["many"]'), "nph entries"),
    (("plot = false", "plot = 1"), "true or false"),
    (("minthr = 1400", "minthr = 1400\nmaxthr = 3"), "has the keys"),
    (("minthr = 1400", "minthr = 1400\n[chanmask]\n0 = [[5, 2000]]"), "outside"),
    (("minthr = 1400", "minthr = 1400\n[chanmask]\nfirst = [1]"), "not a module number"),
    (("energy = 8000", "energy = 8000 = 1"), "trim.toml"),
])
def test_mistakes_are_reported(tmp_path, change, message):
    f = tmp_path / "trim.toml"
    text = BASE.format(fpath=tmp_path, steps=["threshold"], extra="nsigma = 3")
    assert change[0] in text
    f.write_text(text.replace(*change))
    with pytest.raises(trimconfig.ConfigError, match=message):
        trimconfig.load_config(f)


# ------------------------------------------------------------ trimAll.py
def test_all_steps_then_some_again(tmp_path, det):
    runs = quiet(trimAll.main, [str(write(tmp_path))])
    run = runs[0]
    folder = tmp_path / "data" / "standard" / "defaultGain"
    assert run.path == folder / f"{NAME}_5.h5"
    assert [run.status(s) for s in STEPS] == ["done"] * 5
    assert sorted(f.name for f in folder.iterdir()) == [f"{NAME}_5.h5", f"{NAME}_5.sn0100", f"{NAME}_5.sn0101"]
    cfg = run.config
    assert cfg["exptime"] == 0.1 and cfg["threshold_scan"] == (1400, 900, -5) and cfg["settings"] == "STANDARD"
    assert cfg["gaincaps"] == det[0].getGainCaps()[0] != 0
    assert "energy = 8000" in run.source[0] and run.source[1].endswith("trim.toml")
    d = det[0]
    assert d.counters == [0] and d.findex == 5 and d.fwrite == 0        # left as the script always left it
    before, after = run.read("threshold", "fit")["flex"], run.read("verify", "fit")["flex"]
    assert after[after > 0].std() < before[before > 0].std() / 2
    acquired = {s: run.attrs(s)["acquired"] for s in ("threshold", "vtrim", "trimbits", "verify")}
    vth, vtrim = run.read("threshold", "vth"), run.read("vtrim", "vtrim")

    # the first two steps commented out: the others run again on the same run, on a new detector object
    threshold_data = run.read_scan("threshold")[1]
    runs = quiet(trimAll.main, [str(write(tmp_path, steps=STEPS[2:]))])
    assert len(det) == 2 and runs[0].path == run.path
    assert [run.status(s) for s in STEPS] == ["done"] * 5
    np.testing.assert_array_equal(run.read_scan("threshold")[1], threshold_data)
    np.testing.assert_array_equal(run.read("threshold", "vth"), vth)
    np.testing.assert_array_equal(run.read("vtrim", "vtrim"), vtrim)
    np.testing.assert_array_equal(run.read("trimbits", "vth_used"), vth)
    np.testing.assert_array_equal(det[1]._trimbits[:, :, 0], run.read("trimbits", "trimbits"))
    assert det[1].exptime == 0.1 and det[1].getGainCaps()[0] == cfg["gaincaps"]


def test_step_alone_and_missing_step(tmp_path, det):
    with pytest.raises(SystemExit, match="'threshold' must be among the steps"):
        quiet(trimAll.main, [str(write(tmp_path, steps=["vtrim"]))])
    quiet(trimAll.main, [str(write(tmp_path, steps=["threshold"]))])
    with pytest.raises(SystemExit, match="'vtrim' has not been run"):
        quiet(trimAll.main, [str(write(tmp_path, steps=["trimbits"]))])
    run = quiet(trimAll.main, [str(write(tmp_path, steps=["vtrim"]))])[0]
    assert [run.status(s) for s in STEPS] == ["done", "done", "missing", "missing", "missing"]


def test_changed_settings_when_continuing(tmp_path, det, capsys):
    run = quiet(trimAll.main, [str(write(tmp_path))])[0]
    capsys.readouterr()
    # what the scans were recorded with cannot change under a run
    f = write(tmp_path, steps=["vtrim"])
    f.write_text(f.read_text().replace("exptime = 0.1", "exptime = 0.1\nvicin = 1400"))
    with pytest.raises(SystemExit, match="vicin is 1400 in the configuration, the run was taken with 1500"):
        trimAll.main([str(f)])
    f.write_text(f.read_text().replace("maxthr = 900", "maxthr = 950").replace("vicin = 1400", ""))
    with pytest.raises(SystemExit, match="threshold_scan is"):
        trimAll.main([str(f)])
    assert len(det) == 3 and all(d.counters == [0] for d in det)       # the detector is put back all the same
    capsys.readouterr()

    # the cuts of the analysis can: here without detector
    f = write(tmp_path, steps=["threshold"], extra="nsigma = 1\nanalyze_only = true",
              tail="\n[chanmask]\n0 = [[0, 4]]\n")
    old = run.read("threshold", "vth")
    trimAll.main([str(f)])
    out = capsys.readouterr().out
    assert "NOTE nsigma changed from 3 to 1" in out and "NOTE chanmask changed" in out
    assert len(det) == 3                                               # no detector was made
    assert (run.read("threshold", "vth") < old).all()
    assert run.config["nsigma"] == 1 and run.chanmask == [[0, 1, 2, 3], []]
    assert (run.read("threshold", "fit")["flex"][0, :4] == 0).all()
    assert [run.status(s) for s in STEPS] == ["done", "stale", "stale", "stale", "stale"]

    # the scans that follow were taken at the old threshold
    f = write(tmp_path, steps=["vtrim"], extra="nsigma = 1\nanalyze_only = true", tail="\n[chanmask]\n0 = [[0, 4]]\n")
    with pytest.raises(SystemExit, match="acquire the scan again"):
        trimAll.main([str(f)])


def test_two_gain_modes(tmp_path, det):
    tail = '\n[[gains]]\ngain = "highestGain"\nsettings = "highgain"\nminthr = 1400\n'
    runs = quiet(trimAll.main, [str(write(tmp_path, steps=["threshold"], tail=tail))])
    assert [r.path.parent.name for r in runs] == ["defaultGain", "highestGain"]
    assert runs[1].path.parent.parent.name == "highgain"
    assert runs[0].config["gaincaps"] != runs[1].config["gaincaps"]
    assert [r.config["settings"] for r in runs] == ["STANDARD", "HIGHGAIN"]
    assert runs[1].config["name"] == "highgain_highestGain_8000eV_200V_100ms"


def test_wrong_arguments(tmp_path):
    with pytest.raises(SystemExit, match="Configuration: .*unknown key"):
        f = tmp_path / "bad.toml"
        f.write_text("speed = 1\n")
        trimAll.main([str(f)])
    with pytest.raises(SystemExit, match="Configuration"):
        trimAll.main([str(tmp_path / "none.toml")])
    with pytest.raises(SystemExit, match="python scripts/trimAll.py"):
        trimAll.main(["a.toml", "b.toml"])
