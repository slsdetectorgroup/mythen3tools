"""Configuration file of a trimming (TOML), read by scripts/trimAll.py.

    energy = 8000            # eV, only used in the file name
    exptime = 0.1            # s
    findex = 103
    fpath = "/mnt/ssd/mythen"
    highvoltage = 200
    vicin = 1500

    maxthr = 900             # the threshold scan goes from minthr of the gain mode
    thrstep = -5             # to maxthr in steps of thrstep
    nsigma = 3               # target threshold: median + nsigma rms
    nsigma_vtrim = 3         # vtrim: median - nsigma_vtrim rms

    # Expected plateau counts for the noise cut of the S-curve fit. Left out,
    # the cut is taken from the data. One number, or one entry per module
    # ("auto" for a module with the automatic cut).
    # nph = [3000, 1200, "auto"]

    steps = ["threshold", "vtrim", "trimbits", "trimfile", "verify"]
    # analyze_only = true    # no detector: compute again from the recorded scans
    # force = true           # analyse scans although they were taken with other settings

    [chanmask]               # module number = channels left out, single or [first, last) ranges
    # 0 = [[512, 578], 700]

    [[gains]]                # one block per gain mode to trim
    gain = "defaultGain"
    settings = "standard"
    minthr = 1400

Each gain mode has a run file of its own,
<fpath>/<settings>/<gain>/<settings>_<gain>_<energy>eV_<highvoltage>V_<exptime>ms_<findex>.h5.
With "threshold" among the steps a new run is started; without it the steps
are run on the existing run file, so a step is repeated by commenting out
the ones before it.

This module needs no detector.
"""

from pathlib import Path

try:
    import tomllib
except ImportError:                       # python < 3.11
    import tomli as tomllib

from trimrun import STEPS, NCHAN

GAINS = ("defaultGain", "highestGain", "lowGain", "superHighGain", "lowestGain")
SETTINGS_NAME = {"standard": "STANDARD", "fast": "FAST", "highgain": "HIGHGAIN"}   # of slsdet.detectorSettings
SETTINGS = tuple(SETTINGS_NAME)

REQUIRED = ("energy", "exptime", "findex", "fpath", "maxthr", "thrstep", "steps", "gains")
DEFAULTS = dict(highvoltage=200, vicin=1500, nsigma=3, nsigma_vtrim=3, nph=None, chanmask={},
                analyze_only=False, force=False, write_raw=False, plot=True)
GAIN_KEYS = ("gain", "settings", "minthr")


class ConfigError(ValueError):
    """The configuration file is wrong."""


def _number(cfg, key, kind=(int, float)):
    value = cfg[key]
    if isinstance(value, bool) or not isinstance(value, kind):
        raise ConfigError(f"{key} must be a number, got {value!r}")


def check_config(raw, source="configuration"):
    """Validated copy of the dict read from the file, with the defaults filled in."""
    known = set(REQUIRED) | set(DEFAULTS)
    unknown = sorted(set(raw) - known)
    if unknown:
        raise ConfigError(f"{source}: unknown key(s) {unknown}; the keys are {sorted(known)}")
    missing = [k for k in REQUIRED if k not in raw]
    if missing:
        raise ConfigError(f"{source}: missing key(s) {missing}")
    cfg = dict(DEFAULTS, **raw)

    for key in ("energy", "exptime", "nsigma", "nsigma_vtrim"):
        _number(cfg, key)
    for key in ("findex", "maxthr", "thrstep", "highvoltage", "vicin"):
        _number(cfg, key, int)
    if cfg["thrstep"] == 0:
        raise ConfigError("thrstep must not be 0")
    for key in ("analyze_only", "force", "write_raw", "plot"):
        if not isinstance(cfg[key], bool):
            raise ConfigError(f"{key} must be true or false, got {cfg[key]!r}")
    if not isinstance(cfg["fpath"], str):
        raise ConfigError("fpath must be a string")

    steps = cfg["steps"]
    if not isinstance(steps, list) or not steps:
        raise ConfigError(f"steps must be a list with at least one of {list(STEPS)}")
    bad = [s for s in steps if s not in STEPS]
    if bad:
        raise ConfigError(f"unknown step(s) {bad}; the steps are {list(STEPS)}")
    cfg["steps"] = [s for s in STEPS if s in steps]          # in the order of the trimming

    nph = cfg["nph"]
    if isinstance(nph, list):
        cfg["nph"] = [None if v == "auto" else v for v in nph]
        nph = cfg["nph"]
    elif nph == "auto":
        cfg["nph"] = nph = None
    for v in nph if isinstance(nph, list) else [nph]:
        if v is not None and (isinstance(v, bool) or not isinstance(v, (int, float))):
            raise ConfigError(f"nph entries must be numbers or \"auto\", got {v!r}")

    mask = {}
    if not isinstance(cfg["chanmask"], dict):
        raise ConfigError("chanmask must be a table: module number = list of channels")
    for module, entries in cfg["chanmask"].items():
        try:
            imod = int(module)
        except ValueError:
            raise ConfigError(f"chanmask: '{module}' is not a module number") from None
        channels = set()
        for entry in entries if isinstance(entries, list) else [entries]:
            if isinstance(entry, int) and not isinstance(entry, bool):
                first, last = entry, entry + 1
            elif (isinstance(entry, list) and len(entry) == 2
                  and all(isinstance(v, int) and not isinstance(v, bool) for v in entry)):
                first, last = entry
            else:
                raise ConfigError(f"chanmask module {imod}: {entry!r} is neither a channel nor a"
                                  " [first, last) range")
            if not 0 <= first < last <= NCHAN:
                raise ConfigError(f"chanmask module {imod}: {entry!r} is outside 0..{NCHAN}")
            channels.update(range(first, last))
        mask[imod] = sorted(channels)
    cfg["chanmask"] = mask

    gains = cfg["gains"]
    if not isinstance(gains, list) or not gains:
        raise ConfigError("give at least one [[gains]] block")
    seen = set()
    for g in gains:
        if not isinstance(g, dict) or sorted(g) != sorted(GAIN_KEYS):
            raise ConfigError(f"a [[gains]] block has the keys {list(GAIN_KEYS)}, got {g!r}")
        if g["gain"] not in GAINS:
            raise ConfigError(f"unknown gain '{g['gain']}'; the gains are {list(GAINS)}")
        if g["settings"] not in SETTINGS:
            raise ConfigError(f"unknown settings '{g['settings']}'; the settings are {list(SETTINGS)}")
        if isinstance(g["minthr"], bool) or not isinstance(g["minthr"], int):
            raise ConfigError(f"minthr of {g['gain']} must be a whole number")
        if (cfg["maxthr"] - g["minthr"]) * cfg["thrstep"] <= 0:
            raise ConfigError(f"{g['gain']}: a scan from minthr {g['minthr']} to maxthr {cfg['maxthr']}"
                              f" needs the other sign of thrstep ({cfg['thrstep']})")
        if (g["gain"], g["settings"]) in seen:
            raise ConfigError(f"gain {g['gain']} with settings {g['settings']} is given twice")
        seen.add((g["gain"], g["settings"]))
    return cfg


def load_config(path):
    """Read and check a configuration file. The text of the file is kept in
    ``cfg["source"]`` and its path in ``cfg["source_file"]``."""
    path = Path(path).expanduser()
    text = path.read_text()
    try:
        raw = tomllib.loads(text)
    except tomllib.TOMLDecodeError as e:
        raise ConfigError(f"{path}: {e}") from None
    cfg = check_config(raw, str(path))
    cfg["source"] = text
    cfg["source_file"] = str(path.resolve())
    return cfg


def run_name(cfg, gain):
    """Base file name of the run of one gain mode."""
    return (f"{gain['settings']}_{gain['gain']}_{cfg['energy']:g}eV_{cfg['highvoltage']}V_"
            f"{int(round(1000 * cfg['exptime']))}ms")


def run_folder(cfg, gain):
    return Path(cfg["fpath"]).expanduser() / gain["settings"] / gain["gain"]


def run_path(cfg, gain):
    """Run file of one gain mode."""
    return run_folder(cfg, gain) / f"{run_name(cfg, gain)}_{cfg['findex']}.h5"


def chanmask_lists(cfg, nmod):
    """The channel mask as one list per module."""
    beyond = sorted(m for m in cfg["chanmask"] if not 0 <= m < nmod)
    if beyond:
        raise ConfigError(f"chanmask names module(s) {beyond} but there are {nmod} modules")
    return [list(cfg["chanmask"].get(imod, [])) for imod in range(nmod)]


def per_module_nph(cfg, nmod):
    nph = cfg["nph"]
    if isinstance(nph, list):
        if len(nph) != nmod:
            raise ConfigError(f"nph has {len(nph)} entries for {nmod} modules; give one per module,"
                              " a single number, or leave it out for the automatic noise cut")
        return list(nph)
    return [nph] * nmod
