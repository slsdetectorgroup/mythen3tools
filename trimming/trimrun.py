"""HDF5 file of one trimming run: configuration, recorded scans and results.

The trimming is done in five steps, each with a group of its own in the file:

    /config      attributes: name, findex, counter, gaincaps, settings, exptime,
                 highvoltage, vicin, dr, scan ranges, nsigma, nph, ...; created,
                 git_commit; source, source_file (the configuration file)
        serials  [nmod]          module serial numbers
        chanmask [nmod, 1280]    True for channels left out of the analysis
        dacs     [ndac, nmod]    dacs of the detector when the run was created
    /threshold   threshold scan with trimbits 0
        values [nsteps], data [nmod, nsteps, 1280], valid [nmod, nsteps]
        fit [nmod, 1280] (fit_scurve.FIT_DTYPE), vth [nmod], counts [nmod, 1280]
    /vtrim       vtrim scan with trimbits 63 at the target threshold
        values, data, valid, vth_used [nmod]
        per_channel [nmod, 1280], vtrim [nmod]
    /trimbits    trimbit scan at the target threshold and vtrim
        values, data, valid, vth_used, vtrim_used
        trimbits [nmod, 1280]
    /trimfile    what was written to the trimbit files
        dacs [ndac, nmod], trimbits [nmod, 1280], files [nmod]; attribute gaincaps
    /verify      threshold scan with the trimbit files loaded
        values, data, valid, vth_used, vtrim_used, trimbits_used
        fit [nmod, 1280]

``values``, ``data`` and ``valid`` are what the detector recorded (``valid``
is False for a frame that was lost), the ``*_used`` datasets are the settings
the scan was taken with, and the rest are results that can be computed again
from the recorded data.

Every step group has a ``status`` attribute:

    acquired   the scan is recorded, there are no results yet
    done       the results are up to date
    stale      an earlier step was run again after these results were made

A step without a group is ``missing``. Writing the scan or the results of a
step marks the results of all later steps as stale. Whether a recorded scan
can still be used is a separate question, answered by comparing its ``*_used``
datasets with the current results of the earlier steps (see trimanalysis).

The file is opened and closed for every read and write, so a crash in the
middle of a scan leaves the earlier steps intact.
"""

import subprocess
import time
from pathlib import Path

import h5py
import numpy as np

NCHAN = 1280
STEPS = ("threshold", "vtrim", "trimbits", "trimfile", "verify")
SCAN_STEPS = ("threshold", "vtrim", "trimbits", "verify")
SCAN_DATASETS = ("values", "data", "valid")

# Every key of the configuration with its default. nph is the expected
# plateau of the S-curve fit per module, None for the automatic noise cut.
DEFAULT_CONFIG = dict(
    name="", findex=0, counter=0,
    gaincaps=0, settings="STANDARD", exptime=0.1, highvoltage=200, vicin=1500, dr=32,
    threshold_scan=(1400, 900, -5), vtrim_scan=(0, 2800, 20), trimbit_scan=(0, 63, 1),
    verify_offset=100,
    nsigma=3.0, nsigma_vtrim=3.0, nph=None, flex0=1500.0, sign=True,
    write_raw=False,
)


class StepError(RuntimeError):
    """A step cannot run: its inputs are missing, stale or do not match."""


def _now():
    return time.strftime("%Y-%m-%d %H:%M:%S")


def _git_commit():
    try:
        root = Path(__file__).resolve().parents[1]
        out = subprocess.run(["git", "-C", str(root), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, timeout=5)
        return out.stdout.strip() if out.returncode == 0 else ""
    except Exception:
        return ""


def scan_values(start, stop, step):
    """Scanned values of a (start, stop, step) range, stop included."""
    return np.arange(start, stop + step, step)


class TrimRun:
    """One trimming run in an HDF5 file, see the module documentation."""

    def __init__(self, path):
        self.path = Path(path)
        if not self.path.exists():
            raise FileNotFoundError(f"no trimming run file {self.path}")

    def __repr__(self):
        return f"TrimRun({str(self.path)!r})"

    # ------------------------------------------------------------ creation
    @classmethod
    def create(cls, path, config, serials, chanmask=None, dacs=None, overwrite=False):
        """Start a new file. ``config`` overrides DEFAULT_CONFIG, ``chanmask``
        is a list of channel lists, one per module, ``dacs`` (ndac, nmod) the
        dac values of the detector, kept for writing trimbit files offline."""
        path = Path(path)
        if path.exists() and not overwrite:
            raise FileExistsError(f"{path} exists; pass overwrite=True to start the run again")
        unknown = set(config) - set(DEFAULT_CONFIG)
        if unknown:
            raise KeyError(f"unknown configuration key(s) {sorted(unknown)}")
        serials = np.asarray(serials, dtype=np.int64)
        nmod = len(serials)
        cfg = dict(DEFAULT_CONFIG, **config)
        mask = np.zeros((nmod, NCHAN), dtype=bool)
        if chanmask is not None:
            if len(chanmask) < nmod:
                raise ValueError(f"chanmask has {len(chanmask)} entries for {nmod} modules")
            for imod in range(nmod):
                mask[imod, np.asarray(list(chanmask[imod]), dtype=int)] = True
        path.parent.mkdir(parents=True, exist_ok=True)
        with h5py.File(path, "w") as f:
            g = f.create_group("config")
            g.attrs["created"] = _now()
            g.attrs["git_commit"] = _git_commit()
            g.create_dataset("serials", data=serials)
            g.create_dataset("chanmask", data=mask)
            if dacs is not None:
                g.create_dataset("dacs", data=np.asarray(dacs, dtype=np.int32))
        run = cls(path)
        run.set_config(**cfg)
        return run

    # ------------------------------------------------------- configuration
    @property
    def nmod(self):
        return len(self.serials)

    @property
    def serials(self):
        with h5py.File(self.path, "r") as f:
            return f["config/serials"][...]

    @property
    def chanmask(self):
        """Masked channels as a list of channel lists, one per module."""
        with h5py.File(self.path, "r") as f:
            mask = f["config/chanmask"][...]
        return [[int(c) for c in np.flatnonzero(m)] for m in mask]

    @property
    def dacs(self):
        """Dac values (ndac, nmod) stored when the run was created, or None."""
        with h5py.File(self.path, "r") as f:
            return f["config/dacs"][...] if "config/dacs" in f else None

    @property
    def config(self):
        """The configuration as a dict; ``nph`` is a list with one entry per
        module, None where the noise cut is taken from the data."""
        with h5py.File(self.path, "r") as f:
            attrs = {k: v for k, v in f["config"].attrs.items() if k in DEFAULT_CONFIG}
            nmod = len(f["config/serials"])
        cfg = {}
        for key, value in attrs.items():
            if isinstance(value, np.ndarray):
                value = value.tolist()
            elif isinstance(value, np.generic):
                value = value.item()
            cfg[key] = value
        nph = np.atleast_1d(np.asarray(cfg.get("nph", np.nan), dtype=float))
        if len(nph) == 1:
            nph = np.repeat(nph, nmod)
        cfg["nph"] = [None if np.isnan(v) else float(v) for v in nph]
        for key in ("threshold_scan", "vtrim_scan", "trimbit_scan"):
            cfg[key] = tuple(cfg[key])
        return cfg

    def set_config(self, **changes):
        """Change configuration values. Results made with the old values are
        not touched; run the analysis of the affected steps again."""
        unknown = set(changes) - set(DEFAULT_CONFIG)
        if unknown:
            raise KeyError(f"unknown configuration key(s) {sorted(unknown)}")
        with h5py.File(self.path, "a") as f:
            nmod = len(f["config/serials"])
            for key, value in changes.items():
                if key == "nph":
                    if value is None or np.isscalar(value):
                        value = [value] * nmod
                    if len(value) != nmod:
                        raise ValueError(f"nph has {len(value)} entries for {nmod} modules; give one per"
                                         " module, a single number, or None for the automatic noise cut")
                    value = np.array([np.nan if v is None else float(v) for v in value])
                elif key in ("threshold_scan", "vtrim_scan", "trimbit_scan"):
                    value = np.asarray(value)
                    if value.shape != (3,) or value[2] == 0:
                        raise ValueError(f"{key} must be (start, stop, step) with a step, got {value}")
                f["config"].attrs[key] = value

    def set_chanmask(self, chanmask):
        """Replace the masked channels: a list of channel lists, one per module."""
        with h5py.File(self.path, "a") as f:
            mask = np.zeros(f["config/chanmask"].shape, dtype=bool)
            if len(chanmask) != len(mask):
                raise ValueError(f"chanmask has {len(chanmask)} entries for {len(mask)} modules")
            for imod, channels in enumerate(chanmask):
                mask[imod, np.asarray(list(channels), dtype=int)] = True
            f["config/chanmask"][...] = mask

    @property
    def source(self):
        """Text and path of the configuration file the run was last driven
        with, ('', '') if there was none."""
        with h5py.File(self.path, "r") as f:
            a = f["config"].attrs
            return str(a.get("source", "")), str(a.get("source_file", ""))

    def set_source(self, text, path=""):
        with h5py.File(self.path, "a") as f:
            f["config"].attrs["source"] = text
            f["config"].attrs["source_file"] = str(path)

    # ---------------------------------------------------------------- state
    def status(self, step):
        """'missing', 'acquired', 'done' or 'stale'."""
        self._check_step(step)
        with h5py.File(self.path, "r") as f:
            return str(f[step].attrs.get("status", "missing")) if step in f else "missing"

    def has_scan(self, step):
        with h5py.File(self.path, "r") as f:
            return step in f and "data" in f[step]

    def has(self, step, name):
        with h5py.File(self.path, "r") as f:
            return step in f and name in f[step]

    def require(self, step, *names):
        """Raise StepError unless ``step`` has up to date results (and the
        datasets ``names``)."""
        status = self.status(step)
        if status != "done":
            reason = {"missing": "has not been run", "acquired": "has a scan but no results",
                      "stale": "has results from before an earlier step was run again"}[status]
            raise StepError(f"step '{step}' {reason}; run it first")
        for name in names:
            if not self.has(step, name):
                raise StepError(f"step '{step}' has no '{name}'")

    @staticmethod
    def _check_step(step):
        if step not in STEPS:
            raise KeyError(f"unknown step '{step}', the steps are {', '.join(STEPS)}")

    @staticmethod
    def _mark_later_stale(f, step):
        for later in STEPS[STEPS.index(step) + 1:]:
            if later in f and f[later].attrs.get("status") == "done":
                f[later].attrs["status"] = "stale"

    # ---------------------------------------------------------------- scans
    def write_scan(self, step, values, data, valid=None, **used):
        """Store a recorded scan, replacing everything the step had before.
        ``used`` are the settings the scan was taken with, stored as
        ``<name>_used`` (give the names without the suffix)."""
        self._check_step(step)
        values = np.asarray(values)
        data = np.asarray(data)
        if data.ndim != 3 or data.shape[1] != len(values):
            raise ValueError(f"scan data {data.shape} must be (nmod, {len(values)} steps, nchan)")
        if valid is None:
            valid = np.ones(data.shape[:2], dtype=bool)
        with h5py.File(self.path, "a") as f:
            if step in f:
                del f[step]
            g = f.create_group(step)
            g.create_dataset("values", data=values)
            g.create_dataset("data", data=data, compression="gzip", compression_opts=4, shuffle=True)
            g.create_dataset("valid", data=np.asarray(valid, dtype=bool))
            for name, value in used.items():
                g.create_dataset(f"{name}_used", data=np.asarray(value))
            g.attrs["status"] = "acquired"
            g.attrs["acquired"] = _now()
            self._mark_later_stale(f, step)

    def read_scan(self, step):
        """(values, data, valid) of the recorded scan of ``step``."""
        self._check_step(step)
        with h5py.File(self.path, "r") as f:
            if step not in f or "data" not in f[step]:
                raise StepError(f"step '{step}' has no recorded scan; acquire it first")
            g = f[step]
            return g["values"][...], g["data"][...], g["valid"][...]

    # -------------------------------------------------------------- results
    def write_results(self, step, attrs=None, **datasets):
        """Store results of ``step`` (replacing datasets of the same name),
        mark the step done and the results of the later steps stale."""
        self._check_step(step)
        with h5py.File(self.path, "a") as f:
            g = f.require_group(step)
            for name, value in datasets.items():
                if name in SCAN_DATASETS or name.endswith("_used"):
                    raise ValueError(f"'{name}' belongs to the recorded scan, not to the results")
                if name in g:
                    del g[name]
                value = np.asarray(value)
                if value.dtype.kind in "US":
                    value = value.astype(h5py.string_dtype())
                g.create_dataset(name, data=value)
            for name, value in (attrs or {}).items():
                g.attrs[name] = value
            g.attrs["status"] = "done"
            g.attrs["analysed"] = _now()
            self._mark_later_stale(f, step)

    def read(self, step, name):
        """One dataset of a step group."""
        self._check_step(step)
        with h5py.File(self.path, "r") as f:
            if step not in f or name not in f[step]:
                raise StepError(f"step '{step}' has no '{name}'")
            ds = f[step][name]
            return ds.asstr()[...] if h5py.check_string_dtype(ds.dtype) else ds[...]

    def attrs(self, step):
        self._check_step(step)
        with h5py.File(self.path, "r") as f:
            return dict(f[step].attrs) if step in f else {}

    # -------------------------------------------------------------- summary
    def summary(self):
        """Text with the state of every step, one line each."""
        cfg = self.config
        lines = [f"{self.path}",
                 f"  {cfg['name']} index {cfg['findex']}, {self.nmod} module(s), counter {cfg['counter']},"
                 f" exposure {cfg['exptime']:g} s"]
        with h5py.File(self.path, "r") as f:
            for step in STEPS:
                if step not in f:
                    lines.append(f"  {step:10s} missing")
                    continue
                g = f[step]
                parts = [str(g.attrs.get("status", "?"))]
                if "data" in g:
                    lost = int((~g["valid"][...]).sum())
                    v = g["values"]
                    parts.append(f"scan {v[0]:g}..{v[-1]:g} in {len(v)} steps ({g.attrs.get('acquired', '?')})"
                                 + (f", {lost} lost frame(s)" if lost else ""))
                for name in ("vth", "vtrim"):
                    if name in g:
                        parts.append(f"{name} {g[name][...].tolist()}")
                if step == "trimbits" and "trimbits" in g:
                    parts.append(f"median trimbit {np.median(g['trimbits'][...]):.0f}")
                if "fit" in g:
                    flex = g["fit"]["flex"]
                    good = flex > 0
                    if good.any():
                        parts.append(f"threshold median {np.median(flex[good]):.1f} rms {flex[good].std():.1f}"
                                     f" ({int(good.sum())} of {flex.size} channels)")
                lines.append(f"  {step:10s} " + "; ".join(parts))
        return "\n".join(lines)
