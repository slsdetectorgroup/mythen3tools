#!/usr/bin/env python
"""Offline analysis of one Mythen3 trimming run.

Reads what ``trimming.trim`` leaves in the output folder,

    <base>_TB0_c0_d<mod>_f0_<index>.raw            threshold scan, trimbits 0
    <base>_TB63_c0_d<mod>_f0_<index>.raw           vtrim scan, trimbits 63
    <base>_TBscan_c0_d<mod>_f0_<index>.raw         trimbit scan
    <base>..._trimmed_c0_d<mod>_f0_<index>.raw     threshold scan after trimming
    thrdisp_<scan>_d<mod>_<index>.dat              S-curve fit per channel
    <base>_<index>.sn<serial>                      trimbit file per module

and prints a table per module, lists the suspicious channels and draws the
scans, the threshold dispersion before and after, the noise and the trimbits.

    python scripts/analyze_trimming.py /path/to/standard/defaultGain
    python scripts/analyze_trimming.py FOLDER --save out --no-show
    python scripts/analyze_trimming.py FOLDER --refit --view

A run taken with the scans stored in HDF5 has a single trimming run file
instead (see trimming/trimrun.py); give that file in place of the folder:

    python scripts/analyze_trimming.py /path/to/<base>_<index>.h5

It holds the scan ranges and the fits, so --thr, --vtrim and --trimbits are
not needed and the fits come with baseline and fit range.

The raw files do not store the scanned DAC values, so the scan ranges are
arguments; the defaults are the ones of ``scripts/trimAll.py`` and ``trim_f``
(threshold 1400 to 900 in steps of -5, the scan after trimming 100 higher,
vtrim 0 to 2800 in steps of 20, trimbits 0 to 63).

The module files are read one by one and stacked by frame position, so runs
where the modules count frames from different numbers are fine.

``--refit`` fits the two threshold scans again with ``fit_scurve`` (needs
aare) instead of reading the .dat files; this also gives the baseline and the
fit range. The noise cut is taken from the data unless ``--nph`` gives the
expected plateau counts. ``--view`` opens the interactive viewer of ``plot_scan`` on the two
threshold scans with the fits drawn in.
"""

import argparse
import contextlib
import csv
import io
import json
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for _sub in ("analysis", "plotting"):
    sys.path.insert(0, str(ROOT / _sub))

NCHAN = 1280

# sls_detector_header (48 bytes) followed by the 64 byte packet mask
HEADER_DTYPE = np.dtype([("frameNumber", "u8"), ("expLength", "u4"), ("packetNumber", "u4"),
                         ("bunchId", "u8"), ("timestamp", "u8"), ("modId", "u2"),
                         ("row", "u2"), ("col", "u2"), ("reserved", "u2"), ("debug", "u4"),
                         ("roundRNumber", "u2"), ("detType", "u1"), ("version", "u1"),
                         ("packetMask", "u1", 64)])

# same fields as fit_scurve.FIT_DTYPE, repeated here so aare is only needed for --refit
FIT_DTYPE = np.dtype([("flex", "f8"), ("noise", "f8"), ("ampl", "f8"), ("cs", "f8"),
                      ("p0", "f8"), ("p1", "f8"),
                      ("counts", "f8"), ("lo", "f8"), ("hi", "f8")])

# position of the dacs in the trimbit file, see read_mythen.dacnames
DAC_VTH1, DAC_VTH2, DAC_VTH3, DAC_VTRIM = 6, 1, 5, 14


class Scan:
    """Counts of one scan: ``data`` (nmod, nsteps, nchan), ``header``
    (nmod, nsteps) and the scanned values ``x`` (nsteps)."""

    def __init__(self, name, x, header, data, master, valid=None):
        self.name, self.x, self.header, self.data, self.master = name, x, header, data, master
        self.valid = valid          # (nmod, nsteps) frame received; scans of a run file only

    def take(self, modules):
        """Keep only the modules with these indices."""
        self.data = self.data[modules]
        if self.header is not None:
            self.header = self.header[modules]
        if self.valid is not None:
            self.valid = self.valid[modules]

    @property
    def nmod(self):
        return self.data.shape[0]

    def image(self):
        """(nsteps, nmod*nchan), the modules side by side."""
        return np.concatenate(list(self.data), axis=1)


# ---------------------------------------------------------------- reading
def find_run(folder, name=None, index=None, counter=0):
    """Base name and file index of the run in ``folder``."""
    pattern = f"{name or '*'}_TB0_c{counter}_master_{index if index is not None else '*'}.json"
    masters = sorted(folder.glob(pattern))
    if not masters:
        raise SystemExit(f"no {pattern} in {folder}")
    runs = []
    for m in masters:
        match = re.fullmatch(rf"(.+)_TB0_c{counter}_master_(\d+)\.json", m.name)
        runs.append((match.group(1), int(match.group(2))))
    if len(runs) > 1:
        listing = "\n".join(f"  --name {b} --index {i}" for b, i in runs)
        raise SystemExit(f"several trimming runs in {folder}, choose one:\n{listing}")
    return runs[0]


def scan_prefixes(folder, base, index, counter=0):
    """File name prefix (up to ``_master``/``_d<mod>``) of the four scans.

    The scan after trimming is looked up by pattern: ``test_trimming`` appends
    ``_trimmed_c<n>`` to whatever file name the last scan left behind."""
    prefixes = {"thr": f"{base}_TB0_c{counter}",
                "vtrim": f"{base}_TB63_c{counter}",
                "trimbit": f"{base}_TBscan_c{counter}"}
    found = sorted(folder.glob(f"{base}*_trimmed_c{counter}_master_{index}.json"))
    if found:
        prefixes["trimmed"] = found[0].name[:-len(f"_master_{index}.json")]
    return prefixes


def read_scan(folder, prefix, index, name):
    """Read all module files of one scan; None if the scan is not there."""
    master_file = folder / f"{prefix}_master_{index}.json"
    if not master_file.exists():
        return None
    master = json.loads(master_file.read_text())
    nmod = master["Geometry"]["x"] * master["Geometry"]["y"]
    itemsize = master["Dynamic Range"] // 8
    nchan = master["Image Size"] // itemsize
    frame = np.dtype([("header", HEADER_DTYPE), ("data", f"<u{itemsize}", nchan)])
    parts = []
    for imod in range(nmod):
        f = folder / f"{prefix}_d{imod}_f0_{index}.raw"
        if f.stat().st_size % frame.itemsize:
            print(f"WARNING {f.name}: size is not a whole number of frames")
        parts.append(np.fromfile(f, dtype=frame, count=f.stat().st_size // frame.itemsize))
    nframes = min(len(p) for p in parts)
    if any(len(p) != nframes for p in parts):
        print(f"WARNING {name}: modules have {[len(p) for p in parts]} frames, using the first {nframes}")
    parts = np.stack([p[:nframes] for p in parts])
    return Scan(name, None, parts["header"], parts["data"].astype(np.int64), master)


def scan_values(start, stop, step, nframes, name):
    """Scanned DAC values; follows the number of frames if it disagrees."""
    x = np.arange(start, stop + step, step)
    if len(x) != nframes:
        print(f"WARNING {name}: {nframes} frames in the files but {start}..{stop} step {step} "
              f"is {len(x)} steps; spreading {start}..{stop} over {nframes} frames")
        x = np.linspace(start, stop, nframes)
    return x.astype(float)


def read_fit_files(folder, prefix, index, nmod):
    """thrdisp_*.dat of every module as FIT_DTYPE records (nmod, nchan).

    The files hold flex, noise, ampl, cs and the counts at the inflection
    point. The baseline is not stored; its value at the inflection point,
    counts - ampl/2, is put in p0 so that the curve can be drawn. lo and hi
    are left at zero."""
    fit = np.zeros((nmod, NCHAN), dtype=FIT_DTYPE)
    for imod in range(nmod):
        f = folder / f"thrdisp_{prefix}_d{imod}_{index}.dat"
        if not f.exists():
            return None
        t = np.loadtxt(f)
        for col, field in enumerate(("flex", "noise", "ampl", "cs", "counts"), start=1):
            fit[imod][field] = t[:NCHAN, col]
        good = fit[imod]["flex"] > 0
        fit[imod]["p0"][good] = (fit[imod]["counts"] - fit[imod]["ampl"] / 2)[good]
    return fit


def read_trimbit_file(fname):
    """gain, dacs (16) and trimbits (nchan, 3 counters) of one module."""
    raw = np.fromfile(fname, dtype=np.uint32)
    if len(raw) == 1 + 16 + 3 * NCHAN:
        gain, raw = int(raw[0]), raw[1:]
    elif len(raw) == 16 + 3 * NCHAN:
        gain = None                      # old format without the gain word
    else:
        raise ValueError(f"{fname}: unexpected size {raw.nbytes} bytes")
    return gain, raw[:16].astype(int), raw[16:].astype(int).reshape(NCHAN, 3)


def read_run_file(path):
    """Everything of a trimming run file: base name, index, serials, the
    scans, the fits before and after trimming and the trimbit file contents
    per module (None where the run has not got that far)."""
    sys.path.insert(0, str(ROOT / "trimming"))
    from trimrun import TrimRun
    run = TrimRun(path)
    cfg = run.config
    names = {"thr": "threshold", "vtrim": "vtrim", "trimbit": "trimbits", "trimmed": "verify"}
    scans = {}
    for key, step in names.items():
        if run.has_scan(step):
            x, data, valid = run.read_scan(step)
            scans[key] = Scan(key, x.astype(float), None, data.astype(np.int64), {"Dynamic Range": cfg["dr"]}, valid)
        else:
            print(f"  no {key} scan in the run file")
    for step in names.values():
        if run.status(step) == "stale":
            print(f"  NOTE the results of step '{step}' are from before an earlier step was run again")
    fit_before = run.read("threshold", "fit") if run.has("threshold", "fit") else None
    fit_after = run.read("verify", "fit") if run.has("verify", "fit") else None
    trim = [None] * run.nmod
    if run.has("trimfile", "trimbits"):
        gain = int(run.attrs("trimfile")["gaincaps"])
        dacs, tb = run.read("trimfile", "dacs"), run.read("trimfile", "trimbits")
        trim = [(gain, dacs[:, imod].astype(int), np.repeat(tb[imod][:, None], 3, axis=1).astype(int))
                for imod in range(run.nmod)]
    return cfg["name"], cfg["findex"], run.serials, scans, fit_before, fit_after, trim


# ---------------------------------------------------------------- fitting
def refit(scan, nph, flex0):
    """Fit every module of a threshold scan with fit_scurve; (nmod, nchan) records."""
    import fit_scurve as fsc
    fit = np.zeros((scan.nmod, scan.data.shape[2]), dtype=FIT_DTYPE)
    for imod in range(scan.nmod):
        fsc.init_params(flex0, nph[imod])
        with contextlib.redirect_stdout(io.StringIO()):
            rec = fsc.fit_all_records(scan.x, scan.data[imod])
        for field in FIT_DTYPE.names:
            fit[imod][field] = rec[field]
    return fit


def evaluate(thresholds, rec):
    """S-curve of one fit record at ``thresholds`` (counts fall with rising threshold)."""
    from scipy.special import erf
    th = np.asarray(thresholds, dtype=float)
    flex, noise, ampl, cs = (float(rec[k]) for k in ("flex", "noise", "ampl", "cs"))
    return (0.5 * ampl * (1 + erf((flex - th) / (noise * np.sqrt(2)))) * (1 + cs * (flex - th))
            + float(rec["p0"]) + float(rec["p1"]) * th)


# --------------------------------------------------------------- analysis
def robust_sigma(v):
    """Half the 16th to 84th percentile range: the rms of a gaussian, not
    pulled by a few outlying channels."""
    if len(v) == 0:
        return 0.0
    return float(np.percentile(v, 84) - np.percentile(v, 16)) / 2


def check_scan(scan):
    """One line of integrity checks; returns the number of problems."""
    if scan.header is None:                     # from a run file: no frame headers, but a valid mask
        lost = int((~scan.valid).sum())
        empty = int(((scan.data.max(axis=2) == 0) & scan.valid).sum())
        repeated = int((scan.data[:, 1:] == scan.data[:, :-1]).all(axis=2).sum())
        limit = (1 << min(scan.master["Dynamic Range"], 24)) - 1
        saturated = int((scan.data >= limit).sum())
        print(f"  {scan.name:8s} {scan.nmod} modules x {scan.data.shape[1]} frames"
              f" | lost frames {lost}, empty frames {empty}, repeated frames {repeated},"
              f" saturated values {saturated}")
        return lost + empty + repeated + saturated
    fn = scan.header["frameNumber"].astype(np.int64)
    jumps = int((np.diff(fn, axis=1) != 1).sum())
    empty = int((scan.data.max(axis=2) == 0).sum())
    repeated = int((scan.data[:, 1:] == scan.data[:, :-1]).all(axis=2).sum())
    limit = (1 << min(scan.master["Dynamic Range"], 24)) - 1
    saturated = int((scan.data >= limit).sum())
    exp = np.unique(scan.header["expLength"])
    first = np.unique(fn[:, 0])
    print(f"  {scan.name:8s} {scan.nmod} modules x {scan.data.shape[1]} frames"
          f" | frame number jumps {jumps}, empty frames {empty}, repeated frames {repeated},"
          f" saturated values {saturated}")
    if len(first) > 1:
        print(f"           modules start at different frame numbers ({first.min()}..{first.max()});"
              " readers that match modules by frame number (aare.File) cannot assemble these files")
    if len(exp) > 1:
        odd = np.argwhere(scan.header["expLength"] != np.median(scan.header["expLength"]))
        steps = sorted(set(int(s) for s in odd[:, 1]))
        print(f"           exposure length in the header differs in step(s) {steps}:"
              f" {(exp * 1e-7).round(4).tolist()} s")
    return jumps + empty + repeated + saturated


def module_table(fit_before, fit_after, trim, serials, numbers):
    """One dict per module with the numbers of the summary table.
    ``numbers`` are the module numbers of the rows (some may be skipped)."""
    rows = []
    for imod in range(len(serials)):
        row = {"module": numbers[imod], "serial": int(serials[imod])}
        if trim[imod] is not None:
            gain, dacs, tb = trim[imod]
            row.update(vth1=dacs[DAC_VTH1], vth2=dacs[DAC_VTH2], vth3=dacs[DAC_VTH3], vtrim=dacs[DAC_VTRIM],
                       tb_median=float(np.median(tb[:, 0])),
                       tb_at_0=int((tb[:, 0] == 0).sum()), tb_at_63=int((tb[:, 0] == 63).sum()))
        for tag, fit in (("before", fit_before), ("after", fit_after)):
            if fit is None:
                continue
            good = fit[imod]["flex"] > 0
            flex = fit[imod]["flex"][good]
            row[f"unfitted_{tag}"] = int((~good).sum())
            row[f"flex_{tag}"] = float(np.median(flex)) if len(flex) else 0.0
            row[f"rms_{tag}"] = float(flex.std()) if len(flex) else 0.0
            row[f"sigma_{tag}"] = robust_sigma(flex)
            row[f"noise_{tag}"] = float(np.median(fit[imod]["noise"][good])) if len(flex) else 0.0
            row[f"ampl_{tag}"] = float(np.median(fit[imod]["ampl"][good])) if len(flex) else 0.0
        rows.append(row)
    return rows


def print_table(rows):
    cols = [("module", "mod", "{:d}"), ("serial", "serial", "{:04d}"),
            ("vth1", "vth1", "{:d}"), ("vtrim", "vtrim", "{:d}"),
            ("flex_before", "thr0", "{:.1f}"), ("sigma_before", "sig0", "{:.1f}"),
            ("flex_after", "thr1", "{:.1f}"), ("sigma_after", "sig1", "{:.1f}"), ("rms_after", "rms1", "{:.1f}"),
            ("noise_before", "noise0", "{:.1f}"), ("noise_after", "noise1", "{:.1f}"),
            ("ampl_before", "ampl", "{:.0f}"),
            ("unfitted_before", "nofit0", "{:d}"), ("unfitted_after", "nofit1", "{:d}"),
            ("tb_median", "tb", "{:.0f}"), ("tb_at_0", "tb=0", "{:d}"), ("tb_at_63", "tb=63", "{:d}")]
    cols = [c for c in cols if any(c[0] in r for r in rows)]
    cells = [[fmt.format(r[key]) if key in r else "-" for key, _, fmt in cols] for r in rows]
    width = [max(len(head), *(len(line[i]) for line in cells)) for i, (_, head, _) in enumerate(cols)]
    print("  " + "  ".join(head.rjust(w) for (_, head, _), w in zip(cols, width)))
    for line in cells:
        print("  " + "  ".join(c.rjust(w) for c, w in zip(line, width)))
    print("  thr0/thr1: median fitted threshold before/after trimming (DAC); sig: half the 16-84% range;"
          "\n  rms: plain standard deviation; noise: median S-curve width; ampl: median fitted amplitude before;"
          "\n  nofit: channels without a fit; tb: median trimbit and channels at the limits")


def channel_report(fit_before, fit_after, trim, nsigma, numbers):
    """List the channels worth a look, module by module."""
    def short(ch):
        ch = [int(c) for c in ch]
        return str(ch) if len(ch) <= 24 else f"{ch[:24]} ... ({len(ch)} channels)"

    print(f"\nChannels to look at (outliers: more than {nsigma:g} sigma from the module median after trimming)")
    nothing = True
    for imod in range(len(trim)):
        lines = []
        if fit_after is not None:
            flex = fit_after[imod]["flex"]
            good = flex > 0
            if (~good).any():
                lines.append(f"no fit after trimming: {short(np.flatnonzero(~good))}")
            if fit_before is not None:
                lost = np.flatnonzero((fit_before[imod]["flex"] > 0) & ~good)
                if len(lost):
                    lines.append(f"  of these fitted before trimming: {short(lost)}")
            if good.any():
                sigma = max(robust_sigma(flex[good]), 1e-9)
                out = np.flatnonzero(good & (np.abs(flex - np.median(flex[good])) > nsigma * sigma))
                if len(out):
                    lines.append(f"threshold outliers: {short(out)}")
        if trim[imod] is not None:
            tb = trim[imod][2][:, 0]
            for value in (0, 63):
                at = np.flatnonzero(tb == value)
                if len(at):
                    lines.append(f"trimbit {value}: {short(at)}")
        if lines:
            nothing = False
            print(f"  module {numbers[imod]}:")
            for line in lines:
                print(f"    {line}")
    if nothing:
        print("  none")


# ---------------------------------------------------------------- figures
def module_lines(ax, nmod, color="w"):
    for m in range(1, nmod):
        ax.axvline(m * NCHAN - 0.5, color=color, lw=0.4, alpha=0.6)


def figure_scans(scans, title):
    import matplotlib.pyplot as plt
    labels = {"thr": "Threshold (DAC), trimbits 0", "vtrim": "Vtrim (DAC), trimbits 63",
              "trimbit": "Trimbit", "trimmed": "Threshold (DAC), trimmed"}
    fig, axes = plt.subplots(2, 2, figsize=(14, 9), constrained_layout=True)
    for ax, key in zip(axes.ravel(), ("thr", "trimmed", "vtrim", "trimbit")):
        scan = scans.get(key)
        if scan is None:
            ax.set_axis_off()
            continue
        img, x = scan.image(), scan.x
        if x[0] > x[-1]:
            img, x = img[::-1], x[::-1]
        half = (x[1] - x[0]) / 2
        im = ax.imshow(img, aspect="auto", origin="lower", interpolation="nearest", cmap="viridis",
                       vmin=0, vmax=np.percentile(img, 99),
                       extent=(-0.5, img.shape[1] - 0.5, x[0] - half, x[-1] + half))
        module_lines(ax, scan.nmod)
        fig.colorbar(im, ax=ax, label="Counts")
        ax.set_xlabel("Channel")
        ax.set_ylabel(labels[key])
        ax.set_title(f"{scan.name} scan")
    fig.suptitle(title)
    return fig


def figure_thresholds(fit_before, fit_after, rows, title):
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(14, 9), constrained_layout=True)
    sets = [(fit, label, color) for fit, label, color in
            ((fit_before, "before", "C0"), (fit_after, "after", "C3")) if fit is not None]
    nmod = sets[0][0].shape[0]
    chan = np.arange(nmod * NCHAN)

    ax = axes[0, 0]
    for fit, label, color in sets:
        flex = fit["flex"].ravel()
        ax.plot(chan[flex > 0], flex[flex > 0], ".", markersize=1, color=color, label=label)
    if "vth1" in rows[0] and fit_after is not None:
        for pos, r in enumerate(rows):
            ax.hlines(r["vth1"], pos * NCHAN, (pos + 1) * NCHAN, color="k", lw=0.8,
                      label="vth1 in trimbit file" if pos == 0 else None)
    module_lines(ax, nmod, color="0.5")
    ax.set_xlabel("Channel")
    ax.set_ylabel("Fitted threshold (DAC)")
    ax.legend(markerscale=8, loc="lower left", ncol=3)
    ax.set_title("Threshold per channel")

    ax = axes[0, 1]
    allv = np.concatenate([fit["flex"][fit["flex"] > 0] for fit, _, _ in sets])
    bins = np.arange(np.floor(allv.min()) - 2, np.ceil(allv.max()) + 4, 2)
    for fit, label, color in sets:
        v = fit["flex"][fit["flex"] > 0]
        ax.hist(v, bins=bins, color=color, alpha=0.5,
                label=f"{label}: median {np.median(v):.1f}, rms {v.std():.1f} ({len(v)} ch)")
    if fit_after is not None:
        # per-module spread: each module has its own vth, so centre it first
        centred = np.concatenate([f["flex"][f["flex"] > 0] - np.median(f["flex"][f["flex"] > 0])
                                  for f in fit_after if (f["flex"] > 0).any()])
        ax.plot([], [], " ", label=f"after, module medians removed: rms {centred.std():.1f}")
    ax.set_xlabel("Fitted threshold (DAC)")
    ax.set_ylabel("Channels")
    ax.legend(loc="upper left", fontsize=8)
    ax.set_title("Threshold dispersion, all modules")

    ax = axes[1, 0]
    mods = np.arange(nmod)
    width = 0.8 / len(sets)
    for i, (_, label, color) in enumerate(sets):
        ax.bar(mods + (i - (len(sets) - 1) / 2) * width, [r[f"sigma_{label}"] for r in rows], width,
               color=color, alpha=0.7, label=label)
    ax.set_xticks(mods, [f"{r['module']}\n{r['serial']:04d}" for r in rows], fontsize=8)
    ax.set_xlabel("Module / serial number")
    ax.set_ylabel("Threshold spread (DAC, half 16-84% range)")
    ax.legend()
    ax.set_title("Threshold spread per module")

    ax = axes[1, 1]
    alln = np.concatenate([fit["noise"][fit["flex"] > 0] for fit, _, _ in sets])
    bins = np.linspace(np.percentile(alln, 0.5) - 2, np.percentile(alln, 99.5) + 2, 80)
    for fit, label, color in sets:
        v = fit["noise"][fit["flex"] > 0]
        ax.hist(v, bins=bins, color=color, alpha=0.5, label=f"{label}: median {np.median(v):.1f}")
    ax.set_xlabel("S-curve width (DAC)")
    ax.set_ylabel("Channels")
    ax.legend()
    ax.set_title("Noise")
    fig.suptitle(title)
    return fig


def figure_trimbits(trim, rows, title):
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.5), constrained_layout=True)
    nmod = len(trim)
    ax = axes[0]
    for imod, t in enumerate(trim):
        if t is not None:
            ax.plot(imod * NCHAN + np.arange(NCHAN), t[2][:, 0], ",", color="C0")
    module_lines(ax, nmod, color="0.5")
    ax.set_ylim(-1, 64)
    ax.set_xlabel("Channel")
    ax.set_ylabel("Trimbit")
    ax.set_title("Trimbits per channel")
    ax = axes[1]
    bins = np.arange(-0.5, 64.5)
    stack = [t[2][:, 0] for t in trim if t is not None]
    ax.hist(stack, bins=bins, stacked=True,
            label=[f"{r['module']} ({r['serial']:04d})" for r, t in zip(rows, trim) if t is not None])
    ax.set_xlabel("Trimbit")
    ax.set_ylabel("Channels")
    ax.legend(title="Module", fontsize=7, ncol=2)
    ax.set_title("Trimbit distribution")
    fig.suptitle(title)
    return fig


def figure_curves(scans, fit_before, fit_after, rows, title):
    """Median S-curve per module, before and after, and the same after
    dividing by the fitted plateau and shifting by the module threshold."""
    import matplotlib.pyplot as plt
    import matplotlib
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.5), constrained_layout=True)
    nmod = len(rows)
    colors = matplotlib.colormaps["viridis"](np.linspace(0, 0.95, nmod))
    for ax, key, fit, tag in ((axes[0], "thr", fit_before, "before"), (axes[1], "trimmed", fit_after, "after")):
        scan = scans.get(key)
        if scan is None:
            ax.set_axis_off()
            continue
        for imod in range(nmod):
            ax.plot(scan.x, np.median(scan.data[imod], axis=1), color=colors[imod], lw=1,
                    label=f"{rows[imod]['module']} ({rows[imod]['serial']:04d})")
            if fit is not None and f"flex_{tag}" in rows[imod]:
                ax.axvline(rows[imod][f"flex_{tag}"], color=colors[imod], lw=0.5, alpha=0.5)
        top = max(r.get(f"ampl_{tag}", 0) for r in rows) * 2.5
        if top > 0:
            ax.set_ylim(0, top)
        ax.set_xlabel("Threshold (DAC)")
        ax.set_ylabel("Median counts of the module")
        ax.set_title(f"Median S-curve per module, {tag} trimming")
    axes[0].legend(title="Module", fontsize=7, ncol=2)
    fig.suptitle(title)
    return fig


def open_viewers(scans, fit_before, fit_after):
    import plot_scan as psc
    viewers = []
    for key, fit, label in (("thr", fit_before, "before trimming"), ("trimmed", fit_after, "after trimming")):
        scan = scans.get(key)
        if scan is None:
            continue
        step = scan.x[1] - scan.x[0]
        v = psc.plot_thrscan(scan.image(), scan.x[0], scan.x[-1], step, title=f"Threshold scan {label}")
        if fit is not None:
            rec = np.concatenate(list(fit))
            if not (rec["hi"] > 0).any():      # fits read from .dat: draw over the whole scan
                rec = rec.copy()
                rec["lo"], rec["hi"] = scan.x.min(), scan.x.max()
            v.set_fit(rec, evaluate)
        viewers.append(v)
    return viewers


# ------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("folder", type=Path, help="folder with the trimming output, or a trimming run file (.h5)")
    ap.add_argument("--name", help="base file name, e.g. standard_defaultGain_8000eV_200V_1000ms "
                                   "(found automatically if the folder holds one run)")
    ap.add_argument("--index", type=int, help="file index (found automatically)")
    ap.add_argument("--counter", type=int, default=0, help="counter the scans were taken with")
    ap.add_argument("--thr", type=float, nargs=3, default=(1400, 900, -5), metavar=("START", "STOP", "STEP"),
                    help="threshold scan before trimming")
    ap.add_argument("--test-offset", type=float, default=100,
                    help="the scan after trimming starts and stops this much higher")
    ap.add_argument("--vtrim", type=float, nargs=3, default=(0, 2800, 20), metavar=("START", "STOP", "STEP"))
    ap.add_argument("--trimbits", type=float, nargs=3, default=(0, 63, 1), metavar=("START", "STOP", "STEP"))
    ap.add_argument("--refit", action="store_true",
                    help="fit the threshold scans again instead of reading the thrdisp .dat files")
    ap.add_argument("--nph", type=float, nargs="+",
                    help="expected plateau counts for --refit, one value or one per module "
                         "(default: none, the noise cut is taken from the data)")
    ap.add_argument("--flex0", type=float, default=1500, help="start value of the threshold for --refit")
    ap.add_argument("--nsigma", type=float, default=5, help="outlier cut for the channel list")
    ap.add_argument("--skip", type=int, nargs="+", default=[], metavar="MODULE",
                    help="module numbers to leave out, e.g. --skip 0 for a control module; the channel "
                         "axis of the figures then counts over the remaining modules")
    ap.add_argument("--save", type=Path, help="write the figures (png) and the table (csv) to this folder")
    ap.add_argument("--no-show", action="store_true", help="do not open the figures")
    ap.add_argument("--view", action="store_true", help="open the interactive scan viewer with the fits")
    args = ap.parse_args(argv)

    if args.no_show:
        import matplotlib
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    folder = args.folder.expanduser()
    run_file = folder if folder.is_file() else None
    if run_file is not None:
        base, index, serials_all, scans, fit_before, fit_after, trim_all = read_run_file(run_file)
        print(f"Run {base}, index {index}, in {run_file}")
    else:
        base, index = find_run(folder, args.name, args.index, args.counter)
        prefixes = scan_prefixes(folder, base, index, args.counter)
        print(f"Run {base}, index {index}, in {folder}")

        thr0, thr1, thrstep = args.thr
        ranges = {"thr": (thr0, thr1, thrstep),
                  "trimmed": (thr0 + args.test_offset, thr1 + args.test_offset, thrstep),
                  "vtrim": tuple(args.vtrim), "trimbit": tuple(args.trimbits)}
        scans = {}
        for key in ("thr", "vtrim", "trimbit", "trimmed"):
            scan = read_scan(folder, prefixes[key], index, key) if key in prefixes else None
            if scan is None:
                print(f"  no {key} scan found")
                continue
            scan.x = scan_values(*ranges[key], scan.data.shape[1], key)
            scans[key] = scan
    if not scans:
        raise SystemExit("no scans found")
    first = next(iter(scans.values()))
    nmod_all = first.nmod
    if run_file is None:
        serials_all = first.header["modId"][:, 0]
        fit_before = read_fit_files(folder, prefixes["thr"], index, nmod_all)
        fit_after = read_fit_files(folder, prefixes["trimmed"], index, nmod_all) if "trimmed" in prefixes else None
        trim_all = []
        for sn in serials_all:
            f = folder / f"{base}_{index}.sn{int(sn):04d}"
            trim_all.append(read_trimbit_file(f) if f.exists() else None)
    numbers = [i for i in range(nmod_all) if i not in args.skip]
    if not numbers:
        raise SystemExit("--skip leaves no modules")
    if len(numbers) != nmod_all:
        print(f"  skipping module(s) {[i for i in range(nmod_all) if i in args.skip]}")
        for scan in scans.values():
            scan.take(numbers)
    nmod = len(numbers)
    serials = np.asarray(serials_all)[numbers]
    trim = [trim_all[i] for i in numbers]

    print("\nRecorded scans" if run_file is not None else "\nRaw files")
    problems = sum(check_scan(s) for s in scans.values())
    print("  no problems found" if problems == 0 else f"  {problems} problem(s), see above")

    # -------------------------------------------------------------- fits
    fit_before = fit_before[numbers] if fit_before is not None else None
    fit_after = fit_after[numbers] if fit_after is not None else None
    if args.refit:
        nph = args.nph
        if nph is None:
            nph = [None] * nmod                  # noise cut from the data
        elif len(nph) == 1:
            nph = nph * nmod
        elif len(nph) == nmod_all:
            nph = [nph[i] for i in numbers]
        if len(nph) != nmod:
            raise SystemExit(f"--nph needs 1 or {nmod_all} values")
        print("\nFitting the threshold scans,", "noise cut from the data" if nph[0] is None and len(set(nph)) == 1
              else f"expected plateau per module: {nph}")
        fit_before = refit(scans["thr"], nph, args.flex0) if "thr" in scans else None
        fit_after = refit(scans["trimmed"], nph, args.flex0) if "trimmed" in scans else None
    elif fit_before is None and fit_after is None:
        print("\nNo fits found; use --refit to fit the scans" if run_file is not None
              else "\nNo thrdisp .dat files found; use --refit to fit the scans")

    if fit_before is not None and not (fit_before["flex"] > 0).any():
        print("\nNo channel could be fitted in the scan before trimming; leaving it out")
        fit_before = None
    if fit_after is not None and not (fit_after["flex"] > 0).any():
        print("\nNo channel could be fitted in the scan after trimming; leaving it out")
        fit_after = None

    # ---------------------------------------------------------- trimbits
    if all(t is None for t in trim):
        print("\nNo trimbit files found")
    else:
        gains = {t[0] for t in trim if t is not None}
        same = all((t[2] == t[2][:, :1]).all() for t in trim if t is not None)
        print(f"\nTrimbit files: gain word {sorted(g for g in gains if g is not None)},"
              f" the three counters have {'the same' if same else 'different'} trimbits")

    # ------------------------------------------------------------ report
    rows = module_table(fit_before, fit_after, trim, serials, numbers)
    print("\nPer module")
    print_table(rows)
    for tag, fit in (("before", fit_before), ("after", fit_after)):
        if fit is not None:
            v = fit["flex"][fit["flex"] > 0]
            print(f"  all modules {tag:6s}: threshold median {np.median(v):.1f}, rms {v.std():.1f},"
                  f" {len(v)} of {fit.size} channels fitted")
    if fit_after is not None and "vth1" in rows[0]:
        off = [r["flex_after"] - r["vth1"] for r in rows]
        print(f"  threshold after trimming minus vth1 in the trimbit file: {min(off):+.1f} to {max(off):+.1f} DAC")
    channel_report(fit_before, fit_after, trim, args.nsigma, numbers)

    # ----------------------------------------------------------- figures
    title = f"{base}  index {index}"
    figures = {"scans": figure_scans(scans, title)}
    if fit_before is not None or fit_after is not None:
        figures["thresholds"] = figure_thresholds(fit_before, fit_after, rows, title)
        figures["curves"] = figure_curves(scans, fit_before, fit_after, rows, title)
    if any(t is not None for t in trim):
        figures["trimbits"] = figure_trimbits(trim, rows, title)

    if args.save:
        args.save.mkdir(parents=True, exist_ok=True)
        for name, fig in figures.items():
            fig.savefig(args.save / f"trimming_{name}.png", dpi=120)
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(args.save / "trimming_modules.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        print(f"\nWrote {len(figures)} figures and trimming_modules.csv to {args.save}")

    viewers = open_viewers(scans, fit_before, fit_after) if args.view and not args.no_show else []
    if not args.no_show:
        plt.show()
    return rows, viewers


if __name__ == "__main__":
    main()
