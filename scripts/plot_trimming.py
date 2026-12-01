#!/usr/bin/env python
"""Two figures that summarise one Mythen3 trimming run.

Figure 1, overview:

    threshold per channel        fitted S-curve inflection point of every
                                 channel before and after trimming, with the
                                 vth1 each module was trimmed to
    threshold spread per module  channel-to-channel spread of that threshold
                                 inside each module, before and after
    trimbits per channel         the trimbit (0..63) chosen for every channel
    trimbit distribution         how many channels got each trimbit value

Figure 2, threshold dispersion:

    threshold per channel        as in figure 1
    one histogram per module     distribution of the fitted threshold over the
                                 channels of that module, before and after
                                 trimming, on the same axes for all modules

    python scripts/plot_trimming.py /path/to/standard/defaultGain
    python scripts/plot_trimming.py FOLDER --save trimming.png --no-show
    python scripts/plot_trimming.py FOLDER --skip 0        leave out module 0

``--save trimming.png`` writes figure 1 to trimming.png and figure 2 to
trimming_modules.png.

The script stands alone (numpy and matplotlib only) and reads the files that
``trimming.trim`` writes to the folder:

    thrdisp_<base>_TB0_c0_d<mod>_<index>.dat          fits before trimming
    thrdisp_<base>..._trimmed_c0_d<mod>_<index>.dat   fits after trimming
    <base>_<index>.sn<serial>                         trimbit file per module
    <base>_TB0_c0_master_<index>.json and _d<mod>_f0_<index>.raw
                                 number of modules and their serial numbers
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np

NCHAN = 1280
DAC_VTH1 = 6            # position of vth1 among the 16 dacs in the trimbit file
MODID_OFFSET = 32       # byte offset of modId (uint16) in the frame header


def find_run(folder, name=None, index=None, counter=0):
    """Base file name and file index of the trimming run in ``folder``."""
    pattern = f"{name or '*'}_TB0_c{counter}_master_{index if index is not None else '*'}.json"
    runs = []
    for m in sorted(folder.glob(pattern)):
        match = re.fullmatch(rf"(.+)_TB0_c{counter}_master_(\d+)\.json", m.name)
        runs.append((match.group(1), int(match.group(2))))
    if not runs:
        raise SystemExit(f"no {pattern} in {folder}")
    if len(runs) > 1:
        listing = "\n".join(f"  --name {b} --index {i}" for b, i in runs)
        raise SystemExit(f"several trimming runs in {folder}, choose one:\n{listing}")
    return runs[0]


def module_serials(folder, prefix, index):
    """Serial number of every module, in module order, from the raw files."""
    master = json.loads((folder / f"{prefix}_master_{index}.json").read_text())
    nmod = master["Geometry"]["x"] * master["Geometry"]["y"]
    serials = []
    for imod in range(nmod):
        with open(folder / f"{prefix}_d{imod}_f0_{index}.raw", "rb") as f:
            f.seek(MODID_OFFSET)
            serials.append(int(np.fromfile(f, dtype="<u2", count=1)[0]))
    return serials


def read_thresholds(folder, prefix, index, nmod):
    """Fitted threshold per channel, (nmod, NCHAN); 0 where there is no fit.
    None if the files are missing."""
    flex = np.zeros((nmod, NCHAN))
    for imod in range(nmod):
        f = folder / f"thrdisp_{prefix}_d{imod}_{index}.dat"
        if not f.exists():
            return None
        flex[imod] = np.loadtxt(f, usecols=1)[:NCHAN]
    return flex


def read_trimbits(fname):
    """vth1 and the trimbits of counter 0 (NCHAN) from one trimbit file."""
    raw = np.fromfile(fname, dtype=np.uint32)
    if len(raw) == 1 + 16 + 3 * NCHAN:      # gain word in front
        raw = raw[1:]
    elif len(raw) != 16 + 3 * NCHAN:
        raise ValueError(f"{fname}: unexpected size {raw.nbytes} bytes")
    return int(raw[DAC_VTH1]), raw[16:].astype(int).reshape(NCHAN, 3)[:, 0]


def spread(v):
    """Half the 16th to 84th percentile range: the rms of a gaussian, not
    pulled by a few outlying channels."""
    return float(np.percentile(v, 84) - np.percentile(v, 16)) / 2 if len(v) else 0.0


def module_lines(ax, modules):
    """Separators between the shown modules. A module keeps its place on the
    channel axis (module * 1280) when others are skipped."""
    for m in modules:
        for edge in (m, m + 1):
            ax.axvline(edge * NCHAN - 0.5, color="0.5", lw=0.4, alpha=0.6)
    ax.set_xlim(min(modules) * NCHAN - 200, (max(modules) + 1) * NCHAN + 200)


def threshold_sets(before, after):
    return [(v, label, color) for v, label, color in
            ((before, "before", "C0"), (after, "after", "C3")) if v is not None]


def plot_threshold_per_channel(ax, before, after, vth, modules):
    """Fitted threshold of every channel, the modules side by side."""
    sets = threshold_sets(before, after)
    chan = np.concatenate([m * NCHAN + np.arange(NCHAN) for m in modules])
    for v, label, color in sets:
        flat = v[modules].ravel()
        ax.plot(chan[flat > 0], flat[flat > 0], ".", markersize=1, color=color, label=label)
    if after is not None:
        for imod in modules:
            if vth[imod] is not None:
                ax.hlines(vth[imod], imod * NCHAN, (imod + 1) * NCHAN, color="k", lw=0.8,
                          label="vth1 in trimbit file" if imod == modules[0] else None)
    module_lines(ax, modules)
    ax.set_xlabel("Channel")
    ax.set_ylabel("Fitted threshold (DAC)")
    ax.set_title("Threshold per channel")
    if sets:
        ax.legend(markerscale=8, loc="lower left", ncol=3)


def plot(before, after, vth, trimbits, serials, title, modules):
    """Figure 1: thresholds, their spread per module and the trimbits."""
    import matplotlib.pyplot as plt
    nmod = len(modules)
    names = [f"{i}\n{serials[i]:04d}" for i in modules]
    sets = threshold_sets(before, after)
    fig, axes = plt.subplots(2, 2, figsize=(14, 9), constrained_layout=True)

    plot_threshold_per_channel(axes[0, 0], before, after, vth, modules)

    ax = axes[0, 1]
    mods = np.arange(nmod)
    width = 0.8 / max(len(sets), 1)
    for i, (v, label, color) in enumerate(sets):
        ax.bar(mods + (i - (len(sets) - 1) / 2) * width, [spread(v[i][v[i] > 0]) for i in modules], width,
               color=color, alpha=0.7, label=label)
    ax.set_xticks(mods, names, fontsize=8)
    ax.set_xlabel("Module / serial number")
    ax.set_ylabel("Threshold spread (DAC, half 16-84% range)")
    ax.set_title("Threshold spread per module")
    if sets:
        ax.legend()

    ax = axes[1, 0]
    for imod in modules:
        if trimbits[imod] is not None:
            ax.plot(imod * NCHAN + np.arange(NCHAN), trimbits[imod], ".", markersize=1, color="C0")
    module_lines(ax, modules)
    ax.set_ylim(-1, 64)
    ax.set_xlabel("Channel")
    ax.set_ylabel("Trimbit")
    ax.set_title("Trimbits per channel")

    ax = axes[1, 1]
    have = [imod for imod in modules if trimbits[imod] is not None]
    if have:
        cmap = plt.get_cmap("tab20")      # 20 distinct colours, repeats beyond that
        ax.hist([trimbits[i] for i in have], bins=np.arange(-0.5, 64.5), stacked=True,
                color=[cmap(i % 20) for i in have],
                label=[f"{i} ({serials[i]:04d})" for i in have])
        ax.legend(title="Module", fontsize=7, ncol=2)
    ax.set_xlabel("Trimbit")
    ax.set_ylabel("Channels")
    ax.set_title("Trimbit distribution")

    fig.suptitle(title)
    return fig


def plot_modules(before, after, vth, serials, title, modules, bin_width=2):
    """Figure 2: threshold per channel on top, below it one histogram of the
    fitted threshold per module, before and after trimming. The histograms
    share both axes so the modules can be compared directly."""
    import matplotlib.pyplot as plt
    nmod = len(modules)
    sets = threshold_sets(before, after)
    ncol = min(nmod, 6 if nmod > 4 else nmod)
    nrow = int(np.ceil(nmod / ncol))
    fig = plt.figure(figsize=(max(2.6 * ncol, 10), 4.2 + 2.6 * nrow), constrained_layout=True)
    grid = fig.add_gridspec(1 + nrow, ncol, height_ratios=[1.6] + [1] * nrow)

    plot_threshold_per_channel(fig.add_subplot(grid[0, :]), before, after, vth, modules)

    fitted = [v[modules][v[modules] > 0] for v, _, _ in sets]
    if fitted and sum(len(v) for v in fitted):
        allv = np.concatenate(fitted)
        lo, hi = np.percentile(allv, [0.1, 99.9])       # a few stray channels do not set the range
        bins = np.arange(np.floor(lo) - 4 * bin_width, np.ceil(hi) + 5 * bin_width, bin_width)
    else:
        bins = np.arange(0, 2 * bin_width, bin_width)

    first = None
    for pos, imod in enumerate(modules):
        r, c = divmod(pos, ncol)
        ax = fig.add_subplot(grid[1 + r, c], sharex=first, sharey=first)
        first = first or ax
        for v, label, color in sets:
            m = v[imod][v[imod] > 0]
            text = f"{label}: {np.median(m):.0f}, spread {spread(m):.1f}" if len(m) else f"{label}: no fits"
            ax.hist(np.clip(m, bins[0], bins[-1]), bins=bins, color=color, alpha=0.6, label=text)
        if after is not None and vth[imod] is not None:
            ax.axvline(vth[imod], color="k", lw=0.8)
        ax.set_title(f"Module {imod} ({serials[imod]:04d})", fontsize=9)
        ax.legend(fontsize=6.5, loc="upper left", handlelength=1, frameon=False)
        ax.tick_params(labelsize=8, labelbottom=pos + ncol >= nmod, labelleft=c == 0)
        if pos + ncol >= nmod:
            ax.set_xlabel("Fitted threshold (DAC)", fontsize=8)
        if c == 0:
            ax.set_ylabel("Channels", fontsize=8)
    if first is not None:
        first.set_ylim(top=first.get_ylim()[1] * 1.3)    # room for the legends

    fig.suptitle(f"{title}\nThreshold dispersion per module (legend: median and half 16-84% range, DAC;"
                 " black line: vth1 in trimbit file)", fontsize=10)
    return fig


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("folder", type=Path, help="folder with the trimming output")
    ap.add_argument("--name", help="base file name (found automatically if the folder holds one run)")
    ap.add_argument("--index", type=int, help="file index (found automatically)")
    ap.add_argument("--counter", type=int, default=0, help="counter the scans were taken with (default 0)")
    ap.add_argument("--skip", type=int, nargs="+", default=[], metavar="MODULE",
                    help="module numbers to leave out, e.g. --skip 0 for a control module")
    ap.add_argument("--save", type=Path,
                    help="write figure 1 to this file (png, pdf, ...) and figure 2 next to it as <name>_modules")
    ap.add_argument("--no-show", action="store_true", help="do not open the figures")
    args = ap.parse_args(argv)

    if args.no_show:
        import matplotlib
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    folder = args.folder.expanduser()
    base, index = find_run(folder, args.name, args.index, args.counter)
    prefix = f"{base}_TB0_c{args.counter}"
    serials = module_serials(folder, prefix, index)
    nmod = len(serials)
    modules = [i for i in range(nmod) if i not in args.skip]
    if not modules:
        raise SystemExit("--skip leaves no modules")
    if args.skip:
        print("skipping module(s)", sorted(set(args.skip) & set(range(nmod))))

    before = read_thresholds(folder, prefix, index, nmod)
    # test_trimming appends _trimmed_c<n> to whatever file name the last scan left
    trimmed = sorted(folder.glob(f"thrdisp_{base}*_trimmed_c{args.counter}_d0_{index}.dat"))
    after = None
    if trimmed:
        after_prefix = trimmed[0].name[len("thrdisp_"):-len(f"_d0_{index}.dat")]
        after = read_thresholds(folder, after_prefix, index, nmod)
    if before is None:
        print("no fits before trimming found")
    if after is None:
        print("no fits after trimming found")

    vth, trimbits = [], []
    for sn in serials:
        f = folder / f"{base}_{index}.sn{sn:04d}"
        v, tb = read_trimbits(f) if f.exists() else (None, None)
        vth.append(v)
        trimbits.append(tb)
    if all(tb is None for tb in trimbits):
        print("no trimbit files found")

    title = f"{base}  index {index}"
    fig = plot(before, after, vth, trimbits, serials, title, modules)
    fig_modules = plot_modules(before, after, vth, serials, title, modules)
    if args.save:
        modules_file = args.save.with_name(f"{args.save.stem}_modules{args.save.suffix}")
        fig.savefig(args.save, dpi=120)
        fig_modules.savefig(modules_file, dpi=120)
        print("wrote", args.save, "and", modules_file)
    if not args.no_show:
        plt.show()
    return fig, fig_modules


if __name__ == "__main__":
    main()
