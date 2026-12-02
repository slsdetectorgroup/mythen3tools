#!/usr/bin/env python
"""Convert a trimming run stored as raw files into a trimming run file (HDF5).

Runs taken before the scans were stored in HDF5 leave one raw file per module
and scan in the output folder (see analyze_trimming.py). This reads them and
writes the run file that trimSteps.py and analyze_trimming.py work with, so
that the old run can be analysed again:

    python scripts/import_trimming.py /path/to/standard/defaultGain
    python scripts/trimSteps.py /path/to/standard/defaultGain/<name>_<index>.h5 --analyze-only

Only the recorded scans are imported, not the old results. The raw files do
not store the scanned values, so the scan ranges are arguments, with the
values of scripts/trimAll.py as defaults. The threshold and vtrim that the
vtrim, trimbit and verification scans were taken with, the dacs and the
trimbits are read from the trimbit files of the run; without trimbit files
only the first threshold scan can be imported.
"""

import argparse
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for _sub in ("analysis", "trimming", "scripts"):
    sys.path.insert(0, str(ROOT / _sub))

import analyze_trimming as at  # noqa: E402
from trimrun import TrimRun, scan_values  # noqa: E402


def exposure_seconds(text):
    """'0.2s', '100ms', ... of the master file in seconds."""
    match = re.fullmatch(r"([0-9.eE+-]+)\s*(ns|us|ms|s)", text.strip())
    if not match:
        raise ValueError(f"cannot read exposure time '{text}'")
    return float(match.group(1)) * {"ns": 1e-9, "us": 1e-6, "ms": 1e-3, "s": 1.0}[match.group(2)]


def import_run(folder, out=None, name=None, index=None, counter=0, thr=(1400, 900, -5), test_offset=100,
               vtrim=(0, 2800, 20), trimbits=(0, 63, 1), chanmask=None, overwrite=False):
    """Write the run file of the raw-file run in ``folder``; returns the TrimRun."""
    folder = Path(folder).expanduser()
    base, index = at.find_run(folder, name, index, counter)
    prefixes = at.scan_prefixes(folder, base, index, counter)
    ranges = {"thr": tuple(thr), "vtrim": tuple(vtrim), "trimbit": tuple(trimbits),
              "trimmed": (thr[0] + test_offset, thr[1] + test_offset, thr[2])}
    steps = {"thr": "threshold", "vtrim": "vtrim", "trimbit": "trimbits", "trimmed": "verify"}

    scans = {}
    for key in steps:
        scan = at.read_scan(folder, prefixes[key], index, key) if key in prefixes else None
        if scan is None:
            print(f"  no {key} scan found")
            continue
        values = scan_values(*ranges[key])
        if len(values) != scan.data.shape[1]:
            print(f"  {key} scan: {scan.data.shape[1]} frames in the files but {ranges[key]} is"
                  f" {len(values)} steps; not imported, give the right range")
            continue
        scans[key] = (values, scan)
    if "thr" not in scans:
        raise SystemExit("no threshold scan to import")
    first = scans["thr"][1]
    serials = first.header["modId"][:, 0].astype(int)
    nmod = first.nmod

    trim = []
    for sn in serials:
        f = folder / f"{base}_{index}.sn{int(sn):04d}"
        trim.append(at.read_trimbit_file(f) if f.exists() else None)
    have_trim = all(t is not None for t in trim)
    dacs = np.stack([t[1] for t in trim], axis=1) if have_trim else None
    gain = trim[0][0] if have_trim and trim[0][0] is not None else 0

    config = dict(name=base, findex=index, counter=counter, gaincaps=int(gain),
                  exptime=exposure_seconds(first.master["Exposure Times"][counter]),
                  dr=int(first.master["Dynamic Range"]),
                  threshold_scan=ranges["thr"], vtrim_scan=ranges["vtrim"], trimbit_scan=ranges["trimbit"],
                  verify_offset=test_offset)
    out = Path(out) if out else folder / f"{base}_{index}.h5"
    run = TrimRun.create(out, config, serials, chanmask or [[] for _ in range(nmod)], dacs, overwrite=overwrite)

    def store(key, **used):
        values, scan = scans[key]
        if scan.nmod != nmod:
            print(f"  {key} scan has {scan.nmod} modules, the threshold scan {nmod}; not imported")
            return
        run.write_scan(steps[key], values, scan.data.astype(np.uint32), **used)

    store("thr")
    if have_trim:
        vth = dacs[[at.DAC_VTH1, at.DAC_VTH2, at.DAC_VTH3][counter]].astype(np.int32)
        vtrim_dac = dacs[at.DAC_VTRIM].astype(np.int32)
        tb = np.stack([t[2][:, counter] for t in trim]).astype(np.int32)
        if "vtrim" in scans:
            store("vtrim", vth=vth)
        if "trimbit" in scans:
            store("trimbit", vth=vth, vtrim=vtrim_dac)
        if "trimmed" in scans:
            store("trimmed", vth=vth, vtrim=vtrim_dac, trimbits=tb)
    elif len(scans) > 1:
        print("  no trimbit files: the settings of the later scans are not known, only the threshold scan"
              " is imported")
    print(run.summary())
    return run


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("folder", type=Path, help="folder with the raw files of the trimming run")
    ap.add_argument("--out", type=Path, help="run file to write (default: <name>_<index>.h5 in the folder)")
    ap.add_argument("--name", help="base file name (found automatically if the folder holds one run)")
    ap.add_argument("--index", type=int, help="file index (found automatically)")
    ap.add_argument("--counter", type=int, default=0, help="counter the scans were taken with")
    ap.add_argument("--thr", type=int, nargs=3, default=(1400, 900, -5), metavar=("START", "STOP", "STEP"),
                    help="threshold scan before trimming")
    ap.add_argument("--test-offset", type=int, default=100,
                    help="the scan after trimming starts and stops this much higher")
    ap.add_argument("--vtrim", type=int, nargs=3, default=(0, 2800, 20), metavar=("START", "STOP", "STEP"))
    ap.add_argument("--trimbits", type=int, nargs=3, default=(0, 63, 1), metavar=("START", "STOP", "STEP"))
    ap.add_argument("--overwrite", action="store_true", help="replace an existing run file")
    args = ap.parse_args(argv)
    import_run(args.folder, args.out, args.name, args.index, args.counter, args.thr, args.test_offset,
               args.vtrim, args.trimbits, overwrite=args.overwrite)


if __name__ == "__main__":
    main()
