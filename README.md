# mythen3tools
Online and offline processing tools for Mythen3 

## Trimming

`scripts/trimAll.py` trims the detector with `trimming.trim`, in five steps:

| step | what it does | result |
|---|---|---|
| `threshold` | threshold scan with trimbits 0, S-curve fit | target threshold per module, target counts per channel |
| `vtrim` | vtrim scan with trimbits 63 at the target threshold | vtrim per module |
| `trimbits` | trimbit scan at the target threshold and vtrim | trimbit per channel |
| `trimfile` | writes the trimbit files `<name>_<index>.sn<serial>` and loads them | |
| `verify` | threshold scan with the trimbits loaded, S-curve fit | threshold dispersion after trimming |

The configuration, the recorded scans and the results of all steps are stored
in one HDF5 file, `<name>_<index>.h5`, in the output folder (layout in
`trimming/trimrun.py`). The receiver writes no raw files.

Single steps can be run again on that file with `scripts/trimSteps.py`:

    python scripts/trimSteps.py RUN.h5 --status
    python scripts/trimSteps.py RUN.h5 --steps vtrim trimbits      # with the detector: scan and analyse
    python scripts/trimSteps.py RUN.h5 --from vtrim
    python scripts/trimSteps.py RUN.h5 --analyze-only --steps threshold --nsigma 4   # no detector

With the detector, each step sets it up from the run file first. Running a
step again marks the results of the later steps as stale, and a scan that was
taken with settings that no longer match the earlier results (a vtrim scan at
another threshold than the new target) is refused: it has to be acquired again.

`scripts/analyze_trimming.py RUN.h5` reports on a run, and
`scripts/import_trimming.py FOLDER` converts a run stored as raw files into a
run file.
