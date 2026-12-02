# mythen3tools
Online and offline processing tools for Mythen3 

## Trimming

`scripts/trimAll.py` trims the detector as a configuration file says
(`scripts/trimAll.toml` by default, or `python scripts/trimAll.py other.toml`).
The file gives the detector settings, the gain modes to trim, the cuts and the
steps to run:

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

With `"threshold"` among the `steps` of the configuration a new run is started.
To run steps again, comment out the ones before them and start `trimAll.py`
again: the remaining steps are run on the existing run file.

    steps = [
    #    "threshold",
    #    "vtrim",
        "trimbits",
        "trimfile",
        "verify",
    ]

- Before each step the detector is set up from the run file.
- A step needs the results of the steps before it; running a step again marks
  the results of the later steps as stale, and they have to be run again.
- The settings the scans were recorded with (exposure time, high voltage,
  vicin, settings, scan range) cannot be changed under an existing run; start a
  new one. The cuts (`nsigma`, `nsigma_vtrim`, `nph`, `chanmask`) can.
- `analyze_only = true` needs no detector: the results are computed again from
  the recorded scans. A scan taken with settings that no longer match the
  earlier results (a vtrim scan at another threshold than the new target) is
  refused and has to be acquired again.

`scripts/trimSteps.py RUN.h5 --status` shows the state of a run file; the same
script runs steps on a run file without its configuration file (`--steps`,
`--from`, `--analyze-only`).

`scripts/analyze_trimming.py RUN.h5` reports on a run, and
`scripts/import_trimming.py FOLDER` converts a run stored as raw files into a
run file.
