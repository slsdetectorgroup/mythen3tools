#!/usr/bin/env python
"""Trim the detector as a configuration file says.

    python scripts/trimAll.py                  (scripts/trimAll.toml)
    python scripts/trimAll.py other.toml

The configuration (see trimAll.toml and trimming/trimconfig.py) gives the
detector settings, the gain modes to trim and the steps to run. With
"threshold" among the steps a new run is started for every gain mode;
without it the steps are run on the existing run file, so a step is run
again by commenting out the ones before it. With analyze_only no detector is
needed.
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for _sub in ("", "patterntools", "analysis", "detector", "plotting", "trimming"):
    if str(ROOT / _sub) not in sys.path:
        sys.path.insert(0, str(ROOT / _sub))

import trimconfig  # noqa: E402
from trimrun import StepError  # noqa: E402


_viewers = []   # scan viewers, kept alive so that the figures stay interactive


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) > 1 or (argv and argv[0] in ("-h", "--help")):
        raise SystemExit(__doc__)
    try:
        cfg = trimconfig.load_config(argv[0] if argv else Path(__file__).with_suffix(".toml"))
    except (trimconfig.ConfigError, FileNotFoundError) as e:
        raise SystemExit(f"Configuration: {e}")
    print("Configuration", cfg["source_file"], "steps", cfg["steps"],
          "(analysis only)" if cfg["analyze_only"] else "")
    if not cfg["plot"]:
        import matplotlib
        matplotlib.use("Agg")

    runs = []
    try:
        if cfg["analyze_only"]:
            import trimanalysis
            for gain in cfg["gains"]:
                run, viewers = trimanalysis.analyze_config(cfg, gain)     # needs no slsdet
                runs.append(run)
                _viewers.extend(viewers)
        else:
            from slsdet import Mythen3, detectorSettings
            import trimming
            d = Mythen3()
            rx = trimming.makeReceiver(d)
            try:
                for gain in cfg["gains"]:
                    runs.append(trimming.trim_config(d, rx, cfg, gain))
            finally:
                # leave the detector in the default mode
                trimming.setDefaultMode(d)
                d.settings = detectorSettings.STANDARD
                d.counters = [0]
    except (StepError, trimconfig.ConfigError) as e:
        raise SystemExit(f"Stopped: {e}")

    if cfg["plot"] and not (sys.flags.interactive or hasattr(sys, "ps1")):
        import matplotlib.pyplot as plt
        plt.show()
    return runs


if __name__ == "__main__":
    main()
