#!/usr/bin/env python
"""Run single steps of a trimming again, on an existing trimming run file.

scripts/trimAll.py (trimming.trim) runs the five steps of the trimming and
stores everything in <name>_<index>.h5. This runs any of them again:

    threshold   threshold scan with trimbits 0 -> target threshold and counts
    vtrim       vtrim scan with trimbits 63    -> vtrim per module
    trimbits    trimbit scan                   -> trimbit per channel
    trimfile    write the trimbit files (and load them)
    verify      threshold scan with the trimbits loaded

With the detector, a step records its scan again and analyses it:

    python scripts/trimSteps.py RUN.h5 --steps vtrim trimbits
    python scripts/trimSteps.py RUN.h5 --from vtrim

The detector is set up from the run file (gain, settings, exposure time, high
voltage) before each step. Without the detector, --analyze-only computes the
results again from the recorded scans, for instance with another cut:

    python scripts/trimSteps.py RUN.h5 --analyze-only --steps threshold --nsigma 4
    python scripts/trimSteps.py RUN.h5 --analyze-only            (every recorded scan)

A scan that was taken with settings that no longer match (a vtrim scan taken
at another threshold than the new target, say) cannot be analysed again and
has to be acquired; the step stops with a message. --status shows the state
of every step.
"""

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for _sub in ("", "patterntools", "analysis", "detector", "plotting", "trimming"):
    sys.path.insert(0, str(ROOT / _sub))

from trimrun import TrimRun, StepError, STEPS  # noqa: E402


def nph_value(text):
    return None if text.lower() in ("auto", "none") else float(text)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("run", type=Path, help="trimming run file (.h5)")
    ap.add_argument("--steps", nargs="+", choices=STEPS, metavar="STEP",
                    help=f"steps to run, of: {', '.join(STEPS)}")
    ap.add_argument("--from", dest="first", choices=STEPS, metavar="STEP", help="run this step and all later ones")
    ap.add_argument("--analyze-only", action="store_true",
                    help="no detector: compute the results again from the recorded scans (default steps:"
                         " every step with a recorded scan; trimfile only if named)")
    ap.add_argument("--status", action="store_true", help="print the state of the steps and stop")
    ap.add_argument("--force", action="store_true",
                    help="with --analyze-only: analyse scans taken with other settings than the current"
                         " results, and replace trimbit files with other contents")
    ap.add_argument("--nsigma", type=float, help="set the target threshold to median + NSIGMA rms")
    ap.add_argument("--nsigma-vtrim", type=float, help="set vtrim to median - NSIGMA rms")
    ap.add_argument("--nph", type=nph_value, nargs="+", metavar="COUNTS",
                    help="expected plateau counts of the S-curve fit, one value or one per module;"
                         " 'auto' takes the noise cut from the data")
    ap.add_argument("--no-plot", action="store_true", help="do not draw the figures of the steps")
    args = ap.parse_args(argv)

    run = TrimRun(args.run.expanduser())
    changes = {key: value for key, value in (("nsigma", args.nsigma), ("nsigma_vtrim", args.nsigma_vtrim))
               if value is not None}
    if args.nph is not None:
        changes["nph"] = args.nph[0] if len(args.nph) == 1 else args.nph
    if changes:
        run.set_config(**changes)
        print("Configuration changed:", changes)
    if args.status:
        print(run.summary())
        return run

    if args.steps and args.first:
        raise SystemExit("give --steps or --from, not both")
    if args.first:
        steps = STEPS[STEPS.index(args.first):]
    else:
        steps = args.steps
    if args.analyze_only:
        if args.first:
            steps = [s for s in steps if s != "trimfile" and run.has_scan(s)]
        elif steps is None:
            steps = [s for s in STEPS if run.has_scan(s)]
    elif steps is None:
        raise SystemExit("give the steps to acquire with --steps or --from (or --analyze-only, or --status)")

    if args.no_plot:
        import matplotlib
        matplotlib.use("Agg")
    try:
        if args.analyze_only:
            import trimanalysis
            viewers = []
            for step in trimanalysis.ordered(steps):
                trimanalysis.analyze_step(run, step, force=args.force)
                if not args.no_plot:
                    viewers.extend(trimanalysis.plot_step(run, step))
        else:
            from slsdet import Mythen3
            import trimming
            d = Mythen3()
            rx = trimming.makeReceiver(d)
            d.stopReceiver()
            trimming.timer.reset()
            trimming.run_steps(d, rx, run, steps, plot=not args.no_plot)
            trimming.timer.report("Trimming steps")
    except StepError as e:
        print(run.summary())
        raise SystemExit(f"Stopped: {e}")
    print(run.summary())
    if not args.no_plot:
        import matplotlib.pyplot as plt
        plt.show()
    return run


if __name__ == "__main__":
    main()
