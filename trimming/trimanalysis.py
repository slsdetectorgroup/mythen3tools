"""Analysis half of the trimming steps; needs no detector and no slsdet.

Every step of the trimming (see trimrun) is split in two: the detector side
records a scan into the run file (trimming.py), and the functions here turn
the recorded scan into results. They read everything from the TrimRun and
write the results back, so a step can be analysed again later, on another
machine, with other parameters:

    run = TrimRun("standard_defaultGain_8000eV_200V_100ms_103.h5")
    run.set_config(nsigma=4)
    analyze(run, ["threshold"])

``analyze_step`` refuses to work on a scan that was taken with settings that
no longer match the results of the earlier steps (for example a vtrim scan
taken at another threshold than the current target): that scan has to be
acquired again.
"""

import numpy as np

import fit_scurve as fsc
import read_mythen as my3
import trimconfig
from trimrun import TrimRun, StepError, STEPS, SCAN_STEPS, NCHAN, scan_values  # noqa: F401

def set_sign(s):
    fsc.sign=s
    return fsc.sign

def get_sign():
    return fsc.sign




def per_module_nph(nph, nmod):
    """Expected plateau counts as a list with one entry per module.

    None selects the automatic noise cut of fit_scurve for every module, a
    single number is used for all modules, and a list must have one entry
    per module; an entry may be None to use the automatic cut for that
    module only. A list of the wrong length is an error, raised here so
    that it shows up before any scan is taken."""
    if nph is None or np.isscalar(nph):
        return [nph] * nmod
    nph = list(nph)
    if len(nph) != nmod:
        raise ValueError(f"nph has {len(nph)} entries for {nmod} modules;"
                         " give one per module, a single number, or None for the automatic noise cut")
    return nph


def find_target_threshold(data, smin, smax, initNPh, initFlex, chanmask, nSigma=5, outFname=None):
    """Fit the S-curves of one module and return the target threshold, the
    target counts per channel and the fit records. ``initNPh`` is the
    expected plateau; None takes the noise cut from the data."""

    if (data.shape[0]>1):
        sstep=(smax-smin)/(data.shape[0]-1)
    else:
        return 0,0,0,0

    thresholds = np.arange(smin, smax+sstep, sstep)

    #plt.contourf(np.arange(0,data.shape[1]), thresholds, data, 100, cmap=plt.cm.jet)
    #plt.show()

    fsc.init_params(initFlex,initNPh)
    print('**badchans',chanmask)
    fit=fsc.fit_all_records(thresholds,data,chanmask)
    flex,noise,ampl,cs,counts=fit["flex"],fit["noise"],fit["ampl"],fit["cs"],fit["counts"].copy()
    print("saving results to",outFname)
    if outFname!=None:
        fsc.save_scurve_fit_file(outFname,flex,noise,ampl,cs,counts)
    print("done")
    thr0=0
    print(chanmask)
    for ich in chanmask:
        flex[ich]=0
        counts[ich]=0


    vv=flex[np.where(flex>0)]
    a=nSigma
    #if a==0:
    #    a=3

    #a=3
    #print("plotting")
    #fig, ax = plt.subplots()
    #ax.plot(flex)
    #ax.plot(ampl)
    #fig.show()
    #print("done")
    if len(vv)>0:
        #meanf=np.median(vv)
        #sigmaf=np.sqrt(np.var(vv))
        #print("Max ",max(vv),"Min ",min(vv))
        #if sigmaf>50:
        #    sigmaf=50
        #vv=flex[(flex > meanf-a*sigmaf) & (flex < meanf+a*sigmaf)]
        if len(vv):
            sigmaf=np.sqrt(np.var(vv))
            meanf=np.median(vv)
            print("Max ",max(vv),"Min ",min(vv))
        thr0=meanf+nSigma*sigmaf
        print("MEAN",meanf,"RMS",sigmaf)
        thr0=min(thr0,max(vv))
    else:
        print("no channel has been fitted properly!")
        
    if thr0>2500:
        thr0=2500
    if len(counts[counts==0])>0:
        counts[counts==0]=np.median(counts[counts>0])
    print("done with fitting function")
    return thr0,counts,fit


def find_target_threshold_pool(arg):
    data=arg[0] 
    smin=arg[1] 
    smax=arg[2] 
    initNPh=arg[3] 
    initFlex=arg[4] 
    nSigma=arg[5] 
    outFname=arg[6]
    chanmask=arg[7]
    thr0, counts, fit = find_target_threshold(data, smin, smax, initNPh, initFlex, chanmask, nSigma, outFname)
    return thr0, counts

def find_target_vtrim(data, smin, smax, counts,chanmask, nSigma=5, return_channels=False):
    """Vtrim at which trimbit 63 brings the channels to their target counts.

    ``counts`` is modified in place (masked channels get the median). With
    ``return_channels`` the vtrim found for every channel is returned too."""
    if (data.shape[0]>1):
        sstep=(smax-smin)/(data.shape[0]-1)
    else:
        sstep=1
        print("NO SCAN!")
    vtrim = np.arange(smin, smax+sstep, sstep)[:data.shape[0]]
    inds=np.arange(0, vtrim.shape[0])
    if sstep>0 and get_sign():
        inds=np.flip(inds,0)
    if sstep<0 and get_sign()==False:
        inds=np.flip(inds,0)
    # Walk the scan from the baseline end and take the first vtrim where the
    # counts exceed the channel's target; the last visited vtrim if never.
    exceed = data[inds] > np.asarray(counts)[None, :]
    first = np.where(exceed.any(axis=0), exceed.argmax(axis=0), len(inds) - 1)
    flex = vtrim[inds][first].astype(np.float64)


    #print("flex\n",flex)
    #print("counts\n",counts)
    #vtrim0=600
    if get_sign():
        vtrim0=800
    else:
        vtrim0=1500

    for ich in chanmask:
        counts[ich]=0

    vv=flex[np.where(counts>0)]
    a=nSigma
    if a==0:
        a=3

    #a=2

    if len(vv)>0:
        meanf=np.median(vv)
        sigmaf=np.sqrt(np.var(vv))
        print("Median vtrim ",meanf," Sigma vtrim ",sigmaf)
        vtrim0=meanf-nSigma*sigmaf
    else:
        print("all counts are 0!")
    try:
        vtrim0=max(vtrim0,min(vv))
    except:
        print('bad vtrim!')

    if len(counts[counts==0])>0:
        counts[counts==0]=np.median(counts[counts>0])

    #if vtrim0<600:
    #    vtrim0=600   
    #if vtrim0<600:
    #    vtrim0=600     
    if return_channels:
        return vtrim0, flex
    return vtrim0

def find_trimbits(data, counts, smin=0, smax=63):
    if data.shape[0] <= 1:
        raise ValueError("trimbit scan needs more than one step")
    sstep=(smax-smin)/(data.shape[0]-1)

    trims = np.arange(smin, smax+sstep, sstep)[:data.shape[0]]

    inds=np.arange(0, trims.shape[0])
    if get_sign()==False:
        inds=np.flip(inds,0)

    # First trimbit (in walk order) where the counts exceed target - sqrt(target)
    # and the point at the next array index does too (the last index needs no
    # neighbour); the last visited trimbit if no point qualifies.
    target = np.asarray(counts) - np.sqrt(np.asarray(counts))
    above = data > target[None, :]
    above_next = np.vstack([above[1:], np.ones((1, above.shape[1]), dtype=bool)])
    ok = (above & above_next)[inds]
    first = np.where(ok.any(axis=0), ok.argmax(axis=0), len(inds) - 1)
    tb = trims[inds][first].astype(np.int32)
    return np.clip(tb, 0, 63)


# ------------------------------------------------------------------ steps
def _check_used(run, step, name, source_step, force):
    """The scan of ``step`` must have been taken with the current result
    ``name`` of ``source_step``."""
    used = run.read(step, f"{name}_used")
    current = run.read(source_step, name)
    if np.array_equal(used, current):
        return
    if used.ndim == 1:
        detail = f"taken with {name} {used.tolist()}, the current {name} is {current.tolist()}"
    else:
        detail = f"taken with other {name} ({int((used != current).sum())} channels differ)"
    message = f"the {step} scan was {detail}"
    if not force:
        raise StepError(message + "; acquire the scan again")
    print("WARNING:", message)


def _warn_lost(step, valid):
    lost = np.argwhere(~valid)
    if len(lost):
        print(f"WARNING: {len(lost)} frame(s) of the {step} scan were lost and are zero:",
              ", ".join(f"module {m} step {s}" for m, s in lost[:10]), "..." if len(lost) > 10 else "")


def _fit_modules(run, step, nsigma):
    """S-curve fit of every module of a threshold scan: target threshold
    (nmod), target counts and fit records (nmod, nchan)."""
    cfg = run.config
    values, data, valid = run.read_scan(step)
    _warn_lost(step, valid)
    chanmask = run.chanmask
    nmod = data.shape[0]
    fsc.sign = bool(cfg["sign"])
    vth = np.zeros(nmod, dtype=np.int32)
    counts = np.zeros((nmod, data.shape[2]), dtype=np.int32)
    fit = np.zeros((nmod, data.shape[2]), dtype=fsc.FIT_DTYPE)
    for imod in range(nmod):
        vth[imod], counts[imod], fit[imod] = find_target_threshold(
            data[imod], values[0], values[-1], cfg["nph"][imod], cfg["flex0"], chanmask[imod], nsigma, None)
    return vth, counts, fit


def analyze_threshold(run, force=False):
    """Fit the untrimmed threshold scan; target threshold per module and
    target counts per channel."""
    vth, counts, fit = _fit_modules(run, "threshold", run.config["nsigma"])
    for imod in range(len(vth)):
        print("MODULE", imod, "THRESHOLD", vth[imod])
    run.write_results("threshold", vth=vth, counts=counts, fit=fit)
    return vth


def analyze_vtrim(run, force=False):
    """Vtrim per module from the vtrim scan with trimbits 63."""
    run.require("threshold", "vth", "counts")
    cfg = run.config
    values, data, valid = run.read_scan("vtrim")
    _check_used(run, "vtrim", "vth", "threshold", force)
    _warn_lost("vtrim", valid)
    counts = run.read("threshold", "counts")
    chanmask = run.chanmask
    fsc.sign = bool(cfg["sign"])
    nmod = data.shape[0]
    vtrim = np.zeros(nmod, dtype=np.int32)
    per_channel = np.zeros((nmod, data.shape[2]))
    for imod in range(nmod):
        # find_target_vtrim fills in the counts of masked channels: on a copy
        vtrim[imod], per_channel[imod] = find_target_vtrim(
            data[imod], values[0], values[-1], counts[imod].copy(), chanmask[imod], cfg["nsigma_vtrim"],
            return_channels=True)
        print("MODULE", imod, "VTRIM", vtrim[imod])
    run.write_results("vtrim", vtrim=vtrim, per_channel=per_channel)
    return vtrim


def analyze_trimbits(run, force=False):
    """Trimbit per channel from the trimbit scan."""
    run.require("threshold", "vth", "counts")
    run.require("vtrim", "vtrim")
    values, data, valid = run.read_scan("trimbits")
    _check_used(run, "trimbits", "vth", "threshold", force)
    _check_used(run, "trimbits", "vtrim", "vtrim", force)
    _warn_lost("trimbits", valid)
    counts = run.read("threshold", "counts")
    fsc.sign = bool(run.config["sign"])
    nmod = data.shape[0]
    trimbits = np.zeros((nmod, data.shape[2]), dtype=np.int32)
    for imod in range(nmod):
        trimbits[imod] = find_trimbits(data[imod], counts[imod], values[0], values[-1])
        print("MODULE", imod, "MEDIAN TRIMBIT", np.median(trimbits[imod]), "RMS", np.sqrt(np.var(trimbits[imod])))
    run.write_results("trimbits", trimbits=trimbits)
    return trimbits


def trim_file_base(run, folder=None):
    """Path of the trimbit files without the .sn<serial> ending."""
    cfg = run.config
    folder = run.path.parent if folder is None else folder
    return f"{folder}/{cfg['name']}_{cfg['findex']}"


def write_trim_files(run, dacs=None, gaincaps=None, folder=None, force=False):
    """Write one trimbit file per module and record them in /trimfile.

    ``dacs`` (ndac, nmod) and ``gaincaps`` are what the detector reports
    after the target thresholds and vtrim were set. Without them (no
    detector) the dacs stored when the run was created are used, with vth1,
    vth2, vth3 and vtrim replaced by the results, and an existing file with
    other contents is only replaced with ``force``. Returns the file name
    without the .sn<serial> ending, which is what d.trimbits takes."""
    run.require("threshold", "vth")
    run.require("vtrim", "vtrim")
    run.require("trimbits", "trimbits")
    cfg = run.config
    vth, vtrim, trimbits = run.read("threshold", "vth"), run.read("vtrim", "vtrim"), run.read("trimbits", "trimbits")
    offline = dacs is None
    if offline:
        dacs = run.dacs
        if dacs is None:
            raise StepError("the run file has no dac values; the trimbit files can only be written with the detector")
        dacs = dacs.copy()
        for name in ("vth1", "vth2", "vth3"):
            dacs[my3.get_dac_index(name)] = vth
        dacs[my3.get_dac_index("vtrim")] = vtrim
    dacs = np.asarray(dacs, dtype=np.int32)
    gaincaps = np.int32(cfg["gaincaps"] if gaincaps is None else gaincaps)
    base = trim_file_base(run, folder)
    serials = run.serials
    contents, files = [], []
    for imod in range(run.nmod):
        files.append(f"{base}.sn{int(serials[imod]):04d}")
        # the same trimbit for the three counters of a channel
        contents.append((gaincaps, dacs[:, imod].copy(), np.repeat(trimbits[imod], 3).astype(np.int32)))
    if offline and not force:
        for fname, (gain, d, tb) in zip(files, contents):
            try:
                old = np.fromfile(fname, dtype=np.int32)
            except FileNotFoundError:
                continue
            if not np.array_equal(old, np.concatenate([[gain], d, tb])):
                raise StepError(f"{fname} exists with other contents; pass force to replace it")
    for fname, (gain, d, tb) in zip(files, contents):
        my3.write_my3_trimbits_new(fname, gain, d, tb)
        print("Wrote to trimbit file", fname)
    run.write_results("trimfile", attrs={"gaincaps": int(gaincaps)}, dacs=dacs, trimbits=trimbits,
                      files=np.array(files))
    return base


def analyze_trimfile(run, force=False):
    """The trimfile step without detector, see write_trim_files."""
    return write_trim_files(run, force=force)


def analyze_verify(run, force=False):
    """Fit the threshold scan taken with the trimbit files loaded."""
    for name, source in (("vth", "threshold"), ("vtrim", "vtrim"), ("trimbits", "trimbits")):
        run.require(source, name)
    run.read_scan("verify")
    for name, source in (("vth", "threshold"), ("vtrim", "vtrim"), ("trimbits", "trimbits")):
        _check_used(run, "verify", name, source, force)
    vth, counts, fit = _fit_modules(run, "verify", 0)
    for imod in range(len(vth)):
        flex = fit[imod]["flex"][fit[imod]["flex"] > 0]
        print("MODULE", imod, "TRIMMED THRESHOLD median", np.median(flex) if len(flex) else 0,
              "RMS", np.std(flex) if len(flex) else 0)
    run.write_results("verify", fit=fit)
    report_dispersion(run)
    return fit


def report_dispersion(run):
    for label, step in (("before", "threshold"), ("after", "verify")):
        if run.has(step, "fit"):
            flex = run.read(step, "fit")["flex"]
            v = flex[flex > 0]
            if len(v):
                print("THRESHOLD DISPERSION", label, "trimming: median", np.median(v), "RMS", np.std(v),
                      "channels", len(v))


ANALYSIS = {"threshold": analyze_threshold, "vtrim": analyze_vtrim, "trimbits": analyze_trimbits,
            "trimfile": analyze_trimfile, "verify": analyze_verify}


def analyze_step(run, step, force=False):
    """Compute the results of one step from its recorded scan."""
    if step not in ANALYSIS:
        raise KeyError(f"unknown step '{step}', the steps are {', '.join(STEPS)}")
    print(f"*** Analysing step {step}")
    return ANALYSIS[step](run, force=force)


def analyze(run, steps=None, force=False):
    """Analyse ``steps`` in order; by default every step with a recorded scan."""
    if steps is None:
        steps = [s for s in SCAN_STEPS if run.has_scan(s)]
    for step in ordered(steps):
        analyze_step(run, step, force=force)


def ordered(steps):
    """``steps`` in the order of the trimming, checked for unknown names."""
    unknown = [s for s in steps if s not in STEPS]
    if unknown:
        raise KeyError(f"unknown step(s) {unknown}, the steps are {', '.join(STEPS)}")
    return [s for s in STEPS if s in steps]


# ---------------------------------------------------- configuration file
def continue_run(cfg, gain):
    """The existing run file of a gain mode, with the analysis settings of
    the configuration. The settings the scans were recorded with must be the
    ones of the configuration."""
    path = trimconfig.run_path(cfg, gain)
    if not path.exists():
        raise StepError(f"no run file {path}: 'threshold' must be among the steps to start a new run")
    run=TrimRun(path)
    old=run.config
    recorded=dict(exptime=cfg["exptime"], highvoltage=cfg["highvoltage"], vicin=cfg["vicin"],
                  settings=trimconfig.SETTINGS_NAME[gain["settings"]],
                  threshold_scan=(gain["minthr"], cfg["maxthr"], cfg["thrstep"]))
    differ=[f"{key} is {value} in the configuration, the run was taken with {old[key]}"
            for key, value in recorded.items() if old[key]!=value]
    if differ:
        raise StepError(f"{path.name}: " + "; ".join(differ)
                        + ". Start a new run with 'threshold' among the steps to change this")
    nmod=run.nmod
    new=dict(nsigma=float(cfg["nsigma"]), nsigma_vtrim=float(cfg["nsigma_vtrim"]),
             nph=trimconfig.per_module_nph(cfg, nmod), write_raw=cfg["write_raw"])
    chanmask=trimconfig.chanmask_lists(cfg, nmod)
    changed={key: (old[key], value) for key, value in new.items() if old[key]!=value}
    if run.chanmask!=chanmask:
        changed["chanmask"]=("...", "...")
        run.set_chanmask(chanmask)
    run.set_config(**new)
    for key, (was, now) in changed.items():
        print(f"NOTE {key} changed" + ("" if key=="chanmask" else f" from {was} to {now}")
              + ": it takes effect in the steps that are analysed again")
    return run


def analyze_config(cfg, gain):
    """Run the steps of the configuration ``cfg`` for one of its gain modes
    on the existing run file, without detector. Returns the TrimRun and the
    scan viewers of the figures."""
    run = continue_run(cfg, gain)
    print("analysing", run.path, "steps", cfg["steps"])
    run.set_source(cfg.get("source", ""), cfg.get("source_file", ""))
    viewers = []
    try:
        for step in cfg["steps"]:
            analyze_step(run, step, force=cfg["force"])
            if cfg["plot"]:
                viewers.extend(plot_step(run, step))
    finally:
        print(run.summary())
    return run, viewers


# ------------------------------------------------------------------ plots
def plot_step(run, step):
    """Figures of one step; returns the scan viewers, which must be kept
    alive for the figures to stay interactive."""
    import matplotlib.pyplot as plt
    import plot_scan as psc

    viewers = []
    if run.has_scan(step):
        values, data, valid = run.read_scan(step)
        sstep = values[1] - values[0]
        viewer = psc.plot_thrscan(np.concatenate(data, axis=1), values[0], values[-1], sstep)
        if run.has(step, "fit"):
            viewer.set_fit(np.concatenate(run.read(step, "fit")), fsc.evaluate)
        viewers.append(viewer)
    if step == "threshold" and run.has(step, "counts"):
        fig, ax = plt.subplots()
        ax.plot(np.concatenate(run.read(step, "counts")))
        ax.set_xlabel("Channel")
        ax.set_ylabel("Target counts")
        fig.show()
    if step == "trimbits" and run.has(step, "trimbits"):
        trimbits = run.read(step, "trimbits")
        fig, ax = plt.subplots()
        ax.plot(np.concatenate(trimbits))
        ax.set_xlabel("Channel")
        ax.set_ylabel("Trimbit")
        fig.show()
        fig1, ax1 = plt.subplots()
        for imod in range(len(trimbits)):
            psc.plot_histogram(ax1, psc.histogram(trimbits[imod], 0, 64, 1), color=f"C{imod % 10}",
                               label=f"module {imod}")
        ax1.set_xlabel("Trimbit")
        ax1.set_ylabel("Channels")
        ax1.legend()
        fig1.show()
    if step == "verify" and run.has(step, "fit") and run.has("threshold", "fit"):
        fig2, ax2 = psc.plot_threshold_dispersion(run.read("threshold", "fit")["flex"],
                                                  run.read("verify", "fit")["flex"])
        fig2.show()
    return viewers
