"""Detector side of the trimming: record the scans and drive the steps.

The trimming is five steps (see trimrun for the file they share):

    threshold   threshold scan with trimbits 0 -> target threshold and counts
    vtrim       vtrim scan with trimbits 63    -> vtrim per module
    trimbits    trimbit scan                   -> trimbit per channel
    trimfile    write the trimbit files and load them
    verify      threshold scan with the trimbits loaded

``trim`` runs all of them, as before. ``run_steps`` runs any of them again on
an existing run file; each step configures the detector from the run file, so
it does not depend on what ran before in the same process. The scans are
stored in the run file, the receiver writes no raw files unless the
configuration says ``write_raw``. The analysis of the scans is in
trimanalysis and needs no detector.
"""
from slsdet import Mythen3,scanParameters, dacIndex
#from slsdet.lookup import view, find
from patterntools.zmqreceiver import ZmqReceiver
from detConf_module import *
from thrScan import *
import numpy as np
import plot_scan as psc 
import fit_scurve as fsc
import matplotlib.pyplot as plt
import sys
import read_mythen as my3
import time
from steptimer import timer
from pathlib import Path
from slsdet import detectorSettings
from trimrun import TrimRun, StepError, STEPS, SCAN_STEPS, scan_values
from trimanalysis import *
import trimanalysis
import trimconfig


def search_trimbits(d,rx,counts,verbose=1):
    nmod=d.nmod
    #my3.write_my3_trimbits_new(fname,gain,dacs,trimbits)
    #my3.read_my3_trimbits_new(fname)
    trimbits=np.ones((1280*3,nmod), dtype = np.int32)*32
    cbest=np.ones((nmod,1280), dtype = np.int32)*1E5
    tbest=np.ones((nmod,1280), dtype = np.int32)*32
    d.counters=[2]
    step=32
    gain=d.getGainCaps()[0]
    dacs= d.dacs.to_array()
    sn=d.getModuleId()
    step=32.
    d.trimval=32
    print(gain,dacs)
    data=np.zeros((nmod,1280), dtype =  np.int32)
    #hh=np.histogram(counts,bins=100)
    #hc=hh[0]
    #hb=hh[1]
    #b=(hb[:-1]+hb[1:])/2
    
    d.rx_zmqstream=1
    d.rx_zmqfreq=1
    d.startReceiver()
    #fig, ax = plt.subplots()
    #ax.plot(b,hc)
    for imod in range(nmod):
        print("COUNTS:",np.mean(counts[imod]),np.std(counts[imod]))
    while step>=1:

        
        d.startDetector()
        header=[]
        nf0=0
        #time.sleep(d.exptime)
        time.sleep(d.exptime)
        while d.status != runStatus.IDLE:
            time.sleep(0.01)

        nf=np.min(d.rx_framescaught)
        if nf>nf0:
            #for iframe in range(nf):
            nf0=nf
            for imod in range(nmod):
                dd, hh = rx[imod].receive_one_frame()
                if dd is not None:
                    data[imod]=dd
                if imod==0:
                    print(hh["frameIndex"])
   
        #data=acquireFrame(d,rx)
        print("Step :",step)
        for imod in range(nmod):
            for ich in range(1280):
                v0= trimbits[ich*3,imod]
                if abs(data[imod,ich]-counts[imod,ich])<abs(cbest[imod,ich]-counts[imod,ich]):
                    cbest[imod,ich]=data[imod,ich]
                    tbest[imod,ich]=v0
                if data[imod,ich]>counts[imod,ich]:
                    v1=v0-step
                if data[imod,ich]<counts[imod,ich]:
                    v1=v0+step
                if v1<0:
                    v1=0
                if v1>63:
                    v1=63
                trimbits[ich*3:ich*3+3,imod]=v1
                #print(ich,counts[imod,ich],data[imod,ich],v0,cbest[imod,ich],tbest[imod,ich],trimbits[ich*3:ich*3+3,imod])
            tname=str(d.fpath)+'/tmp'+str(int(step))+'.sn'+str(sn[imod]).zfill(4)
            gain=d.getGainCaps()[0]
            dacs= d.dacs.to_array()
            d.dacs.vth1[imod]=d.dacs.vth3[imod]
            d.dacs.vth2[imod]=d.dacs.vth3[imod]
            print(gain,dacs)
            my3.write_my3_trimbits_new(tname,np.int32(gain),np.int32(dacs[:,imod]),np.int32(trimbits[:,imod]))
            print(np.mean(data[imod]),np.std(data[imod]))
        #hh=np.histogram(data,bins=hb)
        #ax.plot(b,hh[0])
        tname=str(d.fpath)+'/tmp'+str(int(step))
        d.trimbits = tname
        print(d.dacs)
        step/=2
        #fig.show()
    d.stopReceiver()
    for imod in range(nmod):
        print("BEST:",np.mean(cbest[imod]),np.std(cbest[imod]))
        for ich in range(1280):
            trimbits[ich*3:ich*3+3,imod]=tbest[imod,ich]
    return trimbits


###########################################################
# Run file and detector configuration
###########################################################

_viewers = []   # scan viewers of the steps, kept alive so that they stay interactive


def _one(value):
    """Value of a detector property that is the same for all modules."""
    try:
        return value[0]
    except (TypeError, IndexError):
        return value


def _counter_dac(ic):
    return (dacIndex.VTH1, dacIndex.VTH2, dacIndex.VTH3)[ic]


def _set_vth(d, ic, vth):
    """All thresholds parked at 2800, the one of counter ic at vth (per module)."""
    d.dacs.vth1=2800
    d.dacs.vth2=2800
    d.dacs.vth3=2800
    dac=(d.dacs.vth1, d.dacs.vth2, d.dacs.vth3)[ic]
    for imod in range(len(vth)):
        dac[imod]=int(vth[imod])


def new_run(d, ff, minthr, maxthr, thrstep, nph, nsigma, chanmask, path=None, counter=0, write_raw=False,
            **extra):
    """Start the run file of a trimming with the detector as it is set up now
    (gain, settings, exposure time, high voltage, vicin). The file is
    <d.fpath>/<ff>_<d.findex>.h5 unless ``path`` is given; an existing file
    is replaced. ``extra`` are further configuration values, see
    trimrun.DEFAULT_CONFIG."""
    serials=d.getModuleId()
    nmod=len(d.hostname)
    nph=per_module_nph(nph, nmod)      # fails here, before any scan, if the list is too short
    settings=_one(d.settings)
    config=dict(name=ff, findex=int(d.findex), counter=counter,
                gaincaps=int(d.getGainCaps()[0]), settings=str(getattr(settings, "name", settings)).split(".")[-1],
                exptime=float(d.exptime), highvoltage=int(_one(d.highvoltage)), vicin=int(d.dacs.vicin[0]),
                dr=int(d.dr),
                threshold_scan=(minthr, maxthr, thrstep), nsigma=nsigma, nph=nph,
                sign=bool(get_sign()), write_raw=write_raw, **extra)
    if path is None:
        path=Path(str(d.fpath))/f"{ff}_{int(d.findex)}.h5"
    run=TrimRun.create(path, config, serials, chanmask, d.dacs.to_array(), overwrite=True)
    print("Trimming run file", run.path)
    return run


def apply_config(d, cfg):
    """Set up the detector as the run file says. Every step starts with
    this and then sets its own trimbits, vtrim and thresholds."""
    d.rx_zmqstream=1
    d.rx_zmqfreq=1
    d.fwrite=1 if cfg["write_raw"] else 0
    d.exptime=cfg["exptime"]
    d.highvoltage=cfg["highvoltage"]
    d.dacs.vicin=cfg["vicin"]
    d.setGainCaps(int(cfg["gaincaps"]))
    d.settings=getattr(detectorSettings, cfg["settings"])


def _scan(d, rx, run, tag, dac, rng):
    """One scan over the (start, stop, step) range: values, counts, valid."""
    cfg=run.config
    if cfg["write_raw"]:
        d.findex=cfg["findex"]
        d.fname=f"{cfg['name']}_{tag}_c{cfg['counter']}"
    start, stop, step=(int(v) for v in rng)
    data, valid=scan(d, rx, dac, start, stop, step, return_valid=True)
    return scan_values(start, stop, step), data, valid


###########################################################
# Threshold scan with trimbits=0 to find target threshold
###########################################################

def acquire_threshold(d, rx, run):
    cfg=run.config
    ic=cfg["counter"]
    apply_config(d, cfg)
    d.trimval=0
    d.dacs.vtrim=2800
    d.counters=[ic]
    _set_vth(d, ic, [])
    print("*** Threshold scan counter",ic)
    with timer.step("threshold scan"):
        values, data, valid=_scan(d, rx, run, "TB0", _counter_dac(ic), cfg["threshold_scan"])
    run.write_scan("threshold", values, data, valid)


###########################################################
# Vtrim scan with trimbits=63 to find target vtrim
###########################################################

def acquire_vtrim(d, rx, run):
    run.require("threshold", "vth")
    cfg=run.config
    ic=cfg["counter"]
    vth=run.read("threshold", "vth")
    apply_config(d, cfg)
    d.trimval=63
    d.counters=[ic]
    _set_vth(d, ic, vth)
    print("*** Vtrim scan counter",ic,"thresholds",vth)
    with timer.step("vtrim scan"):
        values, data, valid=_scan(d, rx, run, "TB63", dacIndex.VTRIM, cfg["vtrim_scan"])
    run.write_scan("vtrim", values, data, valid, vth=vth)


###########################################################
# Trimbit scan to find target trimbits
###########################################################

def acquire_trimbits(d, rx, run):
    run.require("threshold", "vth")
    run.require("vtrim", "vtrim")
    cfg=run.config
    ic=cfg["counter"]
    vth=run.read("threshold", "vth")
    vtrim=run.read("vtrim", "vtrim")
    apply_config(d, cfg)
    d.counters=[ic]
    _set_vth(d, ic, vth)
    for imod in range(len(vtrim)):
        d.dacs.vtrim[imod]=int(vtrim[imod])
    print("*** Trimbit scan counter",ic,"vtrim",vtrim)
    with timer.step("trimbit scan"):
        values, data, valid=_scan(d, rx, run, "TBscan", dacIndex.TRIMBIT_SCAN, cfg["trimbit_scan"])
    run.write_scan("trimbits", values, data, valid, vth=vth, vtrim=vtrim)


###########################################################
# Trimbit files
###########################################################

def write_and_load_trim_files(d, run):
    """Set the target thresholds (the same for the three counters) and vtrim,
    write the trimbit files with the dacs of the detector and load them."""
    run.require("threshold", "vth")
    run.require("vtrim", "vtrim")
    run.require("trimbits", "trimbits")
    vth=run.read("threshold", "vth")
    vtrim=run.read("vtrim", "vtrim")
    apply_config(d, run.config)
    d.counters=[0,1,2]
    print("*** AFTER TRIMMING ***")
    for imod in range(len(vth)):
        d.dacs.vth1[imod]=int(vth[imod])
        d.dacs.vth2[imod]=int(vth[imod])
        d.dacs.vth3[imod]=int(vth[imod])
        d.dacs.vtrim[imod]=int(vtrim[imod])
        print("MODULE", imod, "THRESHOLD IS",vth[imod],"VTRIM IS",vtrim[imod])
    with timer.step("write trimbit files"):
        base=write_trim_files(run, dacs=d.dacs.to_array(), gaincaps=d.getGainCaps()[0])
    d.trimbits=base
    return base


###########################################################
# Test trimming
###########################################################

def acquire_verify(d, rx, run):
    for step, name in (("threshold", "vth"), ("vtrim", "vtrim"), ("trimbits", "trimbits")):
        run.require(step, name)
    run.require("trimfile", "files")
    cfg=run.config
    ic=cfg["counter"]
    base=trim_file_base(run)
    apply_config(d, cfg)
    d.trimbits=base
    d.counters=[ic]
    _set_vth(d, ic, [])
    start, stop, step=cfg["threshold_scan"]
    off=cfg["verify_offset"]
    print("*** Threshold scan with the trimbits loaded, counter",ic)
    with timer.step("test scan"):
        values, data, valid=_scan(d, rx, run, "trimmed", _counter_dac(ic), (start+off, stop+off, step))
    run.write_scan("verify", values, data, valid, vth=run.read("threshold", "vth"),
                   vtrim=run.read("vtrim", "vtrim"), trimbits=run.read("trimfile", "trimbits"))
    # the scan leaves the thresholds at its last value: back to the trimmed state
    d.counters=[0,1,2]
    d.trimbits=base


ACQUIRE={"threshold": acquire_threshold, "vtrim": acquire_vtrim, "trimbits": acquire_trimbits,
         "verify": acquire_verify}


###########################################################
# Steps
###########################################################

def run_step(d, rx, run, step, analyze_only=False, plot=True, force=False):
    """Run one step on the run file: record its scan (unless analyze_only)
    and compute its results. The trimfile step writes the trimbit files and,
    with a detector, loads them."""
    if step not in STEPS:
        raise KeyError(f"unknown step '{step}', the steps are {', '.join(STEPS)}")
    if step=="trimfile":
        if analyze_only:
            analyze_step(run, step, force=force)
        else:
            write_and_load_trim_files(d, run)
    else:
        if not analyze_only:
            ACQUIRE[step](d, rx, run)
        with timer.step(f"{step} analysis"):
            analyze_step(run, step, force=force)
    if plot and step!="trimfile":
        with timer.step(f"plot {step}"):
            _viewers.extend(plot_step(run, step))


def run_steps(d, rx, run, steps=None, analyze_only=False, plot=True, force=False):
    """Run ``steps`` (all five by default) in the order of the trimming."""
    for step in ordered(STEPS if steps is None else steps):
        run_step(d, rx, run, step, analyze_only=analyze_only, plot=plot, force=force)


def trim(ff, d,rx,minthr, maxthr, thrstep,nph, nsigma, chanmask, verbose=1, write_raw=False):
    """Trim the detector as it is set up now: all five steps.

    Everything is stored in <d.fpath>/<ff>_<d.findex>.h5; any step can be run
    again later with run_steps or scripts/trimSteps.py. Returns the target
    thresholds (3 counters, nmod), vtrim (nmod) and the trimbits
    (3*1280, nmod)."""
    print("starting trimming", d.settings, minthr, maxthr, thrstep)
    run=new_run(d, ff, minthr, maxthr, thrstep, nph, nsigma, chanmask, write_raw=write_raw)
    timer.reset()
    start = time.time()
    run_steps(d, rx, run, ("threshold", "vtrim", "trimbits", "trimfile"), plot=bool(verbose))
    print('Trimming required:',time.time() - start,'seconds')
    run_steps(d, rx, run, ("verify",), plot=bool(verbose))
    print('Including testing:',time.time() - start,'seconds')

    timer.report("Trimming steps")
    print(run.summary())
    vth=np.repeat(run.read("threshold", "vth")[None,:], 3, axis=0)
    trimbits=np.repeat(run.read("trimbits", "trimbits"), 3, axis=1).T
    return vth,run.read("vtrim", "vtrim"),trimbits


###########################################################
# Trimming from a configuration file (trimconfig)
###########################################################

GAIN_MODES={"defaultGain": setDefaultMode, "highestGain": setHighestGainMode, "lowGain": setLowGainMode,
            "superHighGain": setSuperHighGainMode, "lowestGain": setLowestGainMode}


def trim_config(d, rx, cfg, gain):
    """Run the steps of the configuration ``cfg`` (trimconfig.load_config)
    for one of its gain modes; ``d`` and ``rx`` may be None with analyze_only.

    With 'threshold' among the steps (and a detector) the detector is set up
    from the configuration and a new run file is started. Otherwise the
    steps are run on the existing run file. Returns the TrimRun."""
    steps=cfg["steps"]
    ff=trimconfig.run_name(cfg, gain)
    if "threshold" in steps and not cfg["analyze_only"]:
        nmod=len(d.hostname)
        nph=trimconfig.per_module_nph(cfg, nmod)        # both fail here, before the detector is touched
        chanmask=trimconfig.chanmask_lists(cfg, nmod)
        d.exptime=cfg["exptime"]
        d.findex=cfg["findex"]
        d.dacs.vicin=cfg["vicin"]
        d.highvoltage=cfg["highvoltage"]
        d.stopReceiver()
        d.rx_zmqstream=1
        d.rx_zmqfreq=1
        GAIN_MODES[gain["gain"]](d)
        d.settings=getattr(detectorSettings, trimconfig.SETTINGS_NAME[gain["settings"]])
        d.fpath=str(trimconfig.run_folder(cfg, gain))+'/'
        d.fname=ff
        d.counters=[0,1,2]
        print("starting trimming", d.fpath, ff, gain["minthr"], cfg["maxthr"], cfg["thrstep"])
        run=new_run(d, ff, gain["minthr"], cfg["maxthr"], cfg["thrstep"], nph, cfg["nsigma"], chanmask,
                    path=trimconfig.run_path(cfg, gain), write_raw=cfg["write_raw"],
                    nsigma_vtrim=cfg["nsigma_vtrim"])
    else:
        run=continue_run(cfg, gain)
        print("continuing trimming", run.path, "steps", steps)
    run.set_source(cfg.get("source", ""), cfg.get("source_file", ""))
    timer.reset()
    try:
        run_steps(d, rx, run, steps, analyze_only=cfg["analyze_only"], plot=cfg["plot"], force=cfg["force"])
    finally:
        timer.report("Trimming steps")
        print(run.summary())
    return run
