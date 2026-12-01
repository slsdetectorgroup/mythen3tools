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

def find_target_vtrim(data, smin, smax, counts,chanmask, nSigma=5):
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
    return vtrim0

def find_trimbits(data, counts, smin=0, smax=63):
    print(data.shape,smin,smax)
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


def trim_f(d,rx,minthr, maxthr, thrstep, nph, chanmask, nsigma=5, verbose=1):
    
    counters=d.counters
    nmod=len(d.hostname)
    nph=per_module_nph(nph, nmod)
    #sp=scanParameters()

    fn=d.fname
    ind=d.findex
    
    d.rx_zmqstream=1
    d.rx_zmqfreq=1

    ###########################################################
    # Threshold scan with trimbits=0 to find target threshold
    ###########################################################
    #sp.enable=1
    #sp.startOffset=minthr
    #sp.stopOffset=maxthr
    #sp.stepSize=thrstep
    #sp.dacSettleTime_ns = int(50e6)
    
    threshold=np.arange(minthr, maxthr+thrstep,thrstep)
    d.trimval=0
    d.dacs.vtrim=2800
    
    ncol=1280

    nrow = len(threshold)
    vth= np.zeros((len(counters),nmod), dtype = np.int32)
    counts= np.zeros((3,nmod,1280), dtype = np.int32)
    fit_before = np.zeros((3,nmod,1280), dtype=fsc.FIT_DTYPE)   # S-curve fit per channel, zero if not fitted
    data_thr = np.zeros((3,nmod,nrow,ncol), dtype =  to_dtype(d.dr))
    #ii=0
    outfname=None
    ff=1500
    dac=dacIndex.VTH1
    for ic in [0]:#counters:
        d.findex=ind
        d.fname=fn+'_TB0_c'+str(ic)
        d.counters=[ic]
        d.dacs.vth1=2800
        d.dacs.vth2=2800
        d.dacs.vth3=2800    
        if ic==0:
            dac=dacIndex.VTH1
        elif ic==1:
            dac=dacIndex.VTH2
        elif ic==2:
            dac=dacIndex.VTH3
        print("*** Threshold scan counter",ic)
        with timer.step(f"threshold scan c{ic}"):
            data_thr[ic]= scan(d,rx,dac, minthr, maxthr, thrstep)
        with timer.step(f"plot threshold scan c{ic}"):
            viewer=psc.plot_thrscan(np.concatenate(data_thr[ic],axis=1), minthr, maxthr, thrstep)
        
        # The fit takes ~50 ms per module with aare, so the modules are
        # fitted one after the other in this process (no worker pool).
        print("*** Fitting counter",ic)
        with timer.step(f"threshold fit c{ic}"):
            for imod in range(nmod):
                if ic>0:
                    ff=vth[0,imod]
                if verbose==1:
                    outfname=str(d.fpath)+'/thrdisp_'+fn+'_TB0_c'+str(ic)+'_d'+str(imod)+'_'+str(ind)+'.dat'
                print('**badchans',chanmask[imod])
                vth[ic,imod],counts[ic,imod],fit_before[ic,imod]=find_target_threshold(data_thr[ic,imod], minthr, maxthr, nph[imod], ff, chanmask[imod], nsigma, outfname)
                print ("MODULE",imod,"COUNTER",ic,"THRESHOLD",vth[ic,imod]);
            viewer.set_fit(np.concatenate(fit_before[ic]), fsc.evaluate)
                   
        
        fig, ax = plt.subplots()
        ax.plot(np.concatenate(counts[ic]))
        fig.show()
    for ic in range(1,3):
        for imod in range(nmod):
            vth[ic,imod]= vth[0,imod]
            counts[ic,imod]=counts[0,imod]
        

    ###########################################################
    # Vtrim scan with trimbits=63 to find target vtrim
    ###########################################################


    vtrimMin=0
    #vtrimMin=600
    vtrimMax=2800
    vtrimStep=20

    dac=dacIndex.VTRIM
    vtrims=np.arange(vtrimMin, vtrimMax+vtrimStep,vtrimStep)

    d.trimval=63

    nrow = len(vtrims)
    vtrim= np.zeros((3,nmod), dtype = np.int32)
    data_vtrim = np.zeros((3,nmod,nrow,ncol), dtype =  to_dtype(d.dr))
    #ii=0
    outfname=None
    #######################
    # To speed up the process, I find Vtrim only for counter 0 assuming that the others are similar
    ######################

    for ic in [0]: #counters:

        d.findex=ind
        d.fname=fn+'_TB63_c'+str(ic)

        d.counters=[ic]

        ncol=1280

        d.dacs.vth1=2800
        d.dacs.vth2=2800
        d.dacs.vth3=2800
        
        if ic==0:
            print("counter",ic)
            print(vth[ic])
            for imod in range(nmod):
                d.dacs.vth1[imod]=vth[ic,imod]
            print(d.dacs.vth1)
        elif ic==1:
            print("counter",ic)
            print(vth[ic])
            for imod in range(nmod):
                d.dacs.vth2[imod]=vth[ic,imod]
            print(d.dacs.vth2)
        elif ic==2:
            print("counter",ic)
            print(vth[ic])
            for imod in range(nmod):
                d.dacs.vth3[imod]=vth[ic,imod]
            print(d.dacs.vth3)
        
        
        
        nodata=1
        Vtrim= np.zeros(nmod, dtype = np.int32)
        if verbose==1:
            outfname=str(d.fpath)+'/vtrimdisp_'+fn+'_TB63_c'+str(ic)+'_'+str(ind)+'.dat'

        #results = [pool.apply(find_target_threshold, args=(data_thr[ic,imod], minthr, maxthr, nph, ff, nsigma, outfname,)) for imod in range(nmod)]
        print("*** Vtrim scan counter",ic)
        with timer.step(f"vtrim scan c{ic}"):
            data_vtrim[ic]= scan(d,rx,dac,  vtrimMin, vtrimMax,vtrimStep)
        with timer.step(f"plot vtrim scan c{ic}"):
            psc.plot_thrscan(np.concatenate(data_vtrim[ic],axis=1), vtrimMin, vtrimMax, vtrimStep)
        with timer.step(f"vtrim fit c{ic}"):
            for imod in range(nmod):
                print("*** Finding Vtrim module",imod,"counter",ic)
                vtrim[ic,imod]=find_target_vtrim(data_vtrim[ic,imod], vtrimMin, vtrimMax, counts[ic,imod],chanmask[imod],3)
                print("MODULE",imod,"VTRIM",ic,"IS",vtrim[ic,imod])

    for imod in range(nmod):
        aa=np.where(vtrim[:,imod]>0)
        Vtrim[imod]=vtrim[0,imod] #np.mean(vtrim[aa,imod])
        print("MODULE",imod,"AVERAGE VTRIM","IS",Vtrim[imod])

    """
        
    for imod in range(nmod):
        Vtrim[imod]=600

    
    """

    ###########################################################
    # Trimbit scan  to find target trimbits
    ###########################################################

    for imod in range(nmod):
        d.dacs.vtrim[imod]=int(Vtrim[imod])

    tbMin=0
    tbMax=63
    tbStep=1

    dac=dacIndex.TRIMBIT_SCAN
    
    trims=np.arange(tbMin, tbMax+tbStep,tbStep)

    nrow = len(trims)
    trimbits= np.zeros((3*1280,nmod), dtype = np.int32)
    data_trim = np.zeros((3,nmod,nrow,ncol), dtype =  to_dtype(d.dr))
    outfname=None
    for ic in [0]: #counters:

        d.findex=ind
        d.fname=fn+'_TBscan_c'+str(ic)

        d.counters=[ic]

        ncol=1280

        d.dacs.vth1=2800
        d.dacs.vth2=2800
        d.dacs.vth3=2800
        
        if ic==0:
            for imod in range(nmod):
                d.dacs.vth1[imod]=vth[ic,imod]
        elif ic==1:
            for imod in range(nmod):
                d.dacs.vth2[imod]=vth[ic,imod]
        elif ic==2:
            for imod in range(nmod):
                d.dacs.vth3[imod]=vth[ic,imod]

        if verbose==1:
            outfname=str(d.fpath)+'/trimdisp_'+fn+'_TB63_c'+str(ic)+'_'+str(ind)+'.dat'
        print("*** Trimbit scan counter",ic)
        print("vtrim is ",d.dacs.vtrim)

        with timer.step(f"trimbit scan c{ic}"):
            data_trim[ic]= scan(d,rx,dac, tbMin, tbMax, tbStep)
        with timer.step(f"plot trimbit scan c{ic}"):
            psc.plot_thrscan(np.concatenate(data_trim[ic],axis=1), tbMin, tbMax, tbStep)
        with timer.step(f"trimbit fit c{ic}"):
            for imod in range(nmod):
                print("*** Finding trimbits module",imod,"counter",ic)
                trimbits[ic::3,imod]=find_trimbits(data_trim[ic,imod], counts[ic,imod], tbMin, tbMax)
                print("MODULE",imod,"MEAN TRIMBITS COUNTER",ic,"IS",np.median(trimbits[ic::3,imod]),"RMS",np.sqrt(np.var(trimbits[ic::3,imod])))
        

    for ic in range(1,3):
        for imod in range(nmod):
            trimbits[ic::3,imod]=trimbits[0::3,imod]
        
    print(Vtrim)
    return vth,Vtrim,trimbits,fit_before
        

    ###########################################################
    # Test trimming
    ###########################################################

def test_trimming(d,rx,minthr, maxthr, thrstep, nph, chanmask, verbose=1):
    
    counters=d.counters
    nmod=len(d.hostname)
    nph=per_module_nph(nph, nmod)
    fn=d.fname
    ind=d.findex

    d.rx_zmqstream=1
    d.rx_zmqfreq=1

###########################################################
# Threshold scan with trimbits=0 to find target threshold
###########################################################

    
    threshold=np.arange(minthr, maxthr+thrstep,thrstep)

    
    ncol=1280

    nrow = len(threshold)
    vth= np.zeros((len(counters),nmod), dtype = np.int32)
    counts= np.zeros((3,nmod,ncol), dtype = np.int32)
    fit_after = np.zeros((3,nmod,ncol), dtype=fsc.FIT_DTYPE)   # S-curve fit per channel after trimming
    data_thr = np.zeros((3,nmod,nrow,ncol), dtype =  to_dtype(d.dr))
    #ii=0
    outfname=None

    ff=1500
    for ic in [0]:#counters:
        d.findex=ind
        d.fname=fn+'_trimmed_c'+str(ic)
        d.counters=[ic]
        d.dacs.vth1=2800
        d.dacs.vth2=2800
        d.dacs.vth3=2800     
        if ic==0:
            dac=dacIndex.VTH1
        elif ic==1:
            dac=dacIndex.VTH2
        elif ic==2:
            dac=dacIndex.VTH3
        if verbose==1:
            outfname=str(d.fpath)+'/thrdisp_'+fn+'_trimmed_c'+str(ic)+'_'+str(ind)+'.dat'
        with timer.step(f"test scan c{ic}"):
            data_thr[ic]= scan(d,rx,dac, minthr, maxthr, thrstep)
        print("*** Fitting trimmed scan counter",ic)
        with timer.step(f"test fit c{ic}"):
            for imod in range(nmod):
                if verbose==1:
                    outfname=str(d.fpath)+'/thrdisp_'+fn+'_trimmed_c'+str(ic)+'_d'+str(imod)+'_'+str(ind)+'.dat'
                vth[ic,imod],counts[ic,imod],fit_after[ic,imod]=find_target_threshold(data_thr[ic,imod], minthr, maxthr, nph[imod], ff, chanmask[imod], 0, outfname)
                fitted=fit_after[ic,imod]["flex"][fit_after[ic,imod]["flex"]>0]
                print("MODULE",imod,"COUNTER",ic,"TRIMMED THRESHOLD median",np.median(fitted) if len(fitted) else 0,"RMS",np.std(fitted) if len(fitted) else 0)
        """       
        flex,noise,ampl,cs,cc=fsc.fit_all(threshold,data_thr[ic])

        if outfname!=None:
            fsc.save_scurve_fit_file(outfname,flex,noise,ampl,cs,counts)
    print("THRESHOLD",ic,"MEAN",np.mean(flex[flex>0]),"RMS",np.sqrt(np.var(flex[flex>0]))," MEAN COUNTS",np.mean(cc))
        """

        """
        nsigma=0  
        pool = mp.Pool(processes=nmod)
        args=[]
        for imod in range(nmod):
            #if len(nph)==1:
            #    nph1=nph
            #else:
            #    nph1=nph[imod]
            arg=[]
            arg.append(data_thr[ic,imod])
            arg.append(minthr)
            arg.append(maxthr)
            arg.append(nph[imod])
            arg.append(ff) 
            arg.append(nsigma) 
            if verbose==1:
                outfname=str(d.fpath)+'/thrdisp_'+fn+'_trimmed_c'+str(ic)+'_d'+str(imod)+'_'+str(ind)+'.dat'
            arg.append(outfname)
            arg.append(chanmask[imod])
            args.append(arg)
        #pool = mp.Pool(processes=nmod)
        #results = [pool.apply(find_target_threshold, args=(data_thr[ic,imod], minthr, maxthr, nph, ff, nsigma, outfname,)) for imod in range(nmod)]
        print("*** Fitting counter",ic)
        results = pool.map(find_target_threshold_pool, args)
        #print(results)
        for imod in range(nmod):
            vth[ic,imod],counts[ic,imod]=results[imod]
            print ("MODULE",imod,"COUNTER",ic,"THRESHOLD",vth[ic,imod]);

        
    for ic in range(1,3):
        for imod in range(nmod):
            vth[ic,imod]= vth[0,imod]
            counts[ic,imod]=counts[0,imod]

        #for imod in range(nmod):
         #   vth[ic,imod],counts[ic,imod]=find_target_threshold(data_thr[ic,imod], minthr, maxthr, nph, ff, nsigma, outfname)
    """

    return data_thr,vth,fit_after
        

        
        

def trim(ff, d,rx,minthr, maxthr, thrstep,nph, nsigma, chanmask, verbose=1):
    
    sn=d.getModuleId()
    #sn=d.getSerialNumber()
    print(sn)

    

    nmod=len(d.hostname)
    nph=per_module_nph(nph, nmod)      # None: noise cut from the data; fails here, before any scan, if the list is too short

    print("starting trimming", d.settings, minthr, maxthr, thrstep)
    timer.reset()
    start = time.time()
    vth,vtrim,trimbits,fit_before=trim_f(d,rx,minthr, maxthr, thrstep,nph, chanmask, nsigma, verbose)

    end = time.time()
    d.counters=[0,1,2]
    print("*** AFTER TRIMMING ***")
    for imod in range(nmod):
        d.dacs.vth1[imod]=vth[0,imod]
        d.dacs.vth2[imod]=vth[1,imod]
        d.dacs.vth3[imod]=vth[2,imod]
        d.dacs.vtrim[imod]=vtrim[imod]
        print("MODULE", imod, "THRESHOLDS ARE",vth[:,imod])
        print("VTRIM IS",vtrim[imod])

    print('Trimming required:',end - start,'seconds')
    dacs= d.dacs.to_array()

    gain=d.getGainCaps()[0]

    #print("DACS BEFORE:",dacs)
    #print("TBs:",trimbits)
    with timer.step("write trimbit files"):
        for imod in range(nmod):
            fname=str(d.fpath)+'/'+ff+'_'+str(d.findex)+'.sn'+str(sn[imod]).zfill(4)
            my3.write_my3_trimbits_new(fname,np.int32(gain),np.int32(dacs[:,imod]),np.int32(trimbits[:,imod]))
            #my3.write_my3_trimbits(fname,np.int32(dacs[:,imod]),np.int32(trimbits[:,imod]))
            print('Wrote to trimbit file',fname)

    fname=str(d.fpath)+'/'+ff+'_'+str(d.findex)
    d.trimbits=fname
    print(chanmask)
    tdata,vth,fit_after=test_trimming(d,rx,minthr+100, maxthr+100, thrstep,nph,  chanmask, verbose)
 
    end = time.time()
    print('Including testing:',end - start,'seconds')



    d.counters=[0,1,2]
    """
    print("*** AFTER CALIBRATION ***")
    for imod in range(nmod):
        d.dacs.vth1[imod]=vth[0,imod]
        d.dacs.vth2[imod]=vth[1,imod]
        d.dacs.vth3[imod]=vth[2,imod]
        d.dacs.vtrim[imod]=vtrim[imod]
        print("MODULE",imod,"THRESHOLDS ARE",vth[:,imod])
        print("VTRIM IS",vtrim[imod])

        dacs= d.dacs.to_array()

        #a=d.getSerialNumber()
        gain=d.getGainCaps()

        #for imod in range(nmod):
        fname=str(d.fpath)+'/'+ff+'_recal_'+str(d.findex)+'.sn'+str(sn[imod]).zfill(4)
        my3.write_my3_trimbits_new(fname,np.int32(gain),np.int32(dacs[:,imod]),np.int32(trimbits[:,imod]))
        print('Wrote to trimbit file',fname)
        
    """
    fname=str(d.fpath)+'/'+ff+'_'+str(d.findex)
    d.trimbits=fname

    for ic in range(1):#range(0,3):
        data=tdata[ic]
        sstep=(maxthr-minthr)/(data.shape[1]-1)
        #print(data.shape,np.concatenate(data,axis=1).shape,np.arange(minthr,maxthr+sstep,sstep).shape )
        with timer.step(f"plot test scan c{ic}"):
            viewer=psc.plot_thrscan(np.concatenate(data,axis=1), minthr+100, maxthr+100, sstep)
            viewer.set_fit(np.concatenate(fit_after[ic]), fsc.evaluate)


    fig, ax = plt.subplots()
    ax.plot(np.concatenate(trimbits))
    fig.show()

    fig1, ax1 = plt.subplots()
    for imod in range(nmod):
        for ic in range(3):
            psc.plot_histogram(ax1, psc.histogram(trimbits[ic::3,imod], 0, 64, 1), color=f"C{ic}",
                               label=f"module {imod} counter {ic}")
    ax1.set_xlabel("Trimbit")
    ax1.set_ylabel("Channels")
    ax1.legend()
    fig1.show()

    # threshold dispersion before and after trimming, counter 0, all modules
    fig2, ax2 = psc.plot_threshold_dispersion(fit_before[0]["flex"], fit_after[0]["flex"])
    fig2.show()
    for label, fl in (("before", fit_before[0]["flex"]), ("after", fit_after[0]["flex"])):
        v = fl[fl > 0]
        if len(v):
            print("THRESHOLD DISPERSION", label, "trimming: median", np.median(v), "RMS", np.std(v), "channels", len(v))

    timer.report("Trimming steps")
    return vth,vtrim,trimbits

        
