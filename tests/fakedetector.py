"""A simulated Mythen3 for testing the trimming without hardware.

FakeMythen3 has the part of the slsdet interface that the trimming uses and a
simple model of the detector behind it. Every channel has its own threshold
(inflection point of the S-curve, in DAC units); a trimbit moves it up by a
step that grows as vtrim is lowered, with no effect at vtrim 2800. Towards
low thresholds the counts run into the noise, which moves with the channel.

    d = FakeMythen3(nmod=2)
    rx = d.receivers()

Setting ``settings`` puts vth1-3 and vtrim back to their defaults, as loading
settings on the real detector may: a step that relies on dacs set before it
configured the detector fails here.
"""
from pathlib import Path

import numpy as np
from scipy.special import erf

import read_mythen as my3
from slsdet import dacIndex, detectorSettings, runStatus  # noqa: F401

NCHAN = 1280
NDAC = 16
DAC_DEFAULT = 2800


class _Dac:
    def __init__(self, values):
        self._v = values                      # view of one row of the dac array

    def __getitem__(self, i):
        return int(self._v[i])

    def __setitem__(self, i, value):
        self._v[i] = int(value)

    def __repr__(self):
        return repr(self._v.tolist())


class _Dacs:
    def __init__(self, nmod):
        object.__setattr__(self, "_array", np.full((NDAC, nmod), 1000, dtype=np.int64))
        for name in ("vth1", "vth2", "vth3", "vtrim"):
            self._array[my3.get_dac_index(name)] = DAC_DEFAULT

    def __getattr__(self, name):
        if name not in my3.dacnames[:NDAC]:
            raise AttributeError(name)
        return _Dac(self._array[my3.get_dac_index(name)])

    def __setattr__(self, name, value):
        if name not in my3.dacnames[:NDAC]:
            raise AttributeError(name)
        self._array[my3.get_dac_index(name)] = int(value)

    def to_array(self):
        return self._array.copy()


class _Receiver:
    def __init__(self, det, imod):
        self.det, self.imod = det, imod

    def receive_one_frame(self, verbose=0):
        return self.det._pop(self.imod)


class FakeMythen3:
    def __init__(self, nmod=2, seed=0, plateau=2000.0, spread=20.0, noise=12.0, serials=None, lose=()):
        """``lose`` is a list of (module, frame) whose data does not arrive."""
        rng = np.random.default_rng(seed)
        self.hostname = [f"fake{i}" for i in range(nmod)]
        self.nmod = nmod
        self._serials = list(serials) if serials is not None else [100 + i for i in range(nmod)]
        self.dacs = _Dacs(nmod)
        self.dr = 32
        self.exptime = 0.0
        self.counters = [0, 1, 2]
        self.findex = 0
        self.fname = "run"
        self.fpath = "."
        self.fwrite = 0
        self.rx_zmqstream = 1
        self.rx_zmqfreq = 1
        self.highvoltage = 200
        self.status = runStatus.IDLE
        self.rx_framescaught = [0] * nmod
        self._settings = detectorSettings.STANDARD
        self._gaincaps = 0
        self._trimbits = np.zeros((nmod, NCHAN, 3), dtype=np.int64)
        self._queue = [[] for _ in range(nmod)]
        self._frame = 0
        self._receiving = False
        self._lose = set(lose)
        self._rng = rng
        self.log = []                         # (what, value) of the calls worth checking
        # the detector itself
        self.flex = (1160 + rng.normal(0, 8, nmod)[:, None] + rng.normal(0, spread, (nmod, NCHAN)))
        self.plateau = plateau * rng.normal(1, 0.05, (nmod, NCHAN))
        self.noise = noise
        self.dead = []                        # (module, channel) that never count

    # ------------------------------------------------------------ interface
    def receivers(self):
        return [_Receiver(self, imod) for imod in range(self.nmod)]

    def getModuleId(self):
        return list(self._serials)

    def getGainCaps(self):
        return [self._gaincaps] * self.nmod

    def setGainCaps(self, value):
        self._gaincaps = int(value)
        self.log.append(("gaincaps", int(value)))

    @property
    def settings(self):
        return self._settings

    @settings.setter
    def settings(self, value):
        self._settings = value
        for name in ("vth1", "vth2", "vth3", "vtrim"):
            setattr(self.dacs, name, DAC_DEFAULT)
        self.log.append(("settings", value))

    @property
    def trimval(self):
        return int(self._trimbits[0, 0, 0])

    @trimval.setter
    def trimval(self, value):
        self._trimbits[...] = int(value)

    @property
    def trimbits(self):
        raise AttributeError("write only")

    @trimbits.setter
    def trimbits(self, base):
        """Load <base>.sn<serial>: gain, dacs and trimbits of every module."""
        for imod, sn in enumerate(self._serials):
            fname = f"{base}.sn{int(sn):04d}"
            if not Path(fname).exists():
                raise RuntimeError(f"fake detector: no trimbit file {fname}")
            gain, dacs, tb = my3.read_my3_trimbits_new(fname)
            self._gaincaps = int(gain[0])
            self.dacs._array[:, imod] = dacs[:NDAC]
            self._trimbits[imod] = tb.reshape(NCHAN, 3)
        self.log.append(("trimbits", str(base)))

    def setScan(self, sp):
        pass

    def startReceiver(self):
        self._receiving = True
        self._frame = 0
        self.rx_framescaught = [0] * self.nmod
        self._queue = [[] for _ in range(self.nmod)]

    def stopReceiver(self):
        self._receiving = False
        for q in self._queue:                 # the end-of-acquisition message
            q.append((None, {"frameIndex": -1, "data": 0}))

    def startDetector(self):
        if not self._receiving:
            raise RuntimeError("fake detector: startDetector without receiver")
        for imod in range(self.nmod):
            frame = self._expose(imod)
            if (imod, self._frame) in self._lose:
                frame = None
            self._queue[imod].append((frame, {"frameIndex": self._frame, "data": 1}))
            self.rx_framescaught[imod] += 1
        self._frame += 1

    # ---------------------------------------------------------------- model
    def trim_step(self, imod):
        """Threshold shift per trimbit (DAC) at the vtrim of module imod."""
        return 3.0 * (2800 - self.dacs.vtrim[imod]) / 2800

    def _expose(self, imod):
        out = []
        for ic in self.counters:
            vth = (self.dacs.vth1, self.dacs.vth2, self.dacs.vth3)[ic][imod]
            shift = self._trimbits[imod, :, ic] * self.trim_step(imod)
            flex = self.flex[imod] + shift
            mean = (0.5 * self.plateau[imod] * (1 + erf((flex - vth) / (self.noise * np.sqrt(2))))
                    * (1 + 0.0005 * np.clip(flex - vth, 0, None)))
            mean = mean + 1e5 * np.exp(-np.clip(vth - shift - 850, -100, None) / 15)
            counts = self._rng.poisson(mean)
            for m, ch in self.dead:
                if m == imod:
                    counts[ch] = 0
            out.append(counts)
        return np.concatenate(out).astype(np.uint32)

    def _pop(self, imod):
        if not self._queue[imod]:
            raise RuntimeError("fake detector: no frame to receive")
        return self._queue[imod].pop(0)
