"""S-curve fits of Mythen3 threshold scans with aare.

The model is the one used before with lmfit,

    y(th) = A/2 * (1 + erf(s*(flex - th) / (noise*sqrt(2)))) * (1 + s*cs*(flex - th))

with s = +1 (``sign`` True, counts fall with rising threshold) or -1. It is
aare's FallingScurve / RisingScurve with mu = flex, sigma = noise,
A = amplitude and C = -s*A*cs. The linear baseline p0 + p1*th is fitted by
default: p0 and p1 are kept in the fit records and included in the target
counts (the model value at the inflection point). Set ``fit_baseline`` to
False to fix the baseline at zero, which is the model of the lmfit version.

All channels of a scan are fitted in one multi-threaded call with aare's
variable-projection solver (about 30 ms for 1280 channels, 100 steps). A
channel is rejected when the fit fails or a parameter ends on a limit, which
is what the lmfit version did.

Towards the plateau end of the scan the counts run into the noise peak, and
those points must be left out of the fit. There are two ways to do that:

automatic (``init_params(flex0)``, the default)
    The cut comes from the data, see ``auto_fit_range``. The median curve of
    all channels gives the position of the S-curve edge and a short plateau
    window below it. Each channel is then followed from that window towards
    the noise: a straight line through its own plateau points is extended
    point by point, and the range ends where two points in a row lie more
    than ``NOISE_NSIGMA`` standard deviations above the line. The fit stops
    a safety margin before that point, ``NOISE_MARGIN_DOUBLINGS`` times the
    distance over which the noise doubles (measured on the median curve).
    The amplitude limits are taken from the counts in the plateau window,
    0.1 to ``AUTO_AMPL_MAX`` times the estimate: wide enough for the strips
    at the module edges, which count about twice as much as the others.
    Frames in which all channels count a burst are not taken for the edge:
    it is searched on a despiked median curve and has to rise above the
    scatter of the baseline.

expected plateau (``init_params(flex0, nph)``)
    The fit range ends 10 DAC before the counts exceed ``2*nph``, and the
    amplitude is limited to 0.1 to 2 times ``nph``. This is the behaviour of
    the lmfit version. The result depends on ``nph``: too high and noise
    points enter the fit and pull the threshold up, too low and the plateau
    or the whole channel is lost.

Module state set by ``init_params`` and ``init_fix_*`` is used by
``fit_all`` and ``fit_scurve``.
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.special import erf
from scipy.signal import argrelextrema
from scipy.ndimage import median_filter
import aare
import read_mythen as my3

sign = True
fit_baseline = True      # fit the baseline p0 + p1*th; False fixes it at zero
n_threads = min(8, os.cpu_count() or 1)
minimizer = aare.Minimizer.VarPro
max_calls = 100

# fit configuration set by init_params / init_fix_cs / init_fix_ampl;
# ampl0 None selects the automatic noise cut
_cfg = {"flex0": 1300.0, "ampl0": None, "noise0": 20.0, "cs0": 0.0005,
        "fix_cs": None, "fix_ampl": None}

NOISE_LIMITS = (5.0, 200.0)
FLEX_LIMITS = (200.0, 2800.0)
MIN_AMPL0 = 100.0        # smallest expected plateau accepted by init_params

# automatic noise cut, see auto_fit_range
EDGE_NSIGMA = 3.5              # the plateau window starts this many edge widths below the edge
PLATEAU_WINDOW = 30.0          # width of the plateau window (DAC)
NOISE_ONSET_GUARD = 30.0       # the window stays this far from the noise onset of the median curve (DAC)
NOISE_NSIGMA = 4.0             # a point this far above the plateau line counts as noise
NOISE_MARGIN_DOUBLINGS = 6.0   # safety margin behind the first noise point, in noise doubling lengths
NOISE_MARGIN_DEFAULT = 30.0    # margin (DAC) when the doubling length cannot be measured
DESPIKE_POINTS = 5             # running median over the median curve; removes bursts of up to two frames
AUTO_AMPL_MAX = 4.0            # upper amplitude limit, in units of the amplitude estimate

# what the last automatic cut found (edge, plateau window, noise onset and
# doubling length, margin, amplitude estimate), None if it found no edge
last_auto_info = None

# one record per channel: the fitted parameters, the baseline p0 + p1*th
# (zero if fit_baseline is off), the model value at the inflection point
# (A/2 + p0 + p1*flex) and the threshold range the fit used; all zero for a
# channel without a fit
FIT_DTYPE = np.dtype([("flex", "f8"), ("noise", "f8"), ("ampl", "f8"), ("cs", "f8"),
                      ("p0", "f8"), ("p1", "f8"),
                      ("counts", "f8"), ("lo", "f8"), ("hi", "f8")])


def scurve(th, pedestal, pedslope, flex, noise, amplitude, chargesharing):
    s = 1 if sign else -1
    return (0.5 * amplitude * (1 + erf(s * (flex - th) / (noise * np.sqrt(2))))
            * (1 + s * chargesharing * (flex - th)) + pedestal - pedslope * th * s)


def scurve_fit(x, pedestal, pedslope, flex, noise, amplitude, chargesharing):
    return scurve(np.asarray(x, dtype=float), pedestal, pedslope, flex, noise, amplitude, chargesharing)


def init_params(flex0, ampl0=None):
    """Expected inflection point and, optionally, the expected plateau.

    Without ``ampl0`` (or with None) the noise cut and the amplitude limits
    are taken from the data, see ``auto_fit_range``. With ``ampl0`` the
    plateau sets the amplitude limits (0.1 to 2 times) and the noise cut
    (2 times); values below ``MIN_AMPL0`` are raised to it."""
    _cfg["flex0"] = float(flex0)
    if ampl0 is None:
        _cfg["ampl0"] = None
    else:
        if ampl0 < MIN_AMPL0:
            print(f"init_params: expected plateau {ampl0} raised to {MIN_AMPL0:g}")
        _cfg["ampl0"] = float(max(ampl0, MIN_AMPL0))
    _cfg["fix_cs"] = None
    _cfg["fix_ampl"] = None
    return dict(_cfg)


def init_fix_cs(val):
    _cfg["fix_cs"] = float(val)


def init_fix_ampl(val):
    _cfg["fix_ampl"] = float(val)


class FitResult:
    """Result of a single-channel fit, with the attributes the scripts use:
    ``success``, ``params[name].value`` (flex, noise, amplitude,
    chargesharing, pedestal, pedslope), ``best_fit`` and ``init_fit``
    evaluated on the scan thresholds in their original order."""

    class _Par:
        def __init__(self, value):
            self.value = value

    def __init__(self, thresholds, flex, noise, ampl, cs, success, p0=0.0, p1=0.0):
        self.success = bool(success)
        # aare's baseline p0 + p1*th in the pedestal - pedslope*th*s form of scurve()
        pedestal, pedslope = float(p0), -float(p1) * (1 if sign else -1)
        self.params = {"pedestal": self._Par(pedestal), "pedslope": self._Par(pedslope),
                       "flex": self._Par(flex), "noise": self._Par(noise),
                       "amplitude": self._Par(ampl), "chargesharing": self._Par(cs)}
        th = np.asarray(thresholds, dtype=float)
        self.best_fit = (scurve(th, pedestal, pedslope, flex, noise, ampl, cs)
                         if self.success else np.zeros_like(th))
        self.init_fit = self.best_fit


def fit_range(thresholds, data, cmax):
    """Boolean mask (nsteps, nchan) of the points fitted per channel.

    Walking from the baseline end of the scan (high threshold for
    ``sign`` True, low for False) the range ends 10 DAC before the first
    point whose counts exceed ``cmax``; the point at the end of the walk is
    left out as well. This reproduces the range of the lmfit version."""
    thr = np.asarray(thresholds, dtype=float)
    data = np.asarray(data)
    n, nch = data.shape
    descending = thr[0] > thr[-1]
    from_start = (sign and descending) or (not sign and not descending)
    exceed = data > cmax
    valid = np.zeros((n, nch), dtype=bool)
    if from_start:
        stop = np.where(exceed.any(0), exceed.argmax(0), n - 1)
        for ich in range(nch):
            i = stop[ich]
            if data[i, ich] >= cmax:
                keep = (thr > thr[i] + 10) if sign else (thr < thr[i] - 10)
                idx = np.flatnonzero(keep)
                i = idx[-1] if len(idx) else -1
            else:
                i = n - 1
            while i <= 6 and i < n - 1:        # too few points: extend
                i += 1
            valid[:i, ich] = True
    else:
        rev = exceed[::-1]
        stop = np.where(rev.any(0), n - 1 - rev.argmax(0), 0)
        for ich in range(nch):
            i = stop[ich]
            if data[i, ich] >= cmax:
                keep = (thr > thr[i] + 10) if sign else (thr < thr[i] - 10)
                idx = np.flatnonzero(keep)
                i = idx[0] if len(idx) else 0
            else:
                i = 0
            while (n - 1) - i <= 6 and i > 0:
                i -= 1
            valid[i:n - 1, ich] = True
    return valid


def _median_curve(xs, ys):
    """Edge and plateau window of a scan from the median over its channels.

    ``xs`` are the scan values ordered from the baseline end to the plateau
    end and oriented so that they decrease along the scan (the thresholds
    themselves for ``sign`` True, their negative otherwise), ``ys`` the
    counts (nsteps, nchan) in that order. Returns None if the median curve
    has no edge, else a dict with the edge position and width, the baseline,
    the noise onset (None if the scan does not reach it), the plateau window
    ``win_lo``..``win_hi`` and the median curve itself.

    Frames in which every channel counts a burst (seen at the baseline of
    some modules) must not be taken for the edge. The edge is therefore
    searched on a running median of the median curve, which removes single
    bursts, and it has to rise above the scatter of the baseline points,
    which covers bursts too frequent for the running median."""
    n = len(xs)
    if n < 12:
        return None
    step = float(np.median(np.abs(np.diff(xs))))
    med = np.median(ys, axis=1).astype(float)
    clean = median_filter(med, size=DESPIKE_POINTS, mode="mirror")
    sm = np.convolve(np.pad(clean, 1, mode="edge"), np.ones(3) / 3, mode="valid")
    rise = np.diff(sm)                                  # per step, towards the plateau
    nbase = max(3, n // 10)
    base = float(np.median(clean[:nbase]))
    # smallest level that counts as the edge: above the Poisson noise of the
    # baseline and above what its points scatter by
    level = base + 3 * np.sqrt(base + 1) + 2 * (float(med[:nbase].max()) - base)
    # follow the slope up the edge until it has dropped to half its maximum
    top, ipk, drop = 0.0, 0, None
    for i in range(len(rise) - 1):
        if rise[i] > top:
            top, ipk = rise[i], i
        if (i > ipk + 1 and rise[i] < 0.5 * top and rise[i + 1] < 0.5 * top
                and sm[ipk] > level):
            drop = i
            break
    if drop is None:                                    # the scan ends on the edge
        ipk = int(np.argmax(rise))
        top, drop = rise[ipk], len(rise) - 1
    if top <= 0 or sm.max() - base < max(5.0, 3 * np.sqrt(base + 1)):
        return None                                     # flat: dead or not illuminated
    lo = ipk
    while lo > 0 and rise[lo] > 0.5 * top:
        lo -= 1
    hi = ipk
    while hi < len(rise) - 1 and rise[hi] > 0.5 * top:
        hi += 1
    sigma = max((hi - lo) * step / 2.355, 2 * step)     # width of the slope peak
    edge = xs[ipk] - step / 2
    again = np.flatnonzero(rise[drop:] > top)           # slope back above that of the edge: noise
    onset = float(xs[drop + again[0]]) if len(again) else None
    win_hi = edge - EDGE_NSIGMA * sigma
    win_lo = win_hi - PLATEAU_WINDOW
    if onset is not None:
        win_lo = max(win_lo, onset + NOISE_ONSET_GUARD)
    win_lo = max(win_lo, xs[-1])
    if win_hi - win_lo < 4 * step:                      # squeezed: keep at least five points
        win_hi = win_lo + 4 * step
    win_hi = min(win_hi, xs[0])
    return dict(edge=float(edge), sigma=float(sigma), base=base, onset=onset, step=step,
                win_lo=float(win_lo), win_hi=float(win_hi), median=med)


def _noise_doubling(xs, info, nchan):
    """Distance (DAC) over which the noise excess of the median curve
    doubles; None if the scan holds too little of the noise peak."""
    med = info["median"]
    near = (xs >= info["win_lo"]) & (xs <= info["win_hi"] + PLATEAU_WINDOW)
    below = xs < info["win_lo"]
    if near.sum() < 4 or below.sum() < 3:
        return None
    line = np.polyfit(xs[near], med[near], 1)
    excess = med[below] - np.polyval(line, xs[below])
    clear = excess > 5 * np.sqrt(np.maximum(med[below], 1) / nchan) + 0.02 * med[below]
    if clear.sum() < 3:
        return None
    slope = np.polyfit(xs[below][clear], np.log2(excess[clear]), 1)[0]   # doublings per DAC
    return float(-1 / slope) if slope < 0 else None


def _line_cut(xs, ys, info, margin):
    """Per channel, the scan value where the fit range ends (``xs`` units).

    A straight line through the channel's counts in the plateau window is
    extended one point at a time towards the plateau end. A point within
    ``NOISE_NSIGMA`` Poisson standard deviations above the line is accepted
    and added to the line. Two points in a row above it (or the last point of
    the scan alone) end the walk, and the range stops ``margin`` before the
    first of them. Channels that never leave the line keep the whole scan."""
    n, nch = ys.shape
    iw = np.flatnonzero((xs >= info["win_lo"]) & (xs <= info["win_hi"]))
    dx = xs - xs[iw].mean()
    # running sums of the least-squares line, one set per channel
    sn = np.full(nch, float(len(iw)))
    sx = np.full(nch, dx[iw].sum())
    sxx = np.full(nch, (dx[iw] ** 2).sum())
    sy = ys[iw].sum(axis=0)
    sxy = (dx[iw, None] * ys[iw]).sum(axis=0)
    cut = np.full(nch, xs[-1])
    active = np.ones(nch, dtype=bool)

    def above(i, a, b):
        pred = a + b * dx[i]
        return (ys[i] - pred) / np.sqrt(np.maximum(pred, 1.0)) > NOISE_NSIGMA

    for i in range(iw[-1] + 1, n):
        b = (sn * sxy - sx * sy) / (sn * sxx - sx ** 2)
        a = (sy - b * sx) / sn
        bad = above(i, a, b)
        stop = active & bad & (above(i + 1, a, b) if i + 1 < n else True)
        cut[stop] = xs[i] + margin
        active &= ~stop
        take = active & ~bad
        sn[take] += 1
        sx[take] += dx[i]
        sxx[take] += dx[i] ** 2
        sy[take] += ys[i, take]
        sxy[take] += dx[i] * ys[i, take]
    return cut


def auto_fit_range(thresholds, data):
    """Fit range of every channel from the data, without an expected plateau.

    Returns ``(valid, ampl0, info)``: the boolean mask (nsteps, nchan) of the
    points to fit, the amplitude estimate for the fit limits and a dict with
    what was found, in threshold units: ``edge`` and ``sigma`` of the median
    curve, the plateau ``window`` (low, high), the noise ``onset`` and
    ``doubling`` length (None if the scan does not show them) and the
    ``margin`` kept behind the first noise point. Returns None if the median
    curve has no edge (dead or not illuminated)."""
    thr = np.asarray(thresholds, dtype=float)
    data = np.asarray(data)
    s = 1.0 if sign else -1.0
    xp = s * thr                                  # decreases from the baseline to the plateau end
    order = np.argsort(-xp)
    xs, ys = xp[order], data[order].astype(float)
    info = _median_curve(xs, ys)
    if info is None:
        return None
    doubling = _noise_doubling(xs, info, data.shape[1])
    margin = NOISE_MARGIN_DOUBLINGS * doubling if doubling else NOISE_MARGIN_DEFAULT
    margin = max(margin, 2 * info["step"])
    cut = _line_cut(xs, ys, info, margin)
    valid = xp[:, None] >= cut[None, :]
    win = (xs >= info["win_lo"]) & (xs <= info["win_hi"])
    ampl0 = max((float(np.median(ys[win])) - info["base"]) / 1.5, 30.0)
    report = dict(edge=s * info["edge"], sigma=info["sigma"],
                  window=tuple(sorted((s * info["win_lo"], s * info["win_hi"]))),
                  onset=None if info["onset"] is None else s * info["onset"],
                  doubling=doubling, margin=margin, ampl0=ampl0)
    return valid, ampl0, report


def _model(ampl0, ampl_max=2.0):
    """The aare model with its limits; the amplitude may reach ``ampl_max``
    times ``ampl0``."""
    cfg = _cfg
    m = (aare.FallingScurve if sign else aare.RisingScurve)(
        minimizer=minimizer, max_calls=max_calls, compute_errors=True)
    if not fit_baseline:
        m.FixParameter("p0", 0.0)
        m.FixParameter("p1", 0.0)
    m.SetParLimits("sigma", *NOISE_LIMITS)
    m.SetParameter("sigma", cfg["noise0"])
    if cfg["fix_ampl"] is not None:
        m.FixParameter("A", cfg["fix_ampl"])
    else:
        m.SetParLimits("A", 0.1 * ampl0, ampl_max * ampl0)
    if cfg["fix_cs"] is not None:
        # C = -s*A*cs; only cs = 0 is exact for a free amplitude
        aref = cfg["fix_ampl"] if cfg["fix_ampl"] is not None else ampl0
        m.FixParameter("C", -aref * cfg["fix_cs"] if sign else aref * cfg["fix_cs"])
    elif sign:
        m.SetParLimits("C", -ampl_max * ampl0, 0.0)
    else:
        m.SetParLimits("C", 0.0, ampl_max * ampl0)
    return m


def evaluate(thresholds, rec):
    """Model counts at ``thresholds`` for one fit record, baseline included."""
    th = np.asarray(thresholds, dtype=float)
    return (scurve(th, 0.0, 0.0, float(rec["flex"]), float(rec["noise"]), float(rec["ampl"]), float(rec["cs"]))
            + float(rec["p0"]) + float(rec["p1"]) * th)


def fit_all(thresholds, data, chanmask=[]):
    """Fit every channel of ``data`` (nsteps, nchan).

    Returns flex, noise, ampl, cs, counts per channel, zero for channels in
    ``chanmask`` and for channels whose fit failed or ended on a limit.
    ``counts`` is the model value at the inflection point: A/2 plus the
    baseline p0 + p1*flex, which is zero if ``fit_baseline`` is off."""
    rec = fit_all_records(thresholds, data, chanmask)
    return rec["flex"], rec["noise"], rec["ampl"], rec["cs"], rec["counts"]


def fit_all_records(thresholds, data, chanmask=[]):
    """As ``fit_all`` but returning one FIT_DTYPE record per channel,
    including the threshold range ``lo``..``hi`` that the fit used."""
    thr = np.asarray(thresholds, dtype=float)
    data = np.asarray(data)
    if data.ndim != 2 or data.shape[0] != len(thr):
        raise ValueError(f"data shape {data.shape} does not match {len(thr)} thresholds")
    n, nch = data.shape
    cfg = _cfg
    global last_auto_info
    ampl0 = cfg["ampl0"]
    ampl_max = 2.0
    if ampl0 is None:                                    # noise cut from the data
        ampl_max = AUTO_AMPL_MAX
        auto = auto_fit_range(thr, data)
        if auto is None:
            last_auto_info = None
            print("Automatic noise cut: the median curve has no S-curve edge, no channel fitted")
            return np.zeros(nch, dtype=FIT_DTYPE)
        valid, ampl0, last_auto_info = auto
        a = last_auto_info
        noise = (f"noise from {a['onset']:.0f}, doubles every {a['doubling']:.1f} DAC"
                 if a["onset"] is not None and a["doubling"] else "no noise onset seen")
        print(f"Automatic noise cut: edge {a['edge']:.0f} (width {a['sigma']:.0f}),"
              f" plateau window {a['window'][0]:.0f}..{a['window'][1]:.0f}, {noise},"
              f" margin {a['margin']:.0f} DAC, amplitude estimate {ampl0:.0f}")
    else:
        valid = fit_range(thr, data, 2 * ampl0)
    order = np.argsort(thr)
    x = thr[order]
    y = np.ascontiguousarray(data[order].T, dtype=np.float64)        # (nchan, nsteps)
    y_err = np.ascontiguousarray(valid[order].T, dtype=np.float64)   # 1 fitted, 0 left out
    # The excluded points (the noise region) still feed aare's start-value
    # estimate, so clamp them to the nearest fitted value.
    for ich in range(nch):
        bad = y_err[ich] == 0
        if bad.any() and not bad.all():
            good = np.flatnonzero(~bad)
            y[ich, :good[0]] = y[ich, good[0]]
            y[ich, good[-1] + 1:] = y[ich, good[-1]]

    m = _model(ampl0, ampl_max)
    m.SetParLimits("mu", max(x[0] - 10, FLEX_LIMITS[0]), min(x[-1] + 10, FLEX_LIMITS[1]))
    r = m.fit(x, y[None], y_err[None], n_threads=n_threads)
    par, err, chi2 = r["par"][0], r["par_err"][0], r["chi2"][0]
    p0, p1, mu, sigma, A, C = (par[:, i] for i in range(6))

    free = [i for i, name in enumerate(m.GetParNames())
            if not (name in ("p0", "p1") and not fit_baseline)
            and not (name == "A" and cfg["fix_ampl"] is not None)
            and not (name == "C" and cfg["fix_cs"] is not None)]
    good = (chi2 > 0) & (A > 0) & ~(err[:, free] == 0).any(axis=1)
    if len(chanmask):
        good[np.asarray(list(chanmask), dtype=int)] = False

    rec = np.zeros(nch, dtype=FIT_DTYPE)
    rec["flex"] = np.where(good, mu, 0.0)
    rec["noise"] = np.where(good, sigma, 0.0)
    rec["ampl"] = np.where(good, A, 0.0)
    rec["cs"] = np.where(good, (-C if sign else C) / np.where(A != 0, A, 1), 0.0)
    rec["p0"] = np.where(good, p0, 0.0)
    rec["p1"] = np.where(good, p1, 0.0)
    # Model value at the inflection point: the erf factor is 1/2 and the
    # charge-sharing term vanishes there, the baseline does not.
    rec["counts"] = np.where(good, 0.5 * A + p0 + p1 * mu, 0.0)
    thr_used = np.ma.masked_array(np.broadcast_to(thr[:, None], valid.shape), mask=~valid)
    rec["lo"] = np.where(good, thr_used.min(axis=0).filled(0.0), 0.0)
    rec["hi"] = np.where(good, thr_used.max(axis=0).filled(0.0), 0.0)
    print("Could not fit", int((~good).sum() - len(set(chanmask))), "channels")
    return rec


def fit_scurve(x, y, params=None, e=None):
    """Fit one channel; returns a FitResult."""
    rec = fit_all_records(x, np.asarray(y)[:, None])[0]
    return FitResult(x, rec["flex"], rec["noise"], rec["ampl"], rec["cs"], rec["flex"] > 0,
                     rec["p0"], rec["p1"])


def fit_file(fname, ncounters, dr, smin, smax, ff, aa):
    head, data = my3.read_my3_file(fname, ncounters, dr)
    if data.shape[0] > 1:
        sstep = (smax - smin) / (data.shape[0] - 1)
    else:
        return 0, 0, 0, 0
    thr = np.arange(smin, smax + sstep, sstep)
    init_params(ff, aa)

    dd = np.sum(data, axis=1) / data.shape[1]
    result = fit_scurve(thr, dd)
    mod_flex = result.params['flex'].value
    mod_noise = result.params['noise'].value
    mod_ampl = result.params['amplitude'].value
    mod_cs = result.params['chargesharing'].value
    mod_counts = scurve(mod_flex, result.params['pedestal'].value, result.params['pedslope'].value,
                        mod_flex, mod_noise, mod_ampl, mod_cs)

    flex, noise, ampl, cs, counts = fit_all(thr, data)

    flex = np.append(flex, mod_flex)
    noise = np.append(noise, mod_noise)
    ampl = np.append(ampl, mod_ampl)
    cs = np.append(cs, mod_cs)
    counts = np.append(counts, mod_counts)
    return flex, noise, ampl, cs, counts


def save_scurve_fit_file(outFname, flex, noise, ampl, cs, counts):
    chans = np.arange(flex.shape[0])
    xxx = np.column_stack((chans, flex, noise, ampl, cs, counts))
    np.savetxt(outFname, xxx, fmt='%s', delimiter='\t', header='chan\t flex\t noise\t ampl\t cs\t counts', encoding=None)


def load_scurve_fit_file(inFname):
    chans, flex, noise, ampl, cs, counts = np.loadtxt(inFname, unpack=True, delimiter='\t')
    print(flex.shape)
    return flex, noise, ampl, cs, counts


def save_encal(outFname, gain, offset):
    chans = np.arange(gain.shape[0])
    xxx = np.column_stack((chans, gain, offset))
    np.savetxt(outFname, xxx, fmt='%s', delimiter='\t', header='chan\t gain\t offset', encoding=None)


def load_encal(inFname):
    gain, offset = np.loadtxt(inFname, unpack=True, delimiter='\t')
    return gain, offset


def plot_fit(thresholds, data, result, ax=None, fig=None):
    if ax is None:
        fig, ax = plt.subplots()
    ax.plot(thresholds[0:result.init_fit.shape[0]], result.best_fit, '-', label='best fit')
    ax.plot(thresholds, data, 'o')
    return fig, ax


class LinearResult:
    def __init__(self, intercept, slope):
        self.params = {"intercept": FitResult._Par(intercept), "slope": FitResult._Par(slope)}


def linear_fit(x, y):
    """Straight line through (x, y) with aare's Pol1; params slope and intercept."""
    m = aare.Pol1(minimizer=aare.Minimizer.VarPro)
    r = m.fit(np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64))
    p0, p1 = r["par"]
    return LinearResult(p0, p1)


def encal_all(ens, flex):
    print("**", flex[0].shape)
    nch = flex[0].shape[0]
    nenergies = ens.shape[0]
    fl = np.zeros(shape=(nch, nenergies))
    for i in range(0, nenergies):
        d1 = flex[i]
        for ich in range(0, fl.shape[0]):
            fl[ich, i] = d1[ich]
    gain = np.empty(nch)
    offset = np.empty(nch)
    for ich in range(0, nch):
        result = linear_fit(ens, fl[ich])
        gain[ich] = result.params['slope'].value
        offset[ich] = result.params['intercept'].value
    return gain, offset


def find_start_param(data, smin, smax, sstep):

    if data.ndim > 1:
        dd = np.median(data, axis=1)
    else:
        dd = data
    thr = np.arange(smin, smax + sstep, sstep)
    thr1 = thr[1:]
    ns = int(len(thr1) / 20)
    sp = smooth(np.diff(dd), ns)
    lmax = argrelextrema(sp, np.greater)
    lmin = argrelextrema(sp, np.less)
    ll = lmin[0]
    LL = lmax[0]
    nn = len(LL)
    nn1 = len(ll)

    if nn > 0 and nn1 > 0:
        while nn > 3:
            lmax = argrelextrema(sp[LL], np.greater)
            nn = len(lmax[0])
            if nn > 0:
                LL = LL[lmax[0]]
            else:
                nn = len(LL)
                break

        while nn1 > 50:
            lmin = argrelextrema(sp[ll], np.less)
            nn1 = len(lmin[0])
            if nn1 > 0:
                ll = ll[lmin[0]]
            else:
                nn1 = len(ll)
                break

        if thr1[0] < thr1[1]:
            mm = ll[0]
            LL1 = LL[LL > mm]
        else:
            mm = ll[-1]
            LL1 = LL[LL < mm]

        if len(LL1) == 0:
            LL1 = LL

        vv = np.max(sp[LL1])
        aa = np.where(sp == vv)

        if thr1[0] < thr1[1]:
            MM = aa[0][-1]
        else:
            MM = aa[0][0]
        return thr1[mm], thr1[MM], dd[mm]

    return 0, 0, 0


def smooth(y, box_pts):
    box = np.ones(box_pts) / box_pts
    y_smooth = np.convolve(y, box, mode='same')
    return y_smooth
