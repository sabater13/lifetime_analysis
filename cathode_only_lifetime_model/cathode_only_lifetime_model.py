"""
Cathode-only electron-lifetime model for a LAr purity monitor

Model: Saakyan et al., "Performance of different photocathode materials in a
liquid argon purity monitor", Appendix A (Eqs. A.11/A.12), used in Sec. 7 for
cathode-only lifetime estimates.
https://discovery.ucl.ac.uk/id/eprint/10124808/1/Saakyan_Performance%20of%20different%20photocathode%20materials%20in%20a%20liquid%20argon%20purity%20monitor_AAM.pdf

"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq, curve_fit

INF = np.inf

# ----------------------------------------------------------------------------
# Model
# Calculate the expected waveform for a known lifetime
# ----------------------------------------------------------------------------
def _rise_term(t, tau, tau_el):
    """
    Calculates the time-dependent response of the preamplifier to the
    electron-induced current, including the effects of electron attachment.
    exp(-t/tau_el) * (1 - exp(-a t))/a, a = 1/tau - 1/tau_el (stable as a->0).
    """
    t = np.asarray(t, dtype=float)
    inv_tau = 0.0 if np.isinf(tau) else 1.0 / tau  # infinite lifetime corresponds to no electron attachment
    a = inv_tau - 1.0 / tau_el
    if abs(a) < 1e-12:
        core = t
    else:
        core = -np.expm1(-a * t) / a  # this is numerically more stable than (1 - np.exp(-a * t)) / a
    return np.exp(-t / tau_el) * core


def cathode_waveform(t, GQ0, t1, tau, tau_el, t0=0.0, baseline=0.0):
    """
    Predicts what the complete cathode signal should look like for a given electron lifetime.
    Cathode preamp output V(t) (negative pulse). t, t1, tau, tau_el, t0 in us.
    Calculates the expected cathode voltage as a function of time.
    """
    t = np.asarray(t, dtype=float) - t0  # t0 shifts pulse in time to account for trigger timing
    v = np.zeros_like(t)  # before the light pulse, no cathode signal
    rise = (t > 0) & (t <= t1)  # electrons drift towards cathode grid
    v[rise] = _rise_term(t[rise], tau, tau_el) / t1  # dive by t1 to normalise the assumed uniform electron-induced current over the drift time
    v1 = _rise_term(np.array([t1]), tau, tau_el)[0] / t1  # electrons reach cathe grid and induced current associated with this drift ends
    fall = t > t1
    v[fall] = v1 * np.exp(-(t[fall] - t1) / tau_el)  # preamplifier discharges exponentially
    return baseline - GQ0 * v


def anode_waveform(t, GQ0, t1, t2, t3, tau, tau_el, t0=0.0, baseline=0.0):
    """
    Ppredicts the anode signal.
    Anode preamp output (positive pulse). Electrons cross the anode grid at
    t1 + t2 carrying Q0*exp(-(t1+t2)/tau), then drift for t3 to the anode.
    Assumes the same effective gain for the two channels (cathode & anode).
    """
    t = np.asarray(t, dtype=float) - t0 - (t1 + t2)
    q_arr = 1.0 if np.isinf(tau) else np.exp(-(t1 + t2) / tau)
    return -cathode_waveform(t, GQ0 * q_arr, t3, tau, tau_el) + baseline


def turnover_time(tau, tau_el):
    """
    calculates the time at which the cathode waveform would reach its
    maximum if the cathode grid were infinitely far away.
    Time at which the rising cathode pulse would turn over if the grid were far away.
    Obtained from differentiating the rising function and finding where dV/dt = 0
    """
    if np.isinf(tau) or tau >= tau_el:  # the model does not have an intrinsic turnover during the rising phase in this case. The signal continues increasing until the electrons reach the grid.
        return INF
    return tau * tau_el * np.log(tau_el / tau) / (tau_el - tau)  # if tau < tau_el, the signal can turn over before the electrons reach the grid


def peak_factor(t1, tau, tau_el):
    """
    Calculates the maximum cathode amplitude relative to G*Q0
    2 options:
    - peak occurs when electrons reach the grid at t = t1
    - peak occurs earlier because electron attachment causes the induced signal to decrease before crossing the grid
    F = |V_peak|/(G Q0). Peak at min(t1, t*).
    """
    tp = min(t1, turnover_time(tau, tau_el))  # peak time
    return float(_rise_term(np.array([tp]), tau, tau_el)[0] / t1)


def peak_time(t1, tau, tau_el):
    """
    For checking whether a measured cathode pulse peaks at the cathode-grid crossing or earlier.
    Useful since the waveform shape itself can provide lifetime information in the short-lifetime regime.
    """
    return min(t1, turnover_time(tau, tau_el))


# ----------------------------------------------------------------------------
# Inversions
# Convert a cathode signal into a lifetime
# ----------------------------------------------------------------------------
def solve_tau_from_F(F_target, t1, tau_el, tau_lo=0.05, tau_hi=1e7):
    """
    Invert F(t1, tau, tau_el) = F_target for tau. F increases monotonically with tau.
    Returns inf if F_target is at or above the no-attenuation value (tau
    unmeasurably long), and nan if it is below F(tau_lo).
    """
    F_inf = peak_factor(t1, INF, tau_el)  # calculate the maximum possible peak factor, corresponding to infinite electron lifetime
    if F_target >= F_inf:
        return INF  # signal does not provide evidence of measurable attenuation
    if F_target <= peak_factor(t1, tau_lo, tau_el):
        return np.nan
    return brentq(lambda x: peak_factor(t1, x, tau_el) - F_target, tau_lo, tau_hi, xtol=1e-6, rtol=1e-10)  # algorithm searches for tau where the difference between the predicted and measured peak factors is zero


def method_ratio(A_meas, t1_meas, A_ref, t1_ref, tau_ref, tau_el,
                 rel_err_meas=0.0, rel_err_ref=0.0):
    """
    Cathode-only lifetime from the ratio to a reference cathode amplitude at the
    same cathode voltage. Amplitudes can be signed or unsigned (|.| is used).

    Returns dict(tau, tau_lo, tau_hi, ratio, F_meas, F_inf, attenuation).
    tau_lo/tau_hi come from moving the ratio by +/- its relative error,
    combined in quadrature.

    Assumes G*Q0_measurement = G*Q0_reference
    """
    A_meas, A_ref = abs(A_meas), abs(A_ref)
    F_ref = peak_factor(t1_ref, tau_ref, tau_el)
    GQ0 = A_ref / F_ref  # calibrated normalisation
    F_meas = A_meas / GQ0
    R = A_meas / A_ref
    tau = solve_tau_from_F(F_meas, t1_meas, tau_el)  # find lifetime that produces the measured cathode peak factor
    rel = np.hypot(rel_err_meas, rel_err_ref)
    tau_lo = solve_tau_from_F(F_meas * (1 - rel), t1_meas, tau_el) if rel else tau  # varies the measured peak factor by the relative uncertainty and recalculates the lifetime
    tau_hi = solve_tau_from_F(F_meas * (1 + rel), t1_meas, tau_el) if rel else tau  # Because the lifetime dependence is nonlinear, the resulting uncertainty on tau is generally asymmetric
    F_inf = peak_factor(t1_meas, INF, tau_el)  # attenuation relative to the no-impurity case
    return dict(tau=tau, tau_lo=tau_lo, tau_hi=tau_hi, ratio=R, GQ0=GQ0, F_meas=F_meas, F_inf=F_inf, attenuation=F_meas / F_inf)


def tau_from_peak_time(t_peak, tau_el, t1=None):
    """
    Instead of using the cathode amplitude, use the time at which the cathode waveform reaches its maximum
    Very short lifetimes only: if the cathode peak comes before the grid-crossing
    time t1, the peak time is t* and fixes tau without any normalisation.
    If the pulse peaks at the cathode-grid crossing, its peak time does not uniquely determine the electron lifetime, and we need the amplitude information
    """
    if t1 is not None and t_peak >= t1:
        raise ValueError("Peak is at the grid crossing, so the peak time does not fix tau.")
    return brentq(lambda x: turnover_time(x, tau_el) - t_peak, 1e-3, tau_el * (1 - 1e-9))


def tau_anode_cathode(A_an, A_cat, t1, t_total, tau_el, t3=0.0):
    """
    Calculates the electron lifetime using both the cathode and anode amplitudes
    Exact anode/cathode lifetime including the preamp correction (same gain
    assumed on both channels). t_total = anode peak time ~ t1 + t2 + t3.
    """
    R = abs(A_an) / abs(A_cat)
    t2 = t_total - t1 - t3

    def f(tau):
        an = np.exp(-(t1 + t2) / tau) * peak_factor(t3, tau, tau_el) if t3 > 0 \
            else np.exp(-(t1 + t2) / tau)
        return an / peak_factor(t1, tau, tau_el) - R
    return brentq(f, 1.0, 1e7)


def tau_el_from_reference(A_an, A_cat, t1, t_total, tau_known, t3=0.0, lo=5.0, hi=1e5):
    """
    Find the electronics decay constant that makes the exact anode/cathode
    model give the lifetime we have from a PrM run with a visible anode signal
    """
    R = abs(A_an) / abs(A_cat)
    t2 = t_total - t1 - t3

    def f(tel):
        an = np.exp(-(t1 + t2) / tau_known)
        if t3 > 0:
            an *= peak_factor(t3, tau_known, tel)
        return an / peak_factor(t1, tau_known, tel) - R
    try:
        return brentq(f, lo, hi)
    except ValueError:
        return np.nan


# ----------------------------------------------------------------------------
# Waveform fit (paper Sec. 7 approach)
# ----------------------------------------------------------------------------
def fit_waveform(t, v, tau_el, p0=None, fix_t1=None, tau_bounds=(1.0, 1e5)):
    """
    Fit a recorded cathode waveform (time in us, negative pulse) with Eq. A.11 from the paper

    Free parameters: GQ0, tau, t1, t0, baseline. tau_el is fixed. Measure it
    separately from the tail after t1, which is a pure exp(-t/tau_el).
    If fix_t1 is given, t1 is held fixed (recommended, e.g. from a high-purity run).
    Returns (popt dict, perr dict).
    """
    t = np.asarray(t, float)
    v = np.asarray(v, float)
    base0 = np.median(v[: max(5, len(v) // 20)])
    ipk = np.argmin(v)
    if p0 is None:
        p0 = dict(GQ0=abs(v[ipk] - base0) * 1.5, tau=200.0, t1=fix_t1 if fix_t1 else t[ipk], t0=0.0, baseline=base0)

    if fix_t1 is not None:
        def model(tt, GQ0, tau, t0, b):
            return cathode_waveform(tt, GQ0, fix_t1, tau, tau_el, t0, b)
        x0 = [p0["GQ0"], p0["tau"], p0["t0"], p0["baseline"]]
        lb = [0, tau_bounds[0], -50, -np.inf]
        ub = [np.inf, tau_bounds[1], 50, np.inf]
        names = ["GQ0", "tau", "t0", "baseline"]
    else:
        def model(tt, GQ0, tau, t1, t0, b):
            return cathode_waveform(tt, GQ0, t1, tau, tau_el, t0, b)
        x0 = [p0["GQ0"], p0["tau"], p0["t1"], p0["t0"], p0["baseline"]]
        lb = [0, tau_bounds[0], 1.0, -50, -np.inf]
        ub = [np.inf, tau_bounds[1], 500.0, 50, np.inf]
        names = ["GQ0", "tau", "t1", "t0", "baseline"]
    popt, pcov = curve_fit(model, t, v, p0=x0, bounds=(lb, ub), maxfev=20000)
    perr = np.sqrt(np.diag(pcov))
    return dict(zip(names, popt)), dict(zip(names, perr))


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------
def tau_to_ppb(tau_us, k_ppb_us=300.0):
    """
    O2-equivalent impurity [ppb] from lifetime [us], using tau*rho ~ 300 us*ppb
    """
    return k_ppb_us / tau_us


def drift_velocity_from_time(d_cm, t_us):
    return 10.0 * d_cm / t_us  # [mm/us]