import numpy as np
import matplotlib.pyplot as plt
from cathode_only_lifetime_model import (cathode_waveform, peak_factor, peak_time, method_ratio,
                                         tau_el_from_reference, tau_anode_cathode, solve_tau_from_F,
                                         fit_waveform, tau_to_ppb, INF)

# ----------------------------------------------------------------------------
# Amplitudes are magnitudes in mV; the cathode pulse is negative.
# "t_cat" = cathode peak time (~ t1, the photocathode -> cathode-grid drift time).
# "t_an"  = anode peak time (~ t1 + t2 + t3).
# ----------------------------------------------------------------------------

GEOM = dict(d1_cm=1.0, d2_cm=16.0)  # 1 cm between photocathode and cathode grid, and 16 cm between cathode grid and anode grid

# ++++++++++++++++++++++++++
# CAHNGE DUPLICATE KEYS!!!!
# ++++++++++++++++++++++++++

# Good-purity runs with a visible anode peak (lifetime from the PrM)
REFERENCES = {
    # -100: dict(A_cat=9.90, t_cat=72.0, A_an=8.18, t_an=548.0, tau=1450.0, ppb=0.207),
    -100: dict(A_cat=5.73, t_cat=74.5, A_an=3.25, t_an=548.0, tau=684.0, ppb=0.439),
    -250: dict(A_cat=15.8, t_cat=37.5, A_an=11.9, t_an=247.0, tau=626.0, ppb=0.479),
    # -250: dict(A_cat=15.8, t_cat=37.5, A_an=12.0, t_an=247.0, tau=649.0, ppb=0.462),
}
# Bad-purity runs (no usable anode peak)
RUNS = {
    # "bad -250 V": dict(V=-250, A_cat=10.3, t_cat=36.5, A_an_noise=0.0166),
    # "bad -300 V": dict(V=-300, A_cat=12.2, t_cat=32.5, A_an_noise=0.0519),
    "16/10/2026 9:01": dict(V=-250, A_cat=8.42, t_cat=36, A_an_noise=0.0817),
    "30/11/2026 13:58": dict(V=-300, A_cat=12.5, t_cat=32.5, A_an_noise=0.0310),
    "30/11/2026 14:04": dict(V=-300, A_cat=12.2, t_cat=32.5, A_an_noise=0.0519)
    # "bad -300 V": dict(V=-300, A_cat=12.5, t_cat=32.5, A_an_noise=0.0310),
}
REL_ERR = 0.05     # assumed relative uncertainty on each cathode amplitude (lamp jitter etc.)
T3 = 0.0           # anode-grid -> anode drift time [us]; small at collection fields


# ----------------------------------------------------------------------------
# 1) Electronics decay constant tau_el, taken from the good purity runs
# ----------------------------------------------------------------------------
print("=" * 78)
print("Step 1: preamp decay constant implied by the good runs")
print("        (the tau_el for which the exact anode/cathode model gives your tau)")
tels = []
for V, r in REFERENCES.items():
    tel = tau_el_from_reference(r["A_an"], r["A_cat"], r["t_cat"], r["t_an"], r["tau"], t3=T3)
    tels.append(tel)
    print(f"  {V:5d} V : tau = {r['tau']:6.0f} us  ->  tau_el = {tel:6.1f} us")
TAU_EL = float(np.mean(tels))  # average results from the 2 good runs
print(f"  adopted tau_el = {TAU_EL:.0f} us   "
      "(cross-check it against the tail of a cathode waveform after t1)")
for V, r in REFERENCES.items():
    tau_chk = tau_anode_cathode(r["A_an"], r["A_cat"], r["t_cat"], r["t_an"], TAU_EL, t3=T3)
    v1 = 10 * GEOM["d1_cm"] / r["t_cat"]
    v2 = 10 * GEOM["d2_cm"] / (r["t_an"] - r["t_cat"])
    print(f"  {V:5d} V : anode/cathode tau with adopted tau_el = {tau_chk:6.0f} us "
          f"| v(gap1) = {v1:.3f} mm/us, v(drift) = {v2:.3f} mm/us")


# ----------------------------------------------------------------------------
# 2) Cathode-only lifetime for the bad purity runs
# ----------------------------------------------------------------------------
print("=" * 78)
print("Step 2: cathode-only lifetime (amplitude ratio to a reference run)")
results = {}
for name, r in RUNS.items():
    V = r["V"]
    if V in REFERENCES:
        ref = REFERENCES[V]
        res = method_ratio(r["A_cat"], r["t_cat"], ref["A_cat"], ref["t_cat"], ref["tau"],
                           TAU_EL, REL_ERR, REL_ERR)
        kind = f"reference at the same voltage ({V} V)"
        bound = False
    else:
        # No reference at this voltage: borrow G*Q0 from the nearest lower |V| reference.
        # Photoelectron extraction grows with field, so the true G*Q0 is >= this one,
        # which makes the resulting tau an UPPER limit.
        Vref = max([v for v in REFERENCES if abs(v) < abs(V)], key=abs)
        ref = REFERENCES[Vref]
        res = method_ratio(r["A_cat"], r["t_cat"], ref["A_cat"], ref["t_cat"], ref["tau"],
                           TAU_EL, REL_ERR, REL_ERR)
        kind = f"G*Q0 borrowed from {Vref} V ref -> upper limit"
        bound = True
    results[name] = (res, bound)
    print(f"\n  {name}:  |A_cat| = {r['A_cat']} mV, t_peak = {r['t_cat']} us   [{kind}]")
    print(f"     ratio to reference           = {res['ratio']:.3f}")
    print(f"     attenuation in cathode gap   = {res['attenuation']:.3f}  (1 = no losses)")
    tag = "tau <" if bound else "tau ="
    print(f"     {tag} {res['tau']:.1f} us   (+/-{100*REL_ERR:.0f}% amplitudes: "
          f"{res['tau_lo']:.1f} - {res['tau_hi']:.1f} us)   ~ {tau_to_ppb(res['tau']):.1f} ppb O2-eq")
    print(f"     predicted peak time = {peak_time(r['t_cat'], res['tau'], TAU_EL):.1f} us "
          f"(peak stays at grid crossing unless tau < ~12 us)")

    # Cross-check: what would the anode be at this tau?
    # anode arrival time: -250 V reference value (an overestimate at -300 V, so conservative)
    t_an_est = REFERENCES[-250]["t_an"]
    GQ0 = r["A_cat"] / peak_factor(r["t_cat"], res["tau"], TAU_EL)
    A_an_pred = GQ0 * np.exp(-(t_an_est - T3) / res["tau"])
    print(f"     -> anode expected ~ {1e3*A_an_pred:.1f} uV for t_an ~ {t_an_est:.0f} us "
          f"(your unreliable reading: {1e3*r['A_an_noise']:.1f} uV)")


# ----------------------------------------------------------------------------
# 3) Sensitivity: how far can the cathode-only method reach?
# ----------------------------------------------------------------------------
print("=" * 78)
print(f"Step 3: largest lifetime separable from 'no attenuation' at {100*REL_ERR:.0f}% "
      "amplitude precision")
for V, t1 in [(-100, 72.0), (-250, 37.5), (-300, 32.5)]:
    F_inf = peak_factor(t1, INF, TAU_EL)
    tmax = solve_tau_from_F(F_inf * (1 - np.sqrt(2) * REL_ERR), t1, TAU_EL)
    print(f"  {V:5d} V (t1 = {t1:4.1f} us): tau up to ~{tmax:5.0f} us")


# ----------------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------------
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
TAUS = [10, 20, 50, 100, 200, 500, 1000, 2000]
RAMP = ["#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd", "#1757ac", "#0e3d7e"]
FIELDS = [(-100, 72.0), (-250, 37.5), (-300, 32.5)]  # (cathode voltage, t1 drift time)
CAT = {-100: "#257de0", -250: "#f47230", -300: "#00b894"}

# Fig 1: waveforms (absolute scale and peak-normalised)
t = np.linspace(-10, 400, 2000)
fig, axes = plt.subplots(2, 3, figsize=(13, 7), sharex=True)
for j, (V, t1) in enumerate(FIELDS):
    for tau, c in zip(TAUS + [INF], RAMP + ["#4a4a4a"]):
        w = cathode_waveform(t, 1.0, t1, tau, TAU_EL)
        lab = "no impurities" if np.isinf(tau) else f"{tau} µs"
        ls = "--" if np.isinf(tau) else "-"
        axes[0, j].plot(t, w, color=c, lw=2, ls=ls, label=lab)
        axes[1, j].plot(t, w / abs(w.min()), color=c, lw=2, ls=ls)
    axes[0, j].set_title(f"Cathode {V} V  (t1 = {t1} µs, τ_el = {TAU_EL:.0f} µs)")
    axes[0, j].axvline(t1, color="#9c9c9c", lw=0.8)
    axes[1, j].axvline(t1, color="#9c9c9c", lw=0.8)
    axes[1, j].set_xlabel("time after flash [µs]")
axes[0, 0].set_ylabel("V(t) / (G·Q0)")
axes[1, 0].set_ylabel("V(t) / |V_peak|  (shape only)")
axes[0, 2].legend(title="electron lifetime", fontsize=8, title_fontsize=8, loc="lower right")
#fig.suptitle("Modelled cathode signal (Eq. A.11) for different electron lifetimes", y=0.995)
fig.tight_layout()
fig.savefig("fig1_cathode_waveforms.png", dpi=300)


plt.rcParams.update({"font.size": 10, "axes.spines.top": True, "axes.spines.right": True,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
# Fig 2: calibration curve with data
# how much the cathode peak is attenuated relative to the no-attachment case
tau_grid = np.logspace(0, 4, 400)
fig, ax = plt.subplots(figsize=(8, 5))
for V, t1 in FIELDS:
    F = np.array([peak_factor(t1, x, TAU_EL) for x in tau_grid])
    ax.plot(tau_grid, F / peak_factor(t1, INF, TAU_EL), color=CAT[V], lw=2,
            label=f"{V} V (t1 = {t1} µs)")
for V, r in REFERENCES.items():
    t1 = r["t_cat"]
    ax.plot(r["tau"], peak_factor(t1, r["tau"], TAU_EL) / peak_factor(t1, INF, TAU_EL), "o",
            ms=9, mfc="white", mec=CAT[V], mew=2)
    ax.annotate(f"{V} V (τ = {r['tau']:.0f} µs)",
                (r["tau"], peak_factor(t1, r["tau"], TAU_EL) / peak_factor(t1, INF, TAU_EL)),
                textcoords="offset points", xytext=(-50, 0) if V == -250 else (25, -15),
                fontsize=8, ha="center")
for name, (res, bound) in results.items():
    V = RUNS[name]["V"]
    y = res["attenuation"]
    ax.errorbar(res["tau"], y, xerr=[[res["tau"] - res["tau_lo"]], [res["tau_hi"] - res["tau"]]],
                fmt="s" if not bound else "v", ms=8, color=CAT[V], capsize=3)
    ax.annotate(f"{name}: τ {'<' if bound else '≈'} {res['tau']:.0f} µs", (res["tau"], y),
                textcoords="offset points", xytext=(20, -4), fontsize=8)
ax.set_xscale("log")
ax.set_xlabel("electron lifetime τ [µs]")
ax.set_ylabel("cathode peak / peak with no impurities")
ax.set_ylim(0, 1.05)
#ax.set_title("Cathode-only lifetime: peak attenuation vs lifetime")
ax.legend(title="cathode HV", fontsize=8, title_fontsize=8, loc="upper left")
fig.tight_layout()
fig.savefig("fig2_peak_vs_lifetime.png", dpi=300)


# Fig 3: waveform-fit demo (paper's method): recover tau from synthetic noisy waveforms
rng = np.random.default_rng(1)
tt = np.arange(-20, 300, 0.4)
fig, axes = plt.subplots(1, 3, figsize=(13, 5), sharey=True)
print("=" * 78)
print("Step 4: waveform-shape fit on synthetic data (-250 V, t1 = 37.5 us, 0.3 mV noise)")
for ax, tau_true in zip(axes, [20, 40, 400]):
    GQ0 = 17.7
    w = cathode_waveform(tt, GQ0, 37.5, tau_true, TAU_EL) + rng.normal(0, 0.3, tt.size)  # add gaussian noise with a standard deviation of 0.3 mV
    p, e = fit_waveform(tt, w, TAU_EL, fix_t1=37.5)
    print(f"  true tau = {tau_true:4d} us -> fit tau = {p['tau']:7.1f} +/- {e['tau']:.1f} us")
    ax.plot(tt, w, color="#b5b5b5", lw=0.8, label="synthetic waveform")
    ax.plot(tt, cathode_waveform(tt, p["GQ0"], 37.5, p["tau"], TAU_EL, p["t0"], p["baseline"]),
            color="#257de0", lw=2, label="fit")
    ax.set_title(f"true τ = {tau_true} µs   fit τ = {p['tau']:.0f} ± {e['tau']:.0f} µs")
    ax.set_xlabel("time [µs]")
axes[0].set_ylabel("cathode [mV]")
axes[0].legend(fontsize=8)
#fig.suptitle("Waveform fit (Sec. 7 method): τ is only constrained when τ is a few × t1", y=0.98)
fig.tight_layout()
fig.savefig("fig3_shape_sensitivity.png", dpi=300)
print("=" * 78)