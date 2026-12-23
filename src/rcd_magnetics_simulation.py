#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
 RCD MAGNETICS SIMULATION -- TYPE A BLINDING AND TYPE B FLUXGATE CHANNEL
================================================================================
 Portfolio Q1 -- Power Quality & Harmonics in High-Power Non-Linear Loads
 Author : Iliass KAOUACHI -- ENSAM Meknes, Electromechanical & Industrial Digitalization
 Licence: MIT

 WHAT THIS SCRIPT DOES
 ---------------------
 1. Models the toroid of docs/02 (OD 25 / ID 15 / h 10 mm, fill factor 0.75) with a
    HYSTERETIC Jiles-Atherton core, integrated by RK4 along the applied field H.
 2. Experiment 1 (Type A): steady-state minor loops of a 50 Hz residual fault on top
    of a smooth DC bias, flux swing, effective incremental permeability, secondary
    EMF, and the fault current really needed to restore the trip flux swing.
 3. Experiment 2 (Type B): saturating fluxgate at 2 kHz, scipy.fft of the sense
    voltage, synchronous demodulation of the 2nd harmonic.
 4. Verifies itself at each run: step size, loop closure, root residual, zero-DC
    symmetry, sign reversal and linearity.

 HOW THE MATERIAL WAS CHOSEN
 ---------------------------
 The parameters are REPRESENTATIVE of a soft nanocrystalline toroid; they are not a
 fit to a manufacturer's curve. They are selected on loop properties only
 (H_c 0.3-0.6 A/m, B_r/B_s 0.55-0.65, mu_i 7e4-1.6e5), never on the blinding result.
 Several other admissible sets are run as well and give the uncertainty band.

 LIMITS
 ------
 The model is rate-independent: no eddy currents, no relay mechanics, no secondary
 burden or resonance. Real trip curves depend on the ribbon anneal and on the relay.

 USAGE
 -----
    python rcd_magnetics_simulation.py                # console report only
    python rcd_magnetics_simulation.py --plots        # + fig5..fig7 into ../figures
    python rcd_magnetics_simulation.py --csv          # + two CSV files
================================================================================
"""

from __future__ import annotations

import argparse
import csv
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np
from scipy.fft import rfft
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

MU0 = 4e-7 * np.pi

# ==============================================================================
# 1. CORE AND MATERIAL
# ==============================================================================


@dataclass(frozen=True)
class Core:
    """Residual-current toroid of docs/02, section 2."""

    od: float = 25e-3                # m
    id: float = 15e-3                # m
    height: float = 10e-3            # m
    fill: float = 0.75               # -   ribbon stacking factor
    n_s: int = 1000                  # -   secondary turns of the Type A channel
    n_fg: int = 20                   # -   sense turns of the fluxgate channel

    @property
    def l_e(self) -> float:
        return np.pi * (self.od + self.id) / 2.0

    @property
    def a_e(self) -> float:
        return self.height * (self.od - self.id) / 2.0 * self.fill

    def field(self, i_ma):
        """H [A/m] produced by a residual current in mA (single primary pass)."""
        return np.asarray(i_ma) * 1e-3 / self.l_e


@dataclass(frozen=True)
class JilesAtherton:
    """Jiles-Atherton parameters. `coupling` is alpha*M_s/a (dimensionless)."""

    a: float = 0.40                  # A/m  -- anhysteretic shape
    coupling: float = 2.4            # -    -- inter-domain coupling
    k: float = 0.60                  # A/m  -- pinning
    c: float = 0.12                  # -    -- reversible fraction
    b_s: float = 1.2                 # T

    @property
    def m_s(self) -> float:
        return self.b_s / MU0

    @property
    def alpha(self) -> float:
        return self.coupling * self.a / self.m_s

    @property
    def mu_i(self) -> float:
        """Initial relative permeability of the demagnetised core."""
        chi_an = self.m_s / (3.0 * self.a)
        return 1.0 + self.c * chi_an / (1.0 - self.alpha * self.c * chi_an)


NOMINAL = JilesAtherton()
# Other admissible sets, spread over the acceptance window (checked at every run).
ENSEMBLE = [
    JilesAtherton(0.30, 2.6, 0.40, 0.10), JilesAtherton(0.30, 1.6, 0.70, 0.10),
    JilesAtherton(0.40, 2.6, 0.70, 0.10), JilesAtherton(0.40, 2.6, 0.40, 0.15),
    JilesAtherton(0.50, 2.6, 0.60, 0.20), JilesAtherton(0.60, 2.6, 0.70, 0.15),
]

I_DC_TABLE = np.array([0.0, 6.0, 10.0, 20.0, 30.0, 48.0, 60.0, 100.0])       # mA
I_DC_CURVE = np.unique(np.r_[I_DC_TABLE, 3.0, 15.0, 25.0, 36.0, 42.0, 54.0, 70.0, 85.0])
RATINGS = (10.0, 30.0, 100.0)                                                # mA rms
WAVES = ("ac", "pulsating")
I_FAULT = np.geomspace(9.0, 700.0, 30)     # mA rms -- search range of the trip threshold
I_FG = np.array([-30, -20, -10, -6, -3, -1, 0, 0.5, 1, 3, 6, 10, 20, 30, 48, 60], float)
F_FAULT, F_EXC, H_EXC = 50.0, 2000.0, 18.0                                   # Hz, Hz, A/m
STEPS = 400                                # RK4 steps per period
VF_LONG = 40.0      # mA -- IEC 60479-1 curve c1 (start of zone AC-4), long exposure (> ~3 s)


def ja_slope(h, m, sign, p):
    """dM/dH of the Jiles-Atherton model. `p` = (a, alpha, k, c, m_s), arrays allowed."""
    a, alpha, k, c, m_s = p
    x = (h + alpha * m) / a
    small = np.abs(x) < 1e-3
    xs = np.where(small, 1.0, x)
    coth = 1.0 / np.tanh(xs)
    lang = np.where(small, x / 3.0, coth - 1.0 / xs)
    dlang = np.where(small, 1.0 / 3.0 - x * x / 15.0, 1.0 / xs ** 2 - (coth * coth - 1.0))
    m_an = m_s * lang
    # M = (1-c) M_irr + c M_an. Walls move irreversibly only TOWARDS the anhysteretic
    # curve; without this clipping a minor loop would show negative permeability.
    gap = np.maximum(sign * (m_an - m) / (1.0 - c), 0.0)
    chi = (1.0 - c) * gap / k + c * m_s / a * dlang
    return chi / (1.0 - alpha * chi)


def integrate(h_path, m0, p):
    """RK4 along H (the model is rate-independent). h_path: (steps+1, lanes)."""
    out = np.empty_like(h_path)
    out[0] = m = m0
    for i in range(len(h_path) - 1):
        h, dh = h_path[i], h_path[i + 1] - h_path[i]
        s = np.sign(dh)
        k1 = ja_slope(h, m, s, p)
        k2 = ja_slope(h + dh / 2, m + dh * k1 / 2, s, p)
        k3 = ja_slope(h + dh / 2, m + dh * k2 / 2, s, p)
        k4 = ja_slope(h + dh, m + dh * k3, s, p)
        out[i + 1] = m = m + dh * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
    return out


def params(mats, lanes_each=1):
    """Stack materials into per-lane parameter arrays."""
    return tuple(np.repeat([getattr(m, f) for m in mats], lanes_each)
                 for f in ("a", "alpha", "k", "c", "m_s"))


def major_loop(mats, h_pk=20.0, n=1600):
    """Saturating loop (descending then ascending branch): H, B[:, material]."""
    th = np.linspace(0.0, 4.5 * np.pi, 9 * n // 4 + 1)
    h = np.repeat((h_pk * np.sin(th))[:, None], len(mats), axis=1)
    m = integrate(h, np.zeros(len(mats)), params(mats))
    return h[-n - 1:, 0], (MU0 * (m + h))[-n - 1:]


def loop_properties(mat):
    h, b = major_loop([mat])
    half = len(h) // 2 + 1
    hd, bd = h[:half][::-1], b[:half, 0][::-1]                 # descending branch
    return dict(h_c=-np.interp(0.0, bd, hd), br_bs=np.interp(0.0, hd, bd) / mat.b_s,
                mu_i=mat.mu_i)


def admissible(q):
    return 0.3 <= q["h_c"] <= 0.6 and 0.55 <= q["br_bs"] <= 0.65 and 7e4 <= q["mu_i"] <= 1.6e5


# ==============================================================================
# 2. EXPERIMENT 1 -- TYPE A TOROID UNDER DC BIAS
# ==============================================================================


def fault_shape(wave, theta):
    """Instantaneous fault current for 1 A rms."""
    s = np.sin(theta)
    return np.sqrt(2.0) * s if wave == "ac" else 2.0 * np.maximum(s, 0.0)


def steady_loops(wave, i_dc, i_fault, mats=(NOMINAL,), n=STEPS, tol=1e-4,
                 max_cycles=150, core=Core()):
    """
    Steady-state loops for paired lanes (i_dc[j], i_fault[j]) in mA, per material.

    The DC bias is ramped first, then the fault is applied until the flux swing of a
    lane changes by less than `tol` per cycle; converged lanes leave the computation.
    Returns H, B with shape (points, materials, lanes) and the worst last drift.
    """
    i_dc, i_fault = np.broadcast_arrays(np.atleast_1d(i_dc), np.atleast_1d(i_fault))
    n_lane, n_mat = i_dc.size, len(mats)
    p = params(mats, n_lane)
    h_dc = np.tile(core.field(i_dc.ravel()), n_mat)
    amp = np.tile(core.field(i_fault.ravel()), n_mat)
    # The idle half-period of the pulsating wave has dH = 0: nothing to integrate.
    theta = np.linspace(0.0, 2 * np.pi if wave == "ac" else np.pi, n + 1 if wave == "ac" else n // 2 + 1)
    h = h_dc + fault_shape(wave, theta)[:, None] * amp
    m = integrate(np.linspace(0.0, 1.0, 201)[:, None] * h_dc, np.zeros(h_dc.size), p)[-1]
    m_all, swing = np.zeros_like(h), np.zeros(h_dc.size)
    drift, live = np.full(h_dc.size, np.inf), np.arange(h_dc.size)
    for _ in range(max_cycles):
        path = integrate(h[:, live], m[live], tuple(x[live] for x in p))
        new = np.ptp(path + h[:, live], axis=0)
        drift[live] = np.abs(new - swing[live]) / new
        swing[live], m[live], m_all[:, live] = new, path[-1], path
        live = live[drift[live] > tol]
        if not live.size:
            break
    shape = (len(theta), n_mat, n_lane)
    return h.reshape(shape), (MU0 * (m_all + h)).reshape(shape), float(drift.max())


def swing_mt(wave, i_dc, i_fault, mats=(NOMINAL,), n=STEPS):
    """Peak-to-peak flux swing [mT], shape (materials, lanes)."""
    _, b, _ = steady_loops(wave, i_dc, i_fault, mats, n)
    return 1e3 * np.ptp(b, axis=0)


def trip_thresholds(wave, i_dc, mats, ratings):
    """
    Fault current [mA rms] that restores the zero-bias flux swing of each rating.

    Swing(I_fault) is simulated directly on a logarithmic grid, bracketed and solved
    with brentq on its monotone interpolant. Each root is then corrected by direct
    simulation (Newton steps), so no interpolation error is left in the result.
    np.inf = no solution below I_FAULT[-1].
    Result shape: (materials, ratings, i_dc).
    """
    d, f = (x.ravel() for x in np.meshgrid(i_dc, I_FAULT, indexing="ij"))
    q = swing_mt(wave, d, f, mats).reshape(len(mats), len(i_dc), len(I_FAULT))
    base = swing_mt(wave, np.zeros(len(ratings)), np.array(ratings), mats)
    x = np.log(I_FAULT)
    out = np.full((len(mats), len(ratings), len(i_dc)), np.inf)
    slope = np.ones_like(out)
    for a in range(len(mats)):
        for j, bias in enumerate(i_dc):
            g = PchipInterpolator(x, q[a, j])
            for r, rated in enumerate(ratings):
                if bias == 0.0:
                    out[a, r, j] = rated                       # by definition
                elif g(x[-1]) >= base[a, r]:
                    root = brentq(lambda u: g(u) - base[a, r], x[0], x[-1])
                    out[a, r, j], slope[a, r, j] = np.exp(root), g.derivative()(root)
    for a, mat in enumerate(mats):
        r, j = np.nonzero(np.isfinite(out[a]))
        for _ in range(3):
            miss = swing_mt(wave, i_dc[j], out[a, r, j], [mat])[0] - base[a, r]
            out[a, r, j] *= np.exp(-miss / slope[a, r, j])
    return out


def nominal_task(wave):
    """Everything needed for one fault waveform with the nominal material."""
    core = Core()
    h, b, drift = steady_loops(wave, I_DC_CURVE, 30.0)
    h, b = h[:, 0], b[:, 0]
    swing = np.ptp(b, axis=0)
    dt = 1.0 / F_FAULT / STEPS
    e = -core.n_s * core.a_e * np.gradient(b, dt, axis=0)
    trip = trip_thresholds(wave, I_DC_CURVE, [NOMINAL], RATINGS)[0]
    # Direct re-simulation at the roots, with half the step: checks both at once.
    r, j = np.nonzero(np.isfinite(trip))
    again = swing_mt(wave, I_DC_CURVE[j], trip[r, j], n=2 * STEPS)[0]
    base = swing_mt(wave, np.zeros(3), np.array(RATINGS), n=2 * STEPS)[0]
    fine = swing_mt(wave, I_DC_CURVE, 30.0, n=2 * STEPS)[0]
    return dict(h=h, b=b, e=e, drift=drift, swing=1e3 * swing, trip=trip,
                mu=swing / (MU0 * np.ptp(h, axis=0)), retention=swing / swing[0],
                e_pos=e.max(axis=0), e_neg=e.min(axis=0),
                root_err=float(np.max(np.abs(again / base[r] - 1))),
                step_err=float(np.max(np.abs(1e3 * swing / fine - 1))))


def ensemble_task(wave):
    """Trip thresholds of the 30 mA device for the other admissible materials."""
    return trip_thresholds(wave, I_DC_TABLE, ENSEMBLE, (30.0,))[:, 0]


# ==============================================================================
# 3. EXPERIMENT 2 -- TYPE B FLUXGATE CHANNEL
# ==============================================================================


def fluxgate_task(n=1000, n_cycles=8):
    """
    Sense voltage of a core driven at F_EXC deep into saturation, for each I_FG.

    The FFT covers an integer number of excitation cycles with a rectangular window,
    as in Part 1: every harmonic falls on a bin and there is no leakage.
    Demodulated output = 2nd-harmonic component in quadrature with the excitation.
    """
    core = Core()
    theta = 2 * np.pi * np.arange(n + 1) / n
    h_dc = core.field(I_FG)
    p = params([NOMINAL], I_FG.size)
    m = integrate(np.linspace(0, 1, 201)[:, None] * h_dc, np.zeros(I_FG.size), p)[-1]
    h = h_dc + H_EXC * np.sin(theta)[:, None]
    for _ in range(3):                                         # saturation erases history
        path = integrate(h, m, p)
        closure = float(np.max(np.abs(path[-1] - m)) / NOMINAL.m_s)
        m = path[-1]
    b = np.tile((MU0 * (path + h))[:-1], (n_cycles, 1))
    e = core.n_fg * core.a_e * (np.roll(b, -1, 0) - np.roll(b, 1, 0)) * n * F_EXC / 2.0
    spec = rfft(e, axis=0) * 2.0 / len(e) / np.sqrt(2.0)       # rms phasors
    freqs = np.arange(len(spec)) * F_EXC / n_cycles
    harm = spec[::n_cycles]                                    # harm[k] = order k
    return dict(freqs=freqs, mag=np.abs(spec), harm=harm, demod=harm[2].imag, closure=closure)


# ==============================================================================
# 4. REPORTING
# ==============================================================================


def _rule(char: str = "-", n: int = 78) -> str:
    return char * n


def fmt_trip(x: float) -> str:
    return f"{x:.1f}" if np.isfinite(x) else f">{I_FAULT[-1]:.0f}"


def bias_for_ratio(trip, rated, ratio=1.5):
    """I_DC [mA] at which the trip threshold reaches ratio * rated."""
    ok = np.isfinite(trip)
    x, y = I_DC_CURVE[ok], trip[ok] / rated
    if y.max() < ratio:
        return np.inf
    return brentq(lambda u: float(PchipInterpolator(x, y)(u)) - ratio, 0.0, x[-1])


def run(make_plots=False, make_csv=False):
    core = Core()
    with ProcessPoolExecutor(min(5, os.cpu_count() or 1)) as ex:
        nom = {w: ex.submit(nominal_task, w) for w in WAVES}
        ens = {w: ex.submit(ensemble_task, w) for w in WAVES}
        fg_f = ex.submit(fluxgate_task, 2000)
        fg = fluxgate_task(1000)
        nom = {w: f.result() for w, f in nom.items()}
        ens = {w: f.result() for w, f in ens.items()}
        fg_fine = fg_f.result()
    col = [int(np.flatnonzero(I_DC_CURVE == x)[0]) for x in I_DC_TABLE]

    out = []
    A = out.append
    A(_rule("="))
    A(" RCD MAGNETICS -- JILES-ATHERTON TOROID UNDER SMOOTH DC BIAS")
    A(_rule("="))
    A(f" Core      : l_e = {core.l_e*1e3:.2f} mm, A_e = {core.a_e*1e6:.1f} mm2, "
      f"H = {core.field(1.0):.5f} A/m per mA")
    A(" Material  : representative soft nanocrystalline toroid, B_s = 1.2 T")
    A(f"{'':>13}{'a':>6}{'alpha':>11}{'k':>6}{'c':>6} | {'H_c':>5} {'B_r/B_s':>8} {'mu_i':>8}")
    props = [loop_properties(m) for m in [NOMINAL] + ENSEMBLE]
    for i, (m, q) in enumerate(zip([NOMINAL] + ENSEMBLE, props)):
        A(f"  {'nominal' if i == 0 else f'variant {i}':<11}{m.a:>6.2f}{m.alpha:>11.2e}{m.k:>6.2f}"
          f"{m.c:>6.2f} | {q['h_c']:>5.2f} {q['br_bs']:>8.2f} {q['mu_i']:>8.0f}"
          f"{'' if admissible(q) else '   OUTSIDE WINDOW'}")

    for w, title in zip(WAVES, ("SINUSOIDAL FAULT, 30 mA rms (42.4 mA peak)",
                                "PULSATING DC FAULT, 30 mA rms (60 mA peak, same polarity as I_DC)")):
        r = nom[w]
        A("")
        A(_rule("="))
        A(f" TYPE A -- {title}")
        A(_rule("="))
        A(f"{'I_DC':>5} {'dB_pp':>8} {'mu_eff':>8} {'retained':>9} {'e_s max/min':>14} "
          f"| {'trip 10mA':>9} {'30mA':>7} {'100mA':>7} | {'30mA band':>12}")
        A(f"{'[mA]':>5} {'[mT]':>8} {'[-]':>8} {'[%]':>9} {'[V]':>14} "
          f"| {'[mA rms]':>9} {'':>7} {'':>7} | {'(variants)':>12}")
        A(_rule())
        for t, j in enumerate(col):
            lo = min(ens[w][:, t].min(), r["trip"][1, j])
            hi = max(ens[w][:, t].max(), r["trip"][1, j])
            A(f"{I_DC_CURVE[j]:>5.0f} {r['swing'][j]:>8.1f} {r['mu'][j]:>8.0f} "
              f"{100*r['retention'][j]:>9.1f} {r['e_pos'][j]:>+7.2f}/{r['e_neg'][j]:<+6.2f} "
              f"| {fmt_trip(r['trip'][0, j]):>9} {fmt_trip(r['trip'][1, j]):>7} "
              f"{fmt_trip(r['trip'][2, j]):>7} | {fmt_trip(lo)+'-'+fmt_trip(hi):>12}")
    A("")
    j48 = col[5]
    ac = nom["ac"]
    h0 = NOMINAL.b_s / (MU0 * 80000.0)
    A("  Reading the table")
    A(f"  - Dividing 30 mA by the retained swing would give {30/ac['retention'][j48]:.0f} mA at 48 mA (AC). The")
    A(f"    solved threshold is {ac['trip'][1, j48]:.1f} mA: a larger AC fault fights its way out of the bias.")
    A("  - A same-polarity pulsating fault cannot, so its threshold runs away.")
    A(f"  - Naive B = B_s tanh(H/H_0) with mu_i = 80000 (H_0 = {h0:.1f} A/m) would lose only "
      f"{100*np.tanh(core.field(48.0)/h0)**2:.1f} %")
    A("    of the small-signal permeability at 48 mA: no hysteresis, no blinding.")
    A("  I_DC that raises the trip threshold by 50 %:")
    for w in WAVES:
        vals = [bias_for_ratio(nom[w]["trip"][r], rated) for r, rated in enumerate(RATINGS)]
        A(f"    {w:<10}" + "   ".join(
            f"{rated:.0f} mA RCD: " + (f"{v:.0f} mA" if np.isfinite(v) else "> 100 mA")
            for rated, v in zip(RATINGS, vals)))

    ratio = fg["demod"] / np.abs(fg["harm"][1][I_FG == 0][0])
    i6, i0, im6 = (int(np.flatnonzero(I_FG == x)[0]) for x in (6, 0, -6))
    sens = fg["demod"][i6] / 6.0
    dev = np.array([d / (sens * i) - 1 if i else 0.0 for d, i in zip(fg["demod"], I_FG)])
    lin = np.abs(I_FG) <= 30
    A("")
    A(_rule("="))
    A(f" TYPE B -- FLUXGATE CHANNEL  ({F_EXC/1e3:.0f} kHz, {H_EXC:.0f} A/m peak, {core.n_fg} sense turns)")
    A(_rule("="))
    A(f"{'I_DC [mA]':>10} {'e_2f [mV rms]':>14} {'e_2f/e_1f [%]':>14} {'phase [deg]':>12} "
      f"{'mV per mA':>10} {'lin. error':>11}")
    A(_rule())
    for i, x in enumerate(I_FG):
        ph = "--" if x == 0 else f"{np.degrees(np.angle(fg['harm'][2][i] / fg['harm'][2][i6])):.1f}"
        A(f"{x:>10.1f} {1e3*fg['demod'][i]:>14.3f} {100*ratio[i]:>14.4f} {ph.replace('-180.0', '180.0'):>12} "
          + (f"{'--':>10} {'--':>11}" if x == 0 else f"{1e3*fg['demod'][i]/x:>10.3f} {100*dev[i]:>+10.3f}%"))

    # -- Self-verification ----------------------------------------------------
    even = max(np.abs(fg["harm"][k][i0]) for k in (2, 4, 6)) / np.abs(fg["harm"][1][i0])
    nz = I_FG != 0
    fg_step = np.max(np.abs(fg["demod"][nz] / fg_fine["demod"][nz] - 1))
    checks = [
        ("Material sets inside acceptance window", float(sum(not admissible(q) for q in props)), 0.5),
        ("dt vs dt/2 on dB_pp (both faults)", max(nom[w]["step_err"] for w in WAVES), 5e-3),
        ("dt vs dt/2 on fluxgate e_2f", float(fg_step), 5e-3),
        ("Flux-swing drift per cycle, last cycle", max(nom[w]["drift"] for w in WAVES), 1e-4),
        ("Trip roots re-simulated at dt/2", max(nom[w]["root_err"] for w in WAVES), 5e-3),
        ("Fluxgate loop closure", fg["closure"], 1e-6),
        ("Even harmonics at I_DC = 0, |e_2k|/|e_1|", float(even), 1e-4),
        ("Sign reversal, |e_2f(-6)+e_2f(6)|/e_2f(6)",
         float(abs(fg["demod"][im6] + fg["demod"][i6]) / fg["demod"][i6]), 1e-3),
        ("Fluxgate linearity up to +/-30 mA", float(np.max(np.abs(dev[lin]))), 1e-2),
        ("Fluxgate monotonic (violations)", float(np.sum(np.diff(fg["demod"]) <= 0)), 0.5),
        ("Trip threshold monotonic in I_DC (violations)",
         float(sum(np.sum(np.diff(t[np.isfinite(t)]) <= 0) for w in WAVES for t in nom[w]["trip"])), 0.5),
    ]
    A("")
    A(_rule("="))
    A(" SELF-VERIFICATION  (numerics only -- not a validation against a real RCD)")
    A(_rule("="))
    for name, val, lim in checks:
        A(f"  {name:<46} {val:9.2e}  < {lim:7.1e}   {'OK' if val < lim else 'FAILED'}")
    A(f"  Even-harmonic floor at I_DC = 0: {20*np.log10(max(even, 1e-300)):.0f} dB relative to f_exc")
    A(_rule("="))
    print("\n".join(out))

    res = dict(nom=nom, ens=ens, fg=fg, ratio=ratio, dev=dev, col=col,
               ok=all(v < lim for _, v, lim in checks))
    if make_csv:
        export_csv(res)
    if make_plots:
        make_figures(res)
    return res


def _figdir():
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
    os.makedirs(d, exist_ok=True)
    return os.path.normpath(d)


def export_csv(res):
    path = os.path.join(_figdir(), "rcd_blinding_curve.csv")
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["fault", "I_DC_mA", "dB_pp_mT", "mu_eff", "retention_pct", "e_max_V", "e_min_V",
                    "I_trip_10mA_RCD", "I_trip_30mA_RCD", "I_trip_100mA_RCD"])
        for name in WAVES:
            r = res["nom"][name]
            for j, x in enumerate(I_DC_CURVE):
                w.writerow([name, f"{x:g}", f"{r['swing'][j]:.3f}", f"{r['mu'][j]:.0f}",
                            f"{100*r['retention'][j]:.3f}", f"{r['e_pos'][j]:.4f}",
                            f"{r['e_neg'][j]:.4f}"] + [fmt_trip(t) for t in r["trip"][:, j]])
    print(f"\n[csv]  {path}")
    path = os.path.join(_figdir(), "fluxgate_response.csv")
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["I_DC_mA", "e_2f_demod_mV_rms", "e_2f_over_e_1f_pct", "linearity_error_pct"])
        for i, x in enumerate(I_FG):
            w.writerow([f"{x:g}", f"{1e3*res['fg']['demod'][i]:.5f}", f"{100*res['ratio'][i]:.5f}",
                        f"{100*res['dev'][i]:.4f}"])
    print(f"[csv]  {path}")


def make_figures(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outdir = _figdir()
    red, blue, green, orange = "#c0392b", "#2980b9", "#27ae60", "#e67e22"
    ac, pu, ens = res["nom"]["ac"], res["nom"]["pulsating"], res["ens"]

    # --- Fig 5: minor loops and secondary EMF ------------------------------
    fig, ax = plt.subplots(1, 2, figsize=(12, 5.2))
    h, b = major_loop([NOMINAL])
    ax[0].plot(h, b[:, 0], lw=1.2, color="grey", label="major loop")
    t_ms = np.linspace(0, 20, STEPS + 1)
    for x, c in zip((0, 6, 30, 48), (green, blue, orange, red)):
        j = int(np.flatnonzero(I_DC_CURVE == x)[0])
        ax[0].plot(ac["h"][:, j], ac["b"][:, j], lw=2.0, color=c,
                   label=f"I_DC = {x} mA: {ac['swing'][j]:.0f} mT p-p")
        ax[1].plot(t_ms, ac["e"][:, j], lw=1.8, color=c, label=f"I_DC = {x} mA")
    ax[0].set_xlim(-2.5, 2.5); ax[0].set_ylim(-1.3, 1.3)
    ax[0].set_xlabel("H [A/m]"); ax[0].set_ylabel("B [T]")
    ax[0].set_title("Steady-state B(H) loops, 30 mA rms sinusoidal fault")
    ax[0].legend(loc="lower right", fontsize=9)
    ax[1].set_xlabel("time [ms]"); ax[1].set_ylabel(f"e_s [V]  (open circuit, N_s = {Core().n_s})")
    ax[1].set_title("Secondary EMF over one 50 Hz cycle")
    ax[1].legend(loc="upper right", fontsize=9)
    for a in ax:
        a.grid(alpha=0.3); a.axhline(0, color="k", lw=0.6)
    fig.suptitle("Type A toroid -- smooth DC pushes the core up its knee", fontweight="bold")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig5_rcd_bh_loops.png"), dpi=160)
    plt.close(fig)

    # --- Fig 6: permeability and trip threshold ----------------------------
    fig, ax = plt.subplots(1, 2, figsize=(12, 5.4))
    for r, c, ls, lab in ((ac, blue, "-", "sinusoidal AC fault"), (pu, red, "--", "pulsating DC fault")):
        ax[0].plot(I_DC_CURVE, 100 * r["retention"], ls, marker="o", ms=4, lw=1.8, color=c, label=lab)
        for x in (6, 48):
            j = int(np.flatnonzero(I_DC_CURVE == x)[0])
            off = {("ac", 6): (8, 8), ("ac", 48): (6, -17),
                   ("pu", 6): (-2, -42), ("pu", 48): (8, 10)}["ac" if r is ac else "pu", x]
            ax[0].annotate(f"{100*r['retention'][j]:.0f} %", (x, 100 * r["retention"][j]), xytext=off,
                           textcoords="offset points", fontsize=9, color=c)
    ax[0].set_ylim(0, 112); ax[0].set_ylabel("mu_eff(I_DC) / mu_eff(0)  [%]")
    ax[0].set_title("Effective incremental permeability, 30 mA fault")
    cap = I_FAULT[-1]
    for r, (rated, c) in enumerate(zip(RATINGS, (green, blue, orange))):
        for d, ls in ((ac, "-"), (pu, "--")):
            ok = np.isfinite(d["trip"][r])
            ax[1].plot(I_DC_CURVE[ok], d["trip"][r][ok], ls, lw=1.9, color=c,
                       label=f"{rated:.0f} mA RCD" if d is ac else None)
            if not ok.all():                                   # threshold leaves the search range
                ax[1].plot(I_DC_CURVE[ok][-1], d["trip"][r][ok][-1], "^", ms=8, color=c)
    for w in WAVES:                                            # spread of admissible materials
        lo = np.minimum(ens[w].min(axis=0), res["nom"][w]["trip"][1, res["col"]])
        hi = np.maximum(ens[w].max(axis=0), res["nom"][w]["trip"][1, res["col"]])
        ax[1].fill_between(I_DC_TABLE, lo, np.minimum(hi, cap), color=blue, alpha=0.13, lw=0)
    ax[1].axhspan(VF_LONG, cap, color=red, alpha=0.06, lw=0)
    ax[1].axhline(VF_LONG, color=red, lw=1.0)
    ax[1].text(98, 9, "red line: IEC 60479-1 curve c1, ~40 mA for\nexposure > 3 s (zone AC-4 above it)",
               color=red, fontsize=8, ha="right", va="bottom")
    ax[1].set_yscale("log"); ax[1].set_ylim(8, cap)
    ax[1].set_yticks([10, 20, 30, 50, 100, 200, 500], ["10", "20", "30", "50", "100", "200", "500"])
    ax[1].set_ylabel("I_trip,eff  [mA rms]  (log)")
    ax[1].set_title("Computed effective trip current")
    ax[1].plot([], [], "-", color="k", label="sinusoidal AC fault")
    ax[1].plot([], [], "--", color="k", label="pulsating DC fault")
    ax[1].plot([], [], "^", color="k", label=f"no trip below {cap:.0f} mA beyond")
    ax[1].fill_between([], [], color=blue, alpha=0.2, label="30 mA: other materials")
    ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), fontsize=8, ncol=4, frameon=False)
    ax[0].legend(loc="upper right", fontsize=9)
    for a in ax:
        a.set_xlabel("smooth DC residual current I_DC [mA]"); a.set_xlim(0, 100)
        a.grid(alpha=0.3, which="both")
        for x in (6, 48):
            a.axvline(x, color="grey", ls=":", lw=1.2)
    ax[0].text(7, 4, "6 mA\nIEC 61008-1\ncl. 9.9.3", fontsize=8, color="grey")
    ax[0].text(49, 4, "48 mA = 12 x 4 mA", fontsize=8, color="grey")
    ax[1].text(7, cap * 0.93, "6 mA", fontsize=8, color="grey", va="top")
    ax[1].text(47, cap * 0.93, "48 mA", fontsize=8, color="grey", va="top", ha="right")
    fig.suptitle("Type A blinding under smooth DC -- Jiles-Atherton core", fontweight="bold")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig6_rcd_blinding_threshold.png"), dpi=160)
    plt.close(fig)

    # --- Fig 7: fluxgate ----------------------------------------------------
    fg = res["fg"]
    i0, i6 = (int(np.flatnonzero(I_FG == x)[0]) for x in (0, 6))
    e1 = np.abs(fg["harm"][1][i0])
    k = np.arange(1, 7)
    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    floor = 1e-3
    for i, c, dx, lab in ((i0, green, -0.13, "I_DC = 0 mA (odd orders only)"), (i6, red, 0.13, "I_DC = 6 mA")):
        v = 100 * np.abs(fg["harm"][k, i]) / e1
        ax[0].bar(k * F_EXC / 1e3 + dx, np.maximum(v - floor, 0), bottom=floor, width=0.24, color=c, label=lab)
        if i == i6:
            for o in (2, 4, 6):
                ax[0].text(o * F_EXC / 1e3 + dx, v[o - 1] * 1.25, f"{v[o-1]:.2f} %", ha="center", fontsize=8, color=c)
    ax[0].set_yscale("log"); ax[0].set_ylim(floor, 900); ax[0].set_xlim(0, 13)
    ax[0].set_xticks(k * F_EXC / 1e3, [f"{o*F_EXC/1e3:.0f}\n({o}f)" for o in k])
    ax[0].set_xlabel("frequency [kHz]"); ax[0].set_ylabel("sense voltage, % of e_1f  (log)")
    ax[0].set_title("Fluxgate spectrum (scipy.fft, integer cycles)")
    ax[0].legend(loc="upper right", fontsize=9)
    m = np.abs(I_FG) <= 30
    ax[1].plot(I_FG[m], 1e3 * fg["demod"][m], "o-", lw=1.8, ms=5, color=blue)
    ax[1].set_xlabel("smooth DC residual current I_DC [mA]"); ax[1].set_ylabel("demodulated e_2f [mV rms]")
    ax[1].set_title("Synchronous 2nd-harmonic output")
    top = 1e3 * fg["demod"][m].max()
    ax[1].set_xlim(-33, 33); ax[1].set_ylim(-1.2 * top, 1.2 * top)
    for x, c, lab in ((6, orange, "+/-6 mA  RDC-DD (IEC 62955)"), (30, red, "+/-30 mA  Type B rated current")):
        ax[1].axvline(x, color=c, ls="--", lw=1.2, label=lab); ax[1].axvline(-x, color=c, ls="--", lw=1.2)
    ax[1].legend(loc="upper left", bbox_to_anchor=(0.1, 1.0), fontsize=9)
    for a in ax:
        a.grid(alpha=0.3)
    ax[1].axhline(0, color="k", lw=0.6); ax[1].axvline(0, color="k", lw=0.6)
    fig.suptitle("Type B fluxgate channel -- DC breaks half-wave symmetry", fontweight="bold")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig7_typeb_fluxgate.png"), dpi=160)
    plt.close(fig)
    print(f"[plots] 3 figures written to {outdir}")


def main():
    p = argparse.ArgumentParser(description="Type A blinding and Type B fluxgate simulation")
    p.add_argument("--plots", action="store_true", help="render PNG figures (fig5..fig7)")
    p.add_argument("--csv", action="store_true", help="export the two result tables to CSV")
    a = p.parse_args()
    if not run(make_plots=a.plots, make_csv=a.csv)["ok"]:
        raise SystemExit("self-verification FAILED")


if __name__ == "__main__":
    main()
