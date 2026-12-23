#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
 DEPOT OPERATING ENVELOPE, PFC RESONANCE AND 10-YEAR COST COMPARISON
================================================================================
 Portfolio Q1 -- Power Quality & Harmonics in High-Power Non-Linear Loads
 Author : Iliass KAOUACHI -- ENSAM Meknes, Electromechanical & Industrial Digitalization
 Licence: MIT

 WHAT THIS SCRIPT DOES
 ---------------------
 The network, the load signature and the AHF come from ahf_thd_simulation.py.
 Nothing is redefined here.

 Study 1  Operating envelope. THD_I (referred to the actual I_1), TDD (referred to
          the maximum demand current I_L), THD_V and AHF loading when chargers are
          switched off and when they taper at high state of charge.
 Study 2  Shunt capacitor bank at the PCC, plain or with a 7 % detuning reactor:
          driving-point impedance, THD_V and capacitor current for 0-300 kVAR.
 Study 3  10-year net present cost: 6-pulse chargers + AHF against AFE chargers.

 ASSUMPTIONS THAT ARE NOT DATA
 -----------------------------
 - TAPER. I_h/I_1 is multiplied by lambda^-b at charging power lambda (p.u.), the
   same factor for every order, with unchanged phases. b = 0.45 (range 0.30-0.60) is
   an ENGINEERING SENSITIVITY ASSUMPTION standing for the shorter conduction blocks of
   a lightly loaded bridge. It is not a datasheet curve and not a fit.
 - DAMPING. R_s of Part 1 (constant with frequency), capacitor tan(delta) = 0.002,
   detuning reactor X/R = 50 at 50 Hz, and a 30 kW resistive auxiliary load. Every
   resonance result is also given without the auxiliary load.
 - LINEARITY. The chargers inject prescribed currents. Above roughly 15-20 % THD_V a
   real bridge would react and a protection would trip, so read those values as "the
   bank resonates", not as a predicted voltage.
 - COSTS. Indicative European / Moroccan industrial orders of magnitude, NOT quotes.

 USAGE
 -----
   python depot_sensitivity_and_tco.py              # console report + self-checks
   python depot_sensitivity_and_tco.py --plots      # + fig8..fig10 into ../figures/
   python depot_sensitivity_and_tco.py --csv        # + three CSV files
================================================================================
"""

from __future__ import annotations

import argparse
import csv
import os
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks

from ahf_thd_simulation import (
    IEEE519_BANDS, IEEE519_TABLE2, LoadSpectrum, SystemConfig, apply_ahf,
    background_emf, pcc_voltage, short_circuit_ratio, source_impedance,
    thd_fundamental, total_rms,
)

# ==============================================================================
# 1. PARAMETERS
# ==============================================================================

N_MAX = 12                              # chargers; I_1 = i1_rms with all of them on
TAPER_B, TAPER_RANGE = 0.45, (0.30, 0.60)
LAMBDAS = np.round(np.linspace(1.0, 0.25, 16), 4)     # taper: charging power, p.u.
N_FEW = 3                               # small group used to show the THD_I trap


@dataclass
class Bank:
    """Three-phase shunt bank. q_c is the reactive power DELIVERED at nominal voltage."""

    q_c: float = 100e3                  # var
    p: float = 0.0                      # detuning factor X_L / X_C (0 = plain bank)
    tan_delta: float = 0.002            # capacitor loss tangent
    x_over_r: float = 50.0              # detuning reactor, at 50 Hz


@dataclass
class TcoCommon:
    years: int = 10
    rate: float = 0.05                  # real discount rate, constant prices
    tariff: float = 0.12                # EUR/kWh
    hours: float = 2500.0               # equivalent full-load hours per year
    type_b: float = 500.0               # EUR per charger, placeholder: same in both options


@dataclass
class AhfOption:
    capex: float = 27e3                 # EUR, 200 A unit + cubicle + CTs + installation
    maint: float = 0.02                 # of capex, per year
    loss_frac: float = 0.025            # of rated kVA, during active hours


@dataclass
class AfeOption:
    premium: float = 3000.0             # EUR per 60 kW charger, over a 6-pulse one
    maint: float = 0.02                 # of the premium, per year (same rule as the AHF)
    eff_penalty: float = 0.005          # full-load efficiency loss against a diode bridge
    thd_i: float = 0.05                 # upper bound of the usual "< 5 %" statement


@dataclass
class TcoCase:
    common: TcoCommon = field(default_factory=TcoCommon)
    ahf: AhfOption = field(default_factory=AhfOption)
    afe: AfeOption = field(default_factory=AfeOption)


P_AUX = 30e3                            # W, resistive lighting / heating on the busbar
Q_MARK = 100e3                          # var, the bank an installer would pick

# ==============================================================================
# 2. STUDY 1 -- OPERATING ENVELOPE
# ==============================================================================


def depot_current(n, lam, cfg, load, b=TAPER_B):
    """Load phasors with n chargers on, each at charging power lam (p.u.)."""
    i = load.phasors(cfg.i1_rms * n / N_MAX * lam)
    i[load.orders != 1] *= lam ** -b
    return i


def table2_ok(i, orders, i_l, limits):
    """Every IEEE 519 Table 2 criterion covered by the model, referred to I_L."""
    pct = 100 * np.abs(i) / i_l
    tdd = np.sqrt(np.sum(pct[orders != 1] ** 2))
    bands = [pct[(orders >= lo) & (orders < hi)].max(initial=0) <= lim
             for (lo, hi), lim in zip(IEEE519_BANDS, limits[1])]
    return bool(tdd <= limits[2] and all(bands))


def operating_point(n, lam, cfg, load, b=TAPER_B):
    o, i_l = load.orders, cfg.i1_rms
    limits = next(r for r in IEEE519_TABLE2 if short_circuit_ratio(cfg) < r[0])
    i_off = depot_current(n, lam, cfg, load, b)
    i_inj, i_on = apply_ahf(i_off, o, cfg)
    out = {"n": n, "lam": lam, "demand": 100 * np.abs(i_off[0]) / i_l,
           "ahf": 100 * total_rms(i_inj) / cfg.ahf_i_rating}
    for tag, i in (("off", i_off), ("on", i_on)):
        v = pcc_voltage(i, o, cfg)
        out |= {f"thdi_{tag}": thd_fundamental(i, o), f"thdv_{tag}": thd_fundamental(v, o),
                f"tdd_{tag}": 100 * total_rms(i[o != 1]) / i_l,
                f"vh_{tag}": 100 * np.abs(v[o != 1]).max() / np.abs(v[0]),
                f"ok_{tag}": table2_ok(i, o, i_l, limits)}
    return out


def sweep(points, cfg, load, b=TAPER_B):
    rows = [operating_point(n, lam, cfg, load, b) for n, lam in points]
    return {k: np.array([r[k] for r in rows]) for k in rows[0]}


def study_envelope(cfg, load):
    few = [(N_FEW, x) for x in LAMBDAS]
    full = [(N_MAX, x) for x in LAMBDAS]
    return {
        "count": sweep([(n, 1.0) for n in range(2, N_MAX + 1)], cfg, load),
        "taper": sweep(full, cfg, load), "few": sweep(few, cfg, load),
        "taper_lo": sweep(full, cfg, load, TAPER_RANGE[0]),
        "taper_hi": sweep(full, cfg, load, TAPER_RANGE[1]),
    }


# ==============================================================================
# 3. STUDY 2 -- CAPACITOR BANK
# ==============================================================================


def bank_impedance(h, bank, cfg):
    """
    Series R-L-C, per phase. The reactor raises the 50 Hz output by 1/(1-p), so
    X_C is chosen to deliver q_c: X_C = U^2 / (q_c (1-p)), X_L = p X_C.
    """
    x_c = cfg.u_ll ** 2 / bank.q_c / (1.0 - bank.p)
    x_l = bank.p * x_c
    return x_c / h * (bank.tan_delta - 1j) + x_l * (1j * h + 1.0 / bank.x_over_r)


def pcc_admittance(h, bank, p_aux, cfg):
    y = 1.0 / source_impedance(h, cfg) + p_aux / cfg.u_ll ** 2
    return y + 1.0 / bank_impedance(h, bank, cfg) if bank.q_c > 0 else y


def pcc_with_bank(i_grid, bank, p_aux, cfg, orders):
    """Nodal solution at the PCC. Returns (V_h, I_C,h)."""
    h = orders.astype(float)
    v = (background_emf(orders, cfg) / source_impedance(h, cfg) - i_grid) \
        / pcc_admittance(h, bank, p_aux, cfg)
    return v, v / bank_impedance(h, bank, cfg) if bank.q_c > 0 else np.zeros_like(v)


def q_resonant(h, cfg):
    """Bank whose lossless parallel resonance with L_s falls on order h [var]."""
    return cfg.u_ll ** 2 / (h ** 2 * cfg.w1 * cfg.l_s)


def peak_order(bank, p_aux, cfg, lo, hi):
    """Order of the |Z_PCC| maximum in [lo, hi]."""
    return minimize_scalar(lambda h: -1 / abs(pcc_admittance(h, bank, p_aux, cfg)),
                           bounds=(lo, hi), method="bounded", options={"xatol": 1e-9}).x


def study_bank(cfg, load):
    o = load.orders
    i_off = load.phasors(cfg.i1_rms)
    i_on = apply_ahf(i_off, o, cfg)[1]
    exact = [q_resonant(h, cfg) for h in o[1:] if q_resonant(h, cfg) <= 300e3]
    q = np.unique(np.concatenate([np.arange(0, 301) * 1e3, exact]))      # 1 kVAR + exact peaks
    curves = {}
    for p in (0.0, 0.07):
        for aux in (P_AUX, 0.0):
            for tag, i in (("off", i_off), ("on", i_on)):
                thd, vh, ic = [], [], []
                for x in q:
                    v, c = pcc_with_bank(i, Bank(x, p), aux, cfg, o)
                    thd.append(thd_fundamental(v, o))
                    vh.append(100 * np.abs(v[1:]).max() / np.abs(v[0]))
                    ic.append(total_rms(c) / np.abs(c[0]) if x > 0 else 1.0)
                curves[p, aux, tag] = {"thdv": np.array(thd), "vh": np.array(vh), "ic": np.array(ic)}
    v = pcc_voltage(i_off, o, cfg)
    s1 = 3 * v[0] * np.conj(i_off[0])
    return {"q": q, "curves": curves, "P": s1.real, "Q": s1.imag}


def at_q(bank_res, q, p, aux=P_AUX, tag="off"):
    j = int(np.argmin(np.abs(bank_res["q"] - q)))
    return {k: a[j] for k, a in bank_res["curves"][p, aux, tag].items()}


# ==============================================================================
# 4. STUDY 3 -- TEN-YEAR COST
# ==============================================================================


def npv(capex, annual, years, rate):
    """Net present cost: capex at year 0, equal end-of-year payments."""
    return capex + sum(annual / (1.0 + rate) ** y for y in range(1, years + 1))


def loss_powers(case, cfg, load):
    """
    Extra losses at full load [kW], against the same ideal reference for both options:
    a diode front end feeding a purely active, sinusoidal line current.
    """
    o = load.orders
    i_load = load.phasors(cfg.i1_rms)
    i_grid = apply_ahf(i_load, o, cfg)[1]
    v1 = pcc_voltage(i_load, o, cfg)[0]
    p_kw = 3e-3 * (v1 * np.conj(i_load[0])).real
    i_act = 1e3 * p_kw / 3 / np.abs(v1)
    path = lambda i_rms: 3e-3 * cfg.r_s * (i_rms ** 2 - i_act ** 2)
    kva = np.sqrt(3) * cfg.u_ll * cfg.ahf_i_rating / 1e3
    return {"ahf_conv": case.ahf.loss_frac * kva, "ahf_path": path(total_rms(i_grid)),
            "afe_conv": case.afe.eff_penalty * p_kw,
            "afe_path": path(i_act * np.sqrt(1 + case.afe.thd_i ** 2)),
            "harm_unfiltered": 3e-3 * cfg.r_s * total_rms(i_load[1:]) ** 2,
            "harm_filtered": 3e-3 * cfg.r_s * total_rms(i_grid[1:]) ** 2}


def tco(case, cfg, load):
    """Net present cost breakdown of both options and the break-even AFE premium."""
    c, a, f = case.common, case.ahf, case.afe
    kw = loss_powers(case, cfg, load)
    af = npv(0.0, 1.0, c.years, c.rate)                                # annuity factor
    per_kw = c.hours * c.tariff * af
    out = {
        "ahf": {"type_b": N_MAX * c.type_b, "capex": a.capex, "maint": a.maint * a.capex * af,
                "energy": (kw["ahf_conv"] + kw["ahf_path"]) * per_kw},
        "afe": {"type_b": N_MAX * c.type_b, "capex": N_MAX * f.premium,
                "maint": f.maint * N_MAX * f.premium * af,
                "energy": (kw["afe_conv"] + kw["afe_path"]) * per_kw},
        "kw": kw,
    }
    for k in ("ahf", "afe"):
        out[k]["total"] = sum(out[k].values())
    fixed = out["ahf"]["total"] - out["afe"]["type_b"] - out["afe"]["energy"]
    out["breakeven"] = fixed / (N_MAX * (1 + f.maint * af))
    return out


def vary(case, part, **kw):
    return replace(case, **{part: replace(getattr(case, part), **kw)})


SENSITIVITY = [                         # (label, dataclass, field, low, high)
    ("AHF installed cost, 22-32 kEUR", "ahf", "capex", 22e3, 32e3),
    ("AFE maintenance, 0-2 % of premium", "afe", "maint", 0.0, 0.02),
    ("AFE efficiency penalty, 0.4-0.6 %", "afe", "eff_penalty", 0.004, 0.006),
    ("AHF losses, 2-3 % of rated kVA", "ahf", "loss_frac", 0.02, 0.03),
    ("Full-load hours, 1500-4500 h/yr", "common", "hours", 1500.0, 4500.0),
    ("Tariff, 0.08-0.20 EUR/kWh", "common", "tariff", 0.08, 0.20),
    ("Discount rate, 3-8 %", "common", "rate", 0.03, 0.08),
]
HOURS = np.arange(1500, 4501, 500)
TARIFFS = (0.08, 0.12, 0.16, 0.20)


# ==============================================================================
# 5. SELF-VERIFICATION
# ==============================================================================


def self_checks(res, cfg, load):
    o, checks = load.orders, []
    add = lambda name, value, limit: checks.append((name, float(value), limit))
    err = [abs(peak_order(Bank(q_resonant(h, cfg)), P_AUX, cfg, h - 1.5, h + 1.5) / h - 1)
           for h in (5, 7, 11, 13)]
    add("Q_c(h) formula vs numerical |Z| peak, h = 5..13", max(err), 5e-3)
    tuned = minimize_scalar(lambda h: abs(bank_impedance(h, Bank(p=0.07), cfg)), bounds=(2, 6),
                            method="bounded", options={"xatol": 1e-9}).x
    add("Detuned bank: |Z| minimum vs 1/sqrt(p)", abs(tuned * np.sqrt(0.07) - 1), 5e-3)
    h = np.arange(1, 30, 0.002)
    peaks, ratio = 0, 0.0
    for q in np.arange(10, 301, 10) * 1e3:
        z = 1 / np.abs(pcc_admittance(h, Bank(q, 0.07), 0.0, cfg))
        peaks += int(np.sum(h[find_peaks(z)[0]] > 4))
        ratio = max(ratio, (z / np.abs(source_impedance(h, cfg)))[h >= 5].max())
    add("Detuned bank: |Z| peaks above h = 4, 10-300 kVAR", peaks, 0.5)
    add("Detuned bank: worst |Z_PCC|/|Z_s| for h >= 5", ratio, 1.0)
    i = load.phasors(cfg.i1_rms)
    v, v_ref = pcc_with_bank(i, Bank(0.0), 0.0, cfg, o)[0], pcc_voltage(i, o, cfg)
    add("No bank: nodal solution vs Part 1 V_PCC", np.max(np.abs(v - v_ref)) / abs(v_ref[0]), 1e-12)
    n = res["env"]["count"]
    add("|TDD - THD_I| at N = 12, 100 % load [%]", abs(n["tdd_off"][-1] - n["thdi_off"][-1]), 1e-9)
    bad = sum(int(np.sum(~(e[f"tdd_{t}"] < e[f"thdi_{t}"])[e["demand"] < 99.999]))
              for e in res["env"].values() for t in ("off", "on"))
    add("TDD < THD_I below full demand (violations)", bad, 0.5)
    case = res["case"]
    t0 = tco(vary(case, "common", rate=0.0), cfg, load)
    kw, c = t0["kw"], case.common
    plain = c.type_b * N_MAX + case.ahf.capex + c.years * (
        case.ahf.maint * case.ahf.capex + (kw["ahf_conv"] + kw["ahf_path"]) * c.hours * c.tariff)
    add("NPV at zero rate vs undiscounted sum", abs(t0["ahf"]["total"] / plain - 1), 1e-12)
    t = tco(vary(case, "afe", premium=res["tco"]["breakeven"]), cfg, load)
    add("Costs equal at the break-even premium", abs(t["ahf"]["total"] / t["afe"]["total"] - 1), 1e-12)
    return checks


# ==============================================================================
# 6. REPORT
# ==============================================================================


def _title(text):
    return ["", "=" * 78, " " + text, "=" * 78]


def report(res, cfg):
    env, bk, case, t = res["env"], res["bank"], res["case"], res["tco"]
    L = _title("STUDY 1 -- OPERATING ENVELOPE   (I_L = %.0f A, TDD limit 5 %%, THD_V limit 8 %%)" % cfg.i1_rms)
    head = (f"{'chargers':>9} {'power':>6} {'I_1/I_L':>8} | {'THD_I':>6} {'TDD':>6} {'THD_V':>6} {'V_h,max':>7} "
            f"{'T2':>4} | {'THD_I':>6} {'TDD':>6} {'THD_V':>6} {'AHF':>5}")
    for key, title in (("count", "Chargers switched off, the others at full power"),
                       ("taper", "All 12 chargers tapering (b = %.2f)" % TAPER_B),
                       ("few", "%d chargers tapering" % N_FEW)):
        e = env[key]
        L += ["", " " + title, f"{'':>26} | {'AHF off, all in %':^38} | {'AHF on, all in %':^26}", head, "-" * 78]
        idx = range(len(e["n"])) if key == "count" else [int(np.argmin(np.abs(LAMBDAS - x)))
                                                          for x in (1, .75, .5, .35, .25)]
        for j in idx:
            L.append(f"{e['n'][j]:>9} {100*e['lam'][j]:>5.0f}% {e['demand'][j]:>7.1f}% | {e['thdi_off'][j]:>6.2f} "
                     f"{e['tdd_off'][j]:>6.2f} {e['thdv_off'][j]:>6.2f} {e['vh_off'][j]:>7.2f} "
                     f"{'ok' if e['ok_off'][j] else 'FAIL':>4} | {e['thdi_on'][j]:>6.2f} {e['tdd_on'][j]:>6.2f} "
                     f"{e['thdv_on'][j]:>6.2f} {e['ahf'][j]:>5.1f}")
    lo, hi = env["taper_lo"], env["taper_hi"]
    L += ["", " T2 = every IEEE 519-2022 Table 2 criterion up to h = 25 (TDD and individual bands).",
          f" Taper exponent {TAPER_RANGE[0]:.2f}-{TAPER_RANGE[1]:.2f}, 12 chargers at 25 % power: "
          f"THD_I {lo['thdi_off'][-1]:.1f}-{hi['thdi_off'][-1]:.1f} %, TDD {lo['tdd_off'][-1]:.1f}-{hi['tdd_off'][-1]:.1f} %,",
          f" THD_V {lo['thdv_off'][-1]:.2f}-{hi['thdv_off'][-1]:.2f} %, AHF loading {lo['ahf'][-1]:.0f}-{hi['ahf'][-1]:.0f} %."]

    L += _title("STUDY 2 -- CAPACITOR BANK AT THE PCC   (full load)")
    L += [f" Load at the PCC: P = {bk['P']/1e3:.1f} kW, Q = {bk['Q']/1e3:.1f} kVAR lagging.",
          " Bank that resonates on order h:  " + "   ".join(
              f"h={h}: {q_resonant(h, cfg)/1e3:.1f} kVAR" for h in (13, 11, 7, 5)),
          f" A {Q_MARK/1e3:.0f} kVAR plain bank resonates at h = {peak_order(Bank(Q_MARK), P_AUX, cfg, 8, 13):.2f} "
          f"({cfg.f1*peak_order(Bank(Q_MARK), P_AUX, cfg, 8, 13):.0f} Hz); with 7 % detuning the peak moves to "
          f"{cfg.f1*peak_order(Bank(Q_MARK, 0.07), P_AUX, cfg, 3, 3.75):.0f} Hz.", "",
          f"{'':>10} | {'plain bank':^38} | {'7 % detuned bank':^25}",
          f"{'Q_c':>10} | {'THD_V':>7} {'(no aux)':>9} {'I_C/I_C1':>9} {'AHF on':>8}   | {'THD_V':>7} {'I_C/I_C1':>9} {'AHF on':>7}",
          "-" * 78]
    for q in (0, 25e3, 50e3, q_resonant(13, cfg), 80e3, q_resonant(11, cfg), 100e3, 150e3, 200e3, q_resonant(7, cfg), 300e3):
        a, a0, on = at_q(bk, q, 0.0), at_q(bk, q, 0.0, 0.0), at_q(bk, q, 0.0, P_AUX, "on")
        d, don = at_q(bk, q, 0.07), at_q(bk, q, 0.07, P_AUX, "on")
        L.append(f"{q/1e3:>5.1f} kVAR | {a['thdv']:>7.2f} {a0['thdv']:>9.2f} {a['ic']:>9.2f} {on['thdv']:>8.2f}   | "
                 f"{d['thdv']:>7.2f} {d['ic']:>9.3f} {don['thdv']:>7.2f}")
    c = bk["curves"][0.0, P_AUX, "off"]
    d = bk["curves"][0.07, 0.0, "off"]
    pos = bk["q"] > 0
    L += [f" THD_V in %. '(no aux)' = without the {P_AUX/1e3:.0f} kW damping load. IEC 60831-1 limit: I_C <= 1.30 I_N.",
          f" Plain bank within 1.30: {np.sum(c['ic'][pos] <= 1.3)} of {pos.sum()} sizes "
          f"(lowest ratio {c['ic'][pos].min():.2f} at {bk['q'][pos][np.argmin(c['ic'][pos])]/1e3:.0f} kVAR); "
          f"THD_V <= 8 %: {np.sum(c['thdv'][pos] <= 8)} sizes.",
          f" Detuned bank, 1-300 kVAR: highest ratio {d['ic'][pos].max():.3f}, highest THD_V {d['thdv'][pos].max():.2f} %."]

    kw, cm = t["kw"], case.common
    L += _title("STUDY 3 -- TEN-YEAR COST   (indicative benchmarks, NOT vendor quotes)")
    L += [f" {cm.years} years, {100*cm.rate:.0f} % real discount rate, {cm.tariff:.2f} EUR/kWh, {cm.hours:.0f} full-load h/yr.",
          f" AHF {case.ahf.capex/1e3:.0f} kEUR installed, losses {100*case.ahf.loss_frac:.1f} % of rated kVA, maintenance {100*case.ahf.maint:.0f} %/yr.",
          f" AFE +{case.afe.premium:.0f} EUR per charger, efficiency penalty {100*case.afe.eff_penalty:.1f} %, maintenance {100*case.afe.maint:.0f} %/yr of the premium.",
          f" Type B RCDs: {cm.type_b:.0f} EUR per charger in BOTH options (placeholder, cancels out).", "",
          f"{'':<34} {'6-pulse + AHF':>16} {'AFE chargers':>16}", "-" * 78]
    rows = [("Extra converter losses [kW]", kw["ahf_conv"], kw["afe_conv"], ".2f"),
            ("Extra network-path losses [kW]", kw["ahf_path"], kw["afe_path"], ".3f")]
    rows += [(lab, t["ahf"][k], t["afe"][k], ",.0f") for lab, k in (
        ("Type B protection [EUR]", "type_b"), ("Capital cost [EUR]", "capex"), ("Maintenance, NPV [EUR]", "maint"),
        ("Energy losses, NPV [EUR]", "energy"), ("TOTAL, NPV [EUR]", "total"))]
    L += [f"{lab:<34} {a:>16{f}} {b:>16{f}}" for lab, a, b, f in rows]
    L += [f" Harmonic I2R in R_s: {1e3*kw['harm_unfiltered']:.0f} W without filter, {1e3*kw['harm_filtered']:.1f} W with it."
          " No filter pays for itself on losses.", "",
          f" BREAK-EVEN AFE PREMIUM: {t['breakeven']:,.0f} EUR per charger", "",
          f"{'One parameter at a time':<38} {'low':>10} {'high':>10}", "-" * 78]
    for lab, part, name, lo_, hi_ in SENSITIVITY:
        b = [tco(vary(case, part, **{name: x}), cfg, res["load"])["breakeven"] for x in (lo_, hi_)]
        L.append(f"{lab:<38} {b[0]:>10,.0f} {b[1]:>10,.0f}")
    L += ["", " Break-even premium [EUR/charger] against hours and tariff",
          f"{'EUR/kWh':>10} " + "".join(f"{h:>8.0f} h" for h in HOURS)]
    for tr in TARIFFS:
        L.append(f"{tr:>10.2f} " + "".join(f"{res['grid'][tr, h]['breakeven']:>10,.0f}" for h in HOURS))

    L += _title("SELF-VERIFICATION  (numerics only -- not a validation against a real depot)")
    L += [f"  {n:<50} {v:9.2e}  < {lim:.1e}   {'OK' if v < lim else 'FAILED'}" for n, v, lim in res["checks"]]
    return "\n".join(L)


# ==============================================================================
# 7. EXPORTS
# ==============================================================================


def _figdir():
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
    os.makedirs(d, exist_ok=True)
    return os.path.normpath(d)


def _write(name, header, rows):
    path = os.path.join(_figdir(), name)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print(f"[csv]  {path}")


def export_csv(res, cfg, load):
    cols = ["demand", "thdi_off", "tdd_off", "thdv_off", "vh_off", "thdi_on", "tdd_on", "thdv_on", "ahf"]
    rows = []
    for key, b in (("count", TAPER_B), ("taper", TAPER_B), ("few", TAPER_B),
                   ("taper_lo", TAPER_RANGE[0]), ("taper_hi", TAPER_RANGE[1])):
        e = res["env"][key]
        rows += [[key.split("_")[0], b, e["n"][j], f"{e['lam'][j]:.2f}"] + [f"{e[c][j]:.4f}" for c in cols]
                 + [int(e["ok_off"][j]), int(e["ok_on"][j])] for j in range(len(e["n"]))]
    _write("depot_load_sweep.csv",
           ["regime", "taper_exponent", "chargers", "power_pu", "I1_over_IL_pct", "THD_I_off_pct", "TDD_off_pct",
            "THD_V_off_pct", "Vh_max_off_pct", "THD_I_on_pct", "TDD_on_pct", "THD_V_on_pct", "AHF_loading_pct",
            "table2_ok_off", "table2_ok_on"], rows)

    q, cv, rows = res["bank"]["q"], res["bank"]["curves"], []
    for p in (0.0, 0.07):
        for aux in (P_AUX, 0.0):
            off, on = cv[p, aux, "off"], cv[p, aux, "on"]
            rows += [[f"{100*p:.0f}", f"{aux/1e3:.0f}", f"{q[j]/1e3:.3f}"] + [f"{x[j]:.4f}" for x in (
                off["thdv"], off["vh"], off["ic"], on["thdv"], on["ic"])] for j in range(len(q))]
    _write("pfc_resonance_sweep.csv",
           ["detuning_pct", "P_aux_kW", "Q_c_kVAR", "THD_V_off_pct", "Vh_max_off_pct", "IC_rms_over_IC1_off",
            "THD_V_on_pct", "IC_rms_over_IC1_on"], rows)

    case = res["case"]
    cases = [("nominal", case)]
    cases += [(f"{part}.{name}={x:g}", vary(case, part, **{name: x}))
              for _, part, name, lo, hi in SENSITIVITY for x in (lo, hi)]
    cases += [(f"afe.premium={x:g}", vary(case, "afe", premium=x)) for x in (2000.0, 4500.0)]
    cases += [("grid", vary(case, "common", hours=float(h), tariff=tr)) for tr in TARIFFS for h in HOURS]
    rows = []
    for name, c in cases:
        t = tco(c, cfg, load)
        rows.append([name, f"{c.common.hours:.0f}", f"{c.common.tariff:.2f}", f"{c.common.rate:.2f}",
                     f"{c.ahf.capex:.0f}", f"{c.afe.premium:.0f}"]
                    + [f"{t[k][x]:.0f}" for k in ("ahf", "afe") for x in ("type_b", "capex", "maint", "energy", "total")]
                    + [f"{t['breakeven']:.0f}"])
    _write("tco_comparison.csv",
           ["scenario", "full_load_h", "tariff_EUR_kWh", "discount_rate", "ahf_capex_EUR", "afe_premium_EUR_per_unit"]
           + [f"{k}_{x}_EUR" for k in ("AHF", "AFE") for x in ("type_b", "capex", "maint_npv", "energy_npv", "total_npv")]
           + ["breakeven_premium_EUR_per_unit"], rows)


def make_figures(res, cfg, load):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outdir = _figdir()
    red, blue, green, orange = "#c0392b", "#2980b9", "#27ae60", "#e67e22"
    env, bk, case = res["env"], res["bank"], res["case"]

    def two_panels(height, stacked):
        fig = plt.figure(figsize=(12, height))
        gs = fig.add_gridspec(2, 2)
        left = fig.add_subplot(gs[:, 0])
        if not stacked:
            return fig, left, fig.add_subplot(gs[:, 1])
        top = fig.add_subplot(gs[0, 1])
        return fig, left, top, fig.add_subplot(gs[1, 1], sharex=top)

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, name), dpi=160)
        plt.close(fig)

    # --- Fig 8: operating envelope ------------------------------------------
    fig, a, b, c = two_panels(5.8, True)
    styles = (("count", "-", "o", "2-12 chargers, full power"), ("taper", "--", "", "12 chargers tapering to 25 %"),
              ("few", ":", "", f"{N_FEW} chargers tapering to 25 %"))
    for key, ls, mk, lab in styles:
        e = env[key]
        a.plot(e["demand"], e["thdi_off"], ls, marker=mk, ms=4, lw=1.9, color=red)
        a.plot(e["demand"], e["tdd_off"], ls, marker=mk, ms=4, lw=1.9, color=blue)
        a.plot([], [], ls, marker=mk, ms=4, color="k", label=lab)
        b.plot(e["demand"], e["thdv_off"], ls, marker=mk, ms=3, lw=1.7, color=red)
        b.plot(e["demand"], e["thdv_on"], ls, marker=mk, ms=3, lw=1.7, color=green)
        c.plot(e["demand"], e["ahf"], ls, marker=mk, ms=3, lw=1.7, color=blue)
    lo, hi = env["taper_lo"], env["taper_hi"]
    x = lo["demand"]
    a.fill_between(x, lo["thdi_off"], hi["thdi_off"], color=red, alpha=0.12, lw=0)
    a.fill_between(x, lo["tdd_off"], hi["tdd_off"], color=blue, alpha=0.12, lw=0)
    a.axhline(5, color="k", lw=1.0, ls="-.")
    a.text(99, 5.3, "IEEE 519 TDD limit 5 %", fontsize=8, ha="right", va="bottom")
    f = env["few"]
    a.annotate(f"{N_FEW} chargers at 25 % power:\nTHD_I = {f['thdi_off'][-1]:.0f} %, TDD = {f['tdd_off'][-1]:.1f} %",
               (f["demand"][-1], f["thdi_off"][-1]), xytext=(2, 45), fontsize=9,
               arrowprops=dict(arrowstyle="->", color="grey"))
    a.text(80, 24, "THD_I", color=red, fontsize=11, fontweight="bold")
    a.text(80, 10.5, "TDD", color=blue, fontsize=11, fontweight="bold")
    a.set_xlim(0, 102); a.set_ylim(0, 50)
    a.set_xlabel("I_1 / I_L  [% of maximum demand]"); a.set_ylabel("current distortion, AHF off  [%]")
    a.set_title("THD_I and TDD of the same currents")
    a.legend(loc="upper right", fontsize=8.5)
    b.axhline(8, color="k", lw=1.0, ls="-."); b.text(1, 8.2, "IEEE 519 / EN 50160 limit 8 %", fontsize=8, va="bottom")
    b.text(70, 4.2, "AHF off", color=red, fontsize=10, fontweight="bold")
    b.text(70, 0.9, "AHF on", color=green, fontsize=10, fontweight="bold")
    b.set_xlim(0, 102); b.set_ylim(0, 10); b.set_ylabel("PCC THD_V  [%]"); b.set_title("Voltage distortion and AHF loading")
    c.set_ylim(0, 100); c.set_ylabel(f"AHF loading [% of {cfg.ahf_i_rating:.0f} A]")
    c.set_xlabel("I_1 / I_L  [% of maximum demand]")
    for z in (a, b, c):
        z.grid(alpha=0.3)
    fig.suptitle("Operating envelope -- THD_I climbs during the taper while TDD and THD_V fall", fontweight="bold")
    save(fig, "fig8_load_and_soc_sweep.png")

    # --- Fig 9: resonance ---------------------------------------------------
    fig, a, b, c = two_panels(5.8, True)
    h = np.arange(1, 30.0005, 0.002)
    q11 = q_resonant(11, cfg)
    for bank, col, ls, lab in (
            (Bank(0.0), "grey", "-", "no bank"),
            (Bank(q11), orange, "-", f"{q11/1e3:.1f} kVAR plain: peak on h = 11"),
            (Bank(Q_MARK), red, "-", f"{Q_MARK/1e3:.0f} kVAR plain: peak at "
             f"{cfg.f1*peak_order(Bank(Q_MARK), P_AUX, cfg, 8, 13):.0f} Hz"),
            (Bank(Q_MARK, 0.07), green, "-", f"{Q_MARK/1e3:.0f} kVAR, 7 % detuned: peak at "
             f"{cfg.f1*peak_order(Bank(Q_MARK, 0.07), P_AUX, cfg, 3, 3.75):.0f} Hz")):
        a.plot(h * cfg.f1, 1e3 / np.abs(pcc_admittance(h, bank, P_AUX, cfg)), ls, lw=1.7, color=col, label=lab)
    for o in load.orders[1:]:
        a.axvline(o * cfg.f1, color="grey", ls=":", lw=0.9)
        a.text(o * cfg.f1, 1.25, f"{o}", fontsize=8, color="grey", ha="center", backgroundcolor="white")
    a.set_yscale("log"); a.set_xlim(50, 1500); a.set_ylim(1, 2e4)
    a.set_xlabel("frequency [Hz]   (dotted: characteristic orders)"); a.set_ylabel("|Z_PCC|  [mOhm]  (log)")
    a.set_title("Driving-point impedance at the PCC"); a.legend(loc="upper right", fontsize=8.5)
    q = bk["q"] / 1e3
    pos = q > 0
    for p, col, lab in ((0.0, red, "plain bank"), (0.07, green, "7 % detuned")):
        r = bk["curves"][p, P_AUX, "off"]
        b.plot(q, r["thdv"], lw=1.7, color=col, label=lab)
        c.plot(q[pos], r["ic"][pos], lw=1.7, color=col, label=lab)
    r = bk["curves"][0.0, P_AUX, "on"]
    b.plot(q, r["thdv"], lw=1.2, ls="--", color=red, label="plain bank, AHF on")
    b.axhline(8, color="k", lw=1.0, ls="-."); b.text(299, 8.4, "8 %", fontsize=8, ha="right", va="bottom")
    c.axhline(1.3, color="k", lw=1.0, ls="-.")
    c.text(299, 1.33, "IEC 60831-1: 1.30", fontsize=8, ha="right", va="bottom")
    for o in (13, 11, 7):
        b.text(q_resonant(o, cfg) / 1e3, 118, f"h = {o}", fontsize=8, ha="center", va="bottom", color="grey")
    b.set_yscale("log"); b.set_ylim(1.5, 200); b.set_yticks([2, 5, 10, 20, 50, 100], ["2", "5", "10", "20", "50", "100"])
    c.set_yscale("log"); c.set_ylim(0.9, 10); c.set_yticks([1, 2, 3, 5, 10], ["1", "2", "3", "5", "10"])
    c.minorticks_off(); b.minorticks_off()
    b.set_ylabel("PCC THD_V [%]  (log)"); c.set_ylabel("I_C,rms / I_C,1  (log)")
    b.set_title("Effect of the bank size at full load"); c.set_xlabel("bank size Q_c [kVAR]"); c.set_xlim(0, 300)
    b.legend(loc="lower right", fontsize=8, ncol=3, columnspacing=1.0, handlelength=1.6)
    for z in (a, b, c):
        z.grid(alpha=0.3)
    fig.suptitle("Capacitor bank at the PCC -- parallel resonance and 7 % detuning", fontweight="bold")
    save(fig, "fig9_pfc_resonance.png")

    # --- Fig 10: cost -------------------------------------------------------
    fig, a, b = two_panels(5.4, False)
    t = res["tco"]
    base = np.zeros(2)
    for k, col, lab in (("type_b", "#bdc3c7", "Type B RCDs (same in both)"), ("capex", blue, "capital cost"),
                        ("maint", orange, "maintenance"), ("energy", red, "energy losses")):
        y = np.array([t["ahf"][k], t["afe"][k]]) / 1e3
        a.bar([0, 1], y, 0.5, bottom=base, color=col, label=lab)
        for j in (0, 1):
            a.text(j, base[j] + y[j] / 2, f"{y[j]:.1f}", ha="center", va="center", color="k" if k == "type_b" else "w",
                   fontsize=9)
        base += y
    for j in (0, 1):
        a.text(j, base[j] + 0.8, f"{base[j]:.1f} kEUR", ha="center", fontweight="bold")
    a.set_xticks([0, 1], [f"6-pulse chargers\n+ {cfg.ahf_i_rating:.0f} A AHF",
                          f"{N_MAX} AFE chargers\n(+{case.afe.premium:.0f} EUR each)"])
    a.set_xlim(-0.5, 1.5); a.set_ylim(0, 1.42 * base.max())
    a.set_ylabel("net present cost over 10 years [kEUR]")
    a.set_title(f"Nominal case: {case.common.hours:.0f} h/yr, {case.common.tariff:.2f} EUR/kWh, {100*case.common.rate:.0f} %")
    a.legend(loc="upper center", fontsize=8.5, ncol=2)

    hrs = np.linspace(1500, 4500, 31)
    be = lambda cs: np.array([tco(vary(cs, "common", hours=x), cfg, load)["breakeven"] for x in hrs])
    nom = be(case)
    ymin, ymax = 1500, 4500
    b.fill_between(hrs, nom, ymax, color=blue, alpha=0.10, lw=0)
    b.fill_between(hrs, ymin, nom, color=green, alpha=0.14, lw=0)
    b.fill_between(hrs, be(vary(case, "ahf", capex=22e3)), be(vary(case, "ahf", capex=32e3)), facecolor="none",
                   edgecolor="grey", hatch="///", alpha=0.6, lw=0, label="break-even if the AHF costs 22-32 kEUR")
    for tr, col, ls in ((0.08, orange, "--"), (0.12, "k", "-"), (0.20, red, "--")):
        b.plot(hrs, be(vary(case, "common", tariff=tr)), ls, color=col, lw=1.9, label=f"break-even at {tr:.2f} EUR/kWh")
    b.plot([case.common.hours], [case.afe.premium], "D", color=blue, ms=8, label="nominal case")
    b.text(3000, 3350, "6-pulse + AHF cheaper", fontsize=12, color=blue, ha="center", fontweight="bold")
    b.text(3000, 1680, "AFE cheaper", fontsize=12, color="#1e8449", ha="center", fontweight="bold")
    b.set_xlim(1500, 4500); b.set_ylim(ymin, ymax)
    b.set_xlabel("equivalent full-load hours per year"); b.set_ylabel("AFE price premium [EUR per charger]")
    b.set_title("Break-even map"); b.legend(loc="upper right", fontsize=8)
    a.grid(alpha=0.3, axis="y"); b.grid(alpha=0.3)
    a.set_axisbelow(True)
    fig.suptitle("6-pulse + AHF against active front end -- indicative costs, not quotes", fontweight="bold")
    save(fig, "fig10_tco_ahf_vs_afe.png")
    print(f"[plots] 3 figures written to {outdir}")


def run(make_plots=False, make_csv=False):
    cfg, load, case = SystemConfig(), LoadSpectrum(), TcoCase()
    res = {"load": load, "case": case, "env": study_envelope(cfg, load), "bank": study_bank(cfg, load),
           "tco": tco(case, cfg, load),
           "grid": {(tr, h): tco(vary(case, "common", hours=float(h), tariff=tr), cfg, load)
                    for tr in TARIFFS for h in HOURS}}
    res["checks"] = self_checks(res, cfg, load)
    res["ok"] = all(v < lim for _, v, lim in res["checks"])
    print(report(res, cfg))
    if make_csv:
        export_csv(res, cfg, load)
    if make_plots:
        make_figures(res, cfg, load)
    return res


def main():
    p = argparse.ArgumentParser(description="Depot operating envelope, PFC resonance and 10-year cost")
    p.add_argument("--plots", action="store_true", help="render PNG figures (fig8..fig10)")
    p.add_argument("--csv", action="store_true", help="export the three result tables to CSV")
    a = p.parse_args()
    if not run(make_plots=a.plots, make_csv=a.csv)["ok"]:
        raise SystemExit("self-verification FAILED")


if __name__ == "__main__":
    main()
