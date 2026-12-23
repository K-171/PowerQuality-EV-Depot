#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
 AHF / THD SIMULATION -- 3-PHASE EV FAST-CHARGING DEPOT
================================================================================
 Portfolio Q1 -- Power Quality & Harmonics in High-Power Non-Linear Loads
 Author : Iliass KAOUACHI -- ENSAM Meknes, Electromechanical & Industrial Digitalization
 Licence: MIT

 WHAT THIS SCRIPT DOES
 ---------------------
 1. Builds the harmonic current spectrum of a 6-pulse-front-end EV depot
    (characteristic orders h = 6k +/- 1 : 5, 7, 11, 13, 17, 19, 23, 25).
 2. Computes THD_I analytically (phasor domain) AND numerically (scipy.fft on a
    synthesized time-domain waveform). The two MUST agree -- this is the built-in
    self-check of the model.
 3. Propagates the harmonic currents through the source impedance
    Z_s(h) = R_s + j*h*w1*L_s to obtain the PCC voltage distortion THD_V,
    superimposed on a pre-existing utility background distortion.
 4. Applies a PHYSICALLY MOTIVATED Active Harmonic Filter model: a SELECTIVE
    multi-resonant (PR / multiple-SRF) harmonic controller, i.e. the controller of
    docs/01 section 6, Step 4. The resonant pole at each order h removes the
    steady-state loop phase lag at that order; what is left is
      - a high-frequency magnitude roll-off             -> gain error  g_h
      - a CAUSAL computation/PWM transport delay        -> phase error theta_h
    Residual harmonic h therefore scales as |1 - g_h * exp(-j*theta_h)|,
    which reproduces the roll-off of AHF performance with harmonic order
    (5th cancelled well, 13th and above much less so).
 5. Reports THD_I / THD_V and the individual harmonics against the project target,
    IEEE 519-2022 (Tables 1 and 2) and EN 50160.

 MEASUREMENT WINDOW
 ------------------
 Sampling follows IEC 61000-4-7: a 10-cycle (200 ms) rectangular window at 50 Hz,
 giving exactly 5 Hz frequency bins and ZERO spectral leakage for the harmonics
 of interest. No windowing function is required or desirable here.

 USAGE
 -----
    python ahf_thd_simulation.py                # console report only
    python ahf_thd_simulation.py --plots        # + PNG figures into ../figures
    python ahf_thd_simulation.py --csv          # + spectrum export to CSV
    python ahf_thd_simulation.py --ascii        # + text waveforms used in docs/03
================================================================================
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from dataclasses import dataclass, field

import numpy as np
from scipy.fft import rfft, rfftfreq

# ==============================================================================
# 1. SYSTEM DEFINITION
# ==============================================================================


@dataclass
class SystemConfig:
    """Single-line-equivalent (one phase) model of the depot LV busbar."""

    # ---- Fundamental -----------------------------------------------------
    f1: float = 50.0                 # Hz   -- fundamental frequency
    u_ll: float = 400.0              # V    -- nominal line-to-line voltage
    i1_rms: float = 850.0            # A    -- fundamental phase current (~589 kVA)

    # ---- Source impedance seen from the PCC (transformer + LV feeder) -----
    # MV grid + 1000 kVA / 6 % transformer + ~30 m LV feeder. The transformer alone is
    # only ~9.6 mOhm (~30.5 uH); the MV grid and the feeder make up the remainder.
    r_s: float = 2.0e-3              # ohm  -- equivalent series resistance
    l_s: float = 45.0e-6             # H    -- equivalent series inductance

    # ---- Acquisition (IEC 61000-4-7) -------------------------------------
    n_cycles: int = 10               # 200 ms window at 50 Hz -> 5 Hz bins
    samples_per_cycle: int = 512     # fs = 25.6 kHz

    # ---- AHF non-idealities ----------------------------------------------
    f_bw: float = 2000.0             # Hz   -- closed-loop current-control bandwidth
    t_delay: float = 60.0e-6         # s    -- residual uncompensated transport delay
    ahf_i_rating: float = 200.0      # A    -- AHF rms current rating (sizing check)

    # ---- Compliance targets ----------------------------------------------
    target_thdv: float = 3.0         # %    -- project target at the PCC
    limit_thdv_ieee: float = 8.0     # %    -- IEEE 519-2022 Table 1, V <= 1.0 kV
    limit_vh_ieee: float = 5.0       # %    -- idem, any individual voltage harmonic
    limit_thdv_en50160: float = 8.0  # %    -- EN 50160, LV (95 % of the 10-min mean
                                     #         rms values over one week)

    @property
    def w1(self) -> float:
        return 2.0 * np.pi * self.f1

    @property
    def v1_phase(self) -> float:
        """Nominal phase-to-neutral rms voltage."""
        return self.u_ll / np.sqrt(3.0)

    @property
    def fs(self) -> float:
        return self.f1 * self.samples_per_cycle

    @property
    def n_samples(self) -> int:
        return self.n_cycles * self.samples_per_cycle


# IEEE 519-2022 Table 2 (120 V - 69 kV), odd orders, in % of I_L.
# (upper bound of I_sc/I_L, [h<11, 11<=h<17, 17<=h<23, 23<=h<35, 35<=h<=50], TDD)
IEEE519_TABLE2 = [
    (20.0, [4.0, 2.0, 1.5, 0.6, 0.3], 5.0),
    (50.0, [7.0, 3.5, 2.5, 1.0, 0.5], 8.0),
    (100.0, [10.0, 4.5, 4.0, 1.5, 0.7], 12.0),
    (1000.0, [12.0, 5.5, 5.0, 2.0, 1.0], 15.0),
    (np.inf, [15.0, 7.0, 6.0, 2.5, 1.4], 20.0),
]
IEEE519_BANDS = [(2, 11), (11, 17), (17, 23), (23, 35), (35, 51)]     # lo <= h < hi

# EN 50160 individual LV voltage harmonics, % of the fundamental.
EN50160_VH = {5: 6.0, 7: 5.0, 11: 3.5, 13: 3.0, 17: 2.0, 19: 1.5, 23: 1.5, 25: 1.5}


# ------------------------------------------------------------------------------
# Load harmonic signature.
#   Magnitudes are expressed as a fraction of the fundamental and are
#   representative of a 3-phase AC/DC fast charger fitted with a 3 % line
#   reactor (i.e. NOT an ideal 1/h square wave -- the DC link and the reactor
#   attenuate the high orders).
#   Phases follow the classic 120 deg-conduction expansion
#       i(t) ~ cos(wt) - (1/5)cos(5wt) + (1/7)cos(7wt) - (1/11)cos(11wt) + ...
#   i.e. orders 6k-1 enter with 180 deg, orders 6k+1 with 0 deg.
#   Commutation overlap in the line reactor delays the whole current block. A delay
#   in TIME is a phase lag of h*phi at order h, hence phase(h) = base(h) - h*phi.
#   phi = 12 deg behind E_1 puts I_1 about 9 deg behind V_PCC,1, i.e. a displacement
#   power factor of ~0.987 lagging at the PCC, as expected of a diode front end.
# ------------------------------------------------------------------------------
DISPLACEMENT_LAG_DEG = 12.0   # deg -- lag of I_1 behind the source EMF E_1


@dataclass
class LoadSpectrum:
    """Harmonic signature of the aggregated non-linear load."""

    orders: np.ndarray = field(
        default_factory=lambda: np.array([1, 5, 7, 11, 13, 17, 19, 23, 25])
    )
    ratios: np.ndarray = field(  # |I_h| / |I_1|
        default_factory=lambda: np.array(
            [1.000, 0.1550, 0.0890, 0.0450, 0.0320, 0.0190, 0.0140, 0.0090, 0.0070]
        )
    )

    def phases_rad(self) -> np.ndarray:
        """Phase angles of the current harmonics, referred to E_1 (I_1 lags)."""
        base = np.where(self.orders % 6 == 5, np.pi, 0.0)        # 6k-1 -> 180 deg
        base = np.where(self.orders % 6 == 1, 0.0, base)         # 6k+1 ->   0 deg
        base[self.orders == 1] = 0.0                             # reference
        lag = np.deg2rad(DISPLACEMENT_LAG_DEG) * self.orders
        return base - lag

    def phasors(self, i1_rms: float) -> np.ndarray:
        """Complex rms phasors of the load current, indexed like `orders`."""
        return i1_rms * self.ratios * np.exp(1j * self.phases_rad())


# ------------------------------------------------------------------------------
# Pre-existing (background) voltage distortion imported from the utility MV grid.
# Ignoring it flatters the result: a real AHF cannot cancel what it does not
# cause. Values below are typical of a semi-urban MV feeder.
# ------------------------------------------------------------------------------
BACKGROUND_V_RATIOS = {5: 0.0150, 7: 0.0100, 11: 0.0050, 13: 0.0040, 17: 0.0020, 19: 0.0015}
BACKGROUND_V_PHASES_DEG = {5: 35.0, 7: -120.0, 11: 80.0, 13: -60.0, 17: 10.0, 19: 150.0}


# ==============================================================================
# 2. CORE ELECTRICAL FUNCTIONS
# ==============================================================================


def source_impedance(orders: np.ndarray, cfg: SystemConfig) -> np.ndarray:
    """Z_s(h) = R_s + j*h*w1*L_s  [ohm]."""
    return cfg.r_s + 1j * orders * cfg.w1 * cfg.l_s


def thd_fundamental(phasors: np.ndarray, orders: np.ndarray) -> float:
    """
    THD referred to the FUNDAMENTAL (IEEE 519 / most instruments), in %:

        THD_F = sqrt( sum_{h>=2} X_h^2 ) / X_1 * 100
    """
    h1 = np.abs(phasors[orders == 1][0])
    harm = np.abs(phasors[orders != 1])
    return 100.0 * np.sqrt(np.sum(harm ** 2)) / h1


def thd_rms(phasors: np.ndarray, orders: np.ndarray) -> float:
    """
    THD referred to the TOTAL RMS (IEC 'distortion factor'), in %:

        THD_R = sqrt( sum_{h>=2} X_h^2 ) / X_rms * 100
              = THD_F / sqrt(1 + THD_F^2)

    Always smaller than THD_F; asymptotically equal for low distortion.
    """
    thd_f = thd_fundamental(phasors, orders) / 100.0
    return 100.0 * thd_f / np.sqrt(1.0 + thd_f ** 2)


def total_rms(phasors: np.ndarray) -> float:
    """Parseval: X_rms = sqrt( sum_h X_h^2 )."""
    return float(np.sqrt(np.sum(np.abs(phasors) ** 2)))


def crest_factor(waveform: np.ndarray) -> float:
    return float(np.max(np.abs(waveform)) / np.sqrt(np.mean(waveform ** 2)))


def synthesize(
    phasors: np.ndarray, orders: np.ndarray, t: np.ndarray, w1: float
) -> np.ndarray:
    """
    Reconstruct the instantaneous waveform from rms phasors.

        x(t) = sum_h sqrt(2) * |X_h| * cos(h*w1*t + arg(X_h))

    The sqrt(2) converts rms magnitudes to peak amplitudes.
    """
    out = np.zeros_like(t)
    for h, ph in zip(orders, phasors):
        out += np.sqrt(2.0) * np.abs(ph) * np.cos(h * w1 * t + np.angle(ph))
    return out


# ==============================================================================
# 3. SPECTRAL ANALYSIS (scipy.fft)
# ==============================================================================


def fft_spectrum(x: np.ndarray, cfg: SystemConfig):
    """
    Single-sided rms amplitude spectrum of `x`.

    With an integer number of fundamental cycles in the window the harmonics
    fall exactly on FFT bins, so a rectangular window is exact and no
    coherent-gain correction beyond the 2/N scaling is needed.

        X_rms(k) = |FFT(k)| * 2 / N / sqrt(2)      for 0 < k < N/2
        X_rms(k) = |FFT(k)| / N                    for k = 0 and k = N/2

    The DC and Nyquist bins have no conjugate twin (no factor 2), and a component
    alternating +/-A at Nyquist has rms value A (no sqrt(2)).
    """
    n = len(x)
    spec = rfft(x)
    freqs = rfftfreq(n, d=1.0 / cfg.fs)
    mag_rms = np.abs(spec) * 2.0 / n / np.sqrt(2.0)
    mag_rms[0] = np.abs(spec[0]) / n            # DC bin: no factor 2, no sqrt(2)
    if n % 2 == 0:
        mag_rms[-1] = np.abs(spec[-1]) / n
    return freqs, mag_rms


def thd_from_fft(x: np.ndarray, cfg: SystemConfig, h_max: int = 50) -> tuple[float, float]:
    """THD_F [%] and fundamental rms [A or V] measured directly from the FFT."""
    freqs, mag = fft_spectrum(x, cfg)
    df = freqs[1] - freqs[0]
    def bin_of(h: int) -> int:
        return int(round(h * cfg.f1 / df))
    fund = mag[bin_of(1)]
    harm_sq = sum(mag[bin_of(h)] ** 2 for h in range(2, h_max + 1) if bin_of(h) < len(mag))
    return 100.0 * np.sqrt(harm_sq) / fund, float(fund)


# ==============================================================================
# 4. ACTIVE HARMONIC FILTER MODEL
# ==============================================================================


def ahf_response(orders: np.ndarray, cfg: SystemConfig):
    """
    Per-harmonic complex tracking coefficient of a SELECTIVE harmonic controller.

        g_h     = 1 / sqrt(1 + (h*f1 / f_bw)^2)     high-frequency magnitude roll-off
        theta_h = h * w1 * t_delay                  causal transport delay

    The modelled controller is the multi-resonant PR (equivalently multiple-SRF)
    regulator of docs/01 section 6, Step 4. A resonant pole at h*w1 gives the loop a
    very high gain at exactly that order, so the steady-state phase lag of the loop
    is removed there. What survives is the transport delay i(t - T_d), a factor
    exp(-j*h*w1*T_d), and a magnitude roll-off g_h.

    This is NOT a broadband first-order loop. 1/(1 + j*h*f1/f_bw) has the same
    magnitude g_h but also a phase lag atan(h*f1/f_bw), i.e. ~1/(2*pi*f_bw) = 80 us
    of low-frequency group delay at f_bw = 2 kHz -- more than the 60 us transport
    delay itself. Without resonant compensation the bandwidth would dominate.

    The AHF injects  I_inj,h = -g_h * exp(-j*theta_h) * I_load,h,
    so the residual current left flowing to the grid is

        I_grid,h = I_load,h * (1 - g_h * exp(-j*theta_h))

    and the attenuation actually achieved is |1 - g_h * exp(-j*theta_h)|.
    This DEGRADES with h even for g_h = 1, purely because of the delay.
    """
    g = 1.0 / np.sqrt(1.0 + (orders * cfg.f1 / cfg.f_bw) ** 2)
    theta = orders * cfg.w1 * cfg.t_delay
    k = g * np.exp(-1j * theta)
    k[orders == 1] = 0.0          # an AHF must NOT touch the fundamental
    return k


def apply_ahf(i_load: np.ndarray, orders: np.ndarray, cfg: SystemConfig):
    """Return (i_injected, i_grid) phasors."""
    k = ahf_response(orders, cfg)
    i_inj = -k * i_load
    i_grid = i_load + i_inj
    return i_inj, i_grid


# ==============================================================================
# 5. PCC VOLTAGE
# ==============================================================================


def background_emf(
    orders: np.ndarray, cfg: SystemConfig, clean: bool = False
) -> np.ndarray:
    """
    Utility-side EMF phasors, including pre-existing background distortion.
    With clean=True the supply is an ideal sinusoid (E_h = 0 for h >= 2).
    """
    e = np.zeros(len(orders), dtype=complex)
    for i, h in enumerate(orders):
        if h == 1:
            e[i] = cfg.v1_phase
        elif h in BACKGROUND_V_RATIOS and not clean:
            e[i] = (
                cfg.v1_phase
                * BACKGROUND_V_RATIOS[h]
                * np.exp(1j * np.deg2rad(BACKGROUND_V_PHASES_DEG[h]))
            )
    return e


def pcc_voltage(
    i_grid: np.ndarray, orders: np.ndarray, cfg: SystemConfig, clean: bool = False
) -> np.ndarray:
    """
    V_pcc,h = E_h - Z_s(h) * I_grid,h

    This is the whole point of harmonic mitigation: the CURRENT is the symptom,
    the VOLTAGE at the PCC is what actually damages the other users on the bus.
    """
    return background_emf(orders, cfg, clean) - source_impedance(orders, cfg) * i_grid


def short_circuit_ratio(cfg: SystemConfig) -> float:
    """R_sce = I_sc / I_1, with I_sc = V_1 / |Z_s(1)|."""
    z1 = np.abs(cfg.r_s + 1j * cfg.w1 * cfg.l_s)
    return cfg.v1_phase / z1 / cfg.i1_rms


def load_factor_kv(phasors: np.ndarray, orders: np.ndarray) -> float:
    """
    K_v = sqrt( sum_{h>=2} h^2 (I_h/I_1)^2 ), so that THD_V ~ K_v / R_sce.
    Named K_v to keep it distinct from the IEEE C57.110 transformer K-factor.
    """
    m = orders != 1
    return float(np.sqrt(np.sum((orders[m] * np.abs(phasors[m])) ** 2))
                 / np.abs(phasors[orders == 1][0]))


# ==============================================================================
# 6. REPORTING
# ==============================================================================


def _rule(char: str = "-", n: int = 78) -> str:
    return char * n


def spectrum_table(orders, i_load, i_grid, v_unmit, v_mit, cfg) -> str:
    lines = [
        _rule("="),
        " HARMONIC SPECTRUM AT THE PCC",
        _rule("="),
        f"{'h':>3} {'f [Hz]':>7} {'I_load [A]':>11} {'%I1':>7} "
        f"{'I_grid [A]':>11} {'%I1':>7} {'Atten.':>8} {'V_unmit %':>10} {'V_mit %':>9}",
        _rule(),
    ]
    v1 = np.abs(v_unmit[orders == 1][0])
    v1_mit = np.abs(v_mit[orders == 1][0])
    i1 = np.abs(i_load[orders == 1][0])
    for i, h in enumerate(orders):
        if h == 1:
            continue
        att = np.abs(i_grid[i]) / np.abs(i_load[i]) if np.abs(i_load[i]) > 0 else 1.0
        lines.append(
            f"{h:>3} {h * cfg.f1:>7.0f} {np.abs(i_load[i]):>11.2f} "
            f"{100 * np.abs(i_load[i]) / i1:>7.2f} {np.abs(i_grid[i]):>11.2f} "
            f"{100 * np.abs(i_grid[i]) / i1:>7.2f} {20 * np.log10(att):>7.1f}dB "
            f"{100 * np.abs(v_unmit[i]) / v1:>10.2f} {100 * np.abs(v_mit[i]) / v1_mit:>9.2f}"
        )
    return "\n".join(lines)


def verdict(value: float, limit: float) -> str:
    return "PASS" if value <= limit else "FAIL"


def individual_pct(x: np.ndarray, orders: np.ndarray) -> dict:
    """{h: 100*|X_h|/|X_1|} for h >= 2 (current or voltage)."""
    x1 = np.abs(x[orders == 1][0])
    return {int(h): 100.0 * np.abs(xh) / x1 for h, xh in zip(orders, x) if h != 1}


def current_limit_checks(i: np.ndarray, orders: np.ndarray, rsce: float) -> list:
    """
    IEEE 519-2022 Table 2 as [(label, worst value %, limit %)].
    I_L is taken equal to I_1 at rated depot load, so TDD = THD_I here.
    """
    _, limits, tdd = next(row for row in IEEE519_TABLE2 if rsce < row[0])
    pct = individual_pct(i, orders)
    checks = [("TDD", thd_fundamental(i, orders), tdd)]
    for (lo, hi), lim in zip(IEEE519_BANDS, limits):
        band = [x for h, x in pct.items() if lo <= h < hi]
        if band:
            checks.append((f"h < {hi}" if lo == 2 else f"{lo} <= h < {hi}", max(band), lim))
    return checks


# ==============================================================================
# 7. MAIN
# ==============================================================================


def run(cfg: SystemConfig, load: LoadSpectrum, make_plots=False, make_csv=False):
    orders = load.orders

    # -- 7.1 Unmitigated ----------------------------------------------------
    i_load = load.phasors(cfg.i1_rms)
    v_unmit = pcc_voltage(i_load, orders, cfg)

    thdi_unmit = thd_fundamental(i_load, orders)
    thdv_unmit = thd_fundamental(v_unmit, orders)

    # A passive diode front end can only draw LAGGING fundamental current.
    phi1 = np.angle(v_unmit[orders == 1][0] / i_load[orders == 1][0])   # > 0: I_1 lags
    assert phi1 > 0, "unphysical operating point: I_1 leads V_PCC,1"
    dpf = float(np.cos(phi1))

    # -- 7.2 Mitigated ------------------------------------------------------
    i_inj, i_grid = apply_ahf(i_load, orders, cfg)
    v_mit = pcc_voltage(i_grid, orders, cfg)

    thdi_mit = thd_fundamental(i_grid, orders)
    thdv_mit = thd_fundamental(v_mit, orders)

    # Self-generated distortion: same currents, ideal sinusoidal supply. THD_V is
    # normalised to |V_PCC,1| throughout; the floor is the open-circuit (no-load) value.
    thdv_self_unmit = thd_fundamental(pcc_voltage(i_load, orders, cfg, clean=True), orders)
    thdv_self_mit = thd_fundamental(pcc_voltage(i_grid, orders, cfg, clean=True), orders)
    thdv_floor = thd_fundamental(background_emf(orders, cfg), orders)

    k_v = load_factor_kv(i_load, orders)
    rsce = short_circuit_ratio(cfg)
    thdv_closed = 100.0 * k_v / rsce

    # -- 7.3 Time domain + FFT cross-check ---------------------------------
    t = np.arange(cfg.n_samples) / cfg.fs
    wf = {
        "i_load": synthesize(i_load, orders, t, cfg.w1),
        "i_grid": synthesize(i_grid, orders, t, cfg.w1),
        "i_ahf": synthesize(i_inj, orders, t, cfg.w1),
        "v_unmit": synthesize(v_unmit, orders, t, cfg.w1),
        "v_mit": synthesize(v_mit, orders, t, cfg.w1),
    }
    fft_thdi_unmit, fft_i1 = thd_from_fft(wf["i_load"], cfg)
    fft_thdi_mit, _ = thd_from_fft(wf["i_grid"], cfg)
    fft_thdv_unmit, fft_v1 = thd_from_fft(wf["v_unmit"], cfg)
    fft_thdv_mit, _ = thd_from_fft(wf["v_mit"], cfg)

    # -- 7.4 Console report -------------------------------------------------
    out = []
    A = out.append
    A(_rule("="))
    A(" 3-PHASE EV FAST-CHARGING DEPOT -- HARMONIC STUDY")
    A(_rule("="))
    A(f" Nominal voltage        : {cfg.u_ll:.0f} V L-L  ({cfg.v1_phase:.1f} V L-N)")
    A(f" Fundamental current    : {cfg.i1_rms:.0f} A  (~{np.sqrt(3)*cfg.u_ll*cfg.i1_rms/1e3:.0f} kVA)")
    A(f" Source impedance       : R = {cfg.r_s*1e3:.2f} mOhm, L = {cfg.l_s*1e6:.1f} uH "
      f"(|Z1| = {np.abs(cfg.r_s + 1j*cfg.w1*cfg.l_s)*1e3:.2f} mOhm)")
    A(f" Short-circuit power    : {3*cfg.v1_phase**2/np.abs(cfg.r_s + 1j*cfg.w1*cfg.l_s)/1e6:.2f} MVA "
      f"(Rsce = Isc/I1 = {rsce:.2f}, Isc = {rsce*cfg.i1_rms:.0f} A)")
    A(f" Acquisition window     : {cfg.n_cycles} cycles / {1000*cfg.n_cycles/cfg.f1:.0f} ms, "
      f"fs = {cfg.fs/1000:.1f} kHz, df = {cfg.f1/cfg.n_cycles:.1f} Hz  [IEC 61000-4-7]")
    A(f" AHF                    : bandwidth {cfg.f_bw/1000:.1f} kHz, "
      f"residual delay {cfg.t_delay*1e6:.0f} us  [selective multi-resonant PR/SRF]")
    A(f" Displacement           : I1 at {np.degrees(np.angle(i_load[orders == 1][0])):.2f} deg, "
      f"V_PCC,1 at {np.degrees(np.angle(v_unmit[orders == 1][0])):.2f} deg (ref. E1)")
    A(f"                          -> cos(phi1) = {dpf:.4f} lagging at the PCC")
    A("")
    A(spectrum_table(orders, i_load, i_grid, v_unmit, v_mit, cfg))
    A("")
    A(_rule("="))
    A(" DISTORTION METRICS")
    A(_rule("="))
    A(f"{'Quantity':<34}{'Unmitigated':>14}{'Mitigated':>13}{'Reduction':>12}")
    A(_rule())
    A(f"{'THD_I  (ref. fundamental)  [%]':<34}{thdi_unmit:>14.2f}{thdi_mit:>13.2f}"
      f"{100*(1-thdi_mit/thdi_unmit):>11.1f}%")
    A(f"{'THD_I  (ref. total rms)    [%]':<34}"
      f"{thd_rms(i_load, orders):>14.2f}{thd_rms(i_grid, orders):>13.2f}"
      f"{100*(1-thd_rms(i_grid,orders)/thd_rms(i_load,orders)):>11.1f}%")
    A(f"{'THD_V @ PCC (ref. fund.)   [%]':<34}{thdv_unmit:>14.2f}{thdv_mit:>13.2f}"
      f"{100*(1-thdv_mit/thdv_unmit):>11.1f}%")
    A(f"{'RMS current                [A]':<34}"
      f"{total_rms(i_load):>14.1f}{total_rms(i_grid):>13.1f}"
      f"{100*(1-total_rms(i_grid)/total_rms(i_load)):>11.1f}%")
    A(f"{'Crest factor               [-]':<34}"
      f"{crest_factor(wf['i_load']):>14.3f}{crest_factor(wf['i_grid']):>13.3f}")
    A(f"{'Peak current               [A]':<34}"
      f"{np.max(np.abs(wf['i_load'])):>14.0f}{np.max(np.abs(wf['i_grid'])):>13.0f}")
    mu_u, mu_m = (1.0 / np.sqrt(1.0 + (x / 100.0) ** 2) for x in (thdi_unmit, thdi_mit))
    A(f"{'Distortion factor mu       [-]':<34}{mu_u:>14.4f}{mu_m:>13.4f}")
    A(f"{'Power factor mu*cos(phi1)  [-]':<34}{mu_u*dpf:>14.3f}{mu_m*dpf:>13.3f}")
    A("")
    A(_rule("="))
    A(" THD_V BREAKDOWN  (all values computed directly, in % of the fundamental)")
    A(_rule("="))
    A(f"{'':<34}{'Unmitigated':>14}{'Mitigated':>13}")
    A(f"{'Actual supply (with background)':<34}{thdv_unmit:>14.2f}{thdv_mit:>13.2f}")
    A(f"{'Clean supply  (self-generated)':<34}{thdv_self_unmit:>14.2f}{thdv_self_mit:>13.2f}")
    A(f"{'Background alone (no depot load)':<34}{thdv_floor:>14.2f}{thdv_floor:>13.2f}")
    A("  Background and self-generated harmonics add as PHASORS at each order, so")
    A("  THD_total != sqrt(THD_bg^2 + THD_self^2): never subtract them in quadrature.")
    A("")
    A(f"  Closed form K_v/Rsce   : K_v = {k_v:.4f}, Rsce = {rsce:.2f}  ->  {thdv_closed:.2f} %")
    A(f"  Exact, clean supply    : {thdv_self_unmit:.2f} %   (closed-form error "
      f"{100*(thdv_closed/thdv_self_unmit-1):+.1f} %)")
    A("")
    A(_rule("="))
    A(" NUMERICAL / FFT PIPELINE VERIFICATION  (analytic phasor  vs  scipy.fft)")
    A(_rule("="))
    for name, ana, num in [
        ("THD_I unmitigated [%]", thdi_unmit, fft_thdi_unmit),
        ("THD_I mitigated   [%]", thdi_mit, fft_thdi_mit),
        ("THD_V unmitigated [%]", thdv_unmit, fft_thdv_unmit),
        ("THD_V mitigated   [%]", thdv_mit, fft_thdv_mit),
    ]:
        A(f"  {name:<24} analytic = {ana:8.4f}   FFT = {num:8.4f}   "
          f"delta = {abs(ana-num):.2e}   {'OK' if abs(ana-num) < 1e-6 else 'MISMATCH'}")
    A(f"  {'Fundamental I1 [A]':<24} analytic = {cfg.i1_rms:8.4f}   FFT = {fft_i1:8.4f}")
    A(f"  {'Fundamental V1 [V]':<24} analytic = {np.abs(v_unmit[0]):8.4f}   FFT = {fft_v1:8.4f}")
    A("")
    A(_rule("="))
    A(" COMPLIANCE")
    A(_rule("="))
    i_ahf_rms = total_rms(i_inj)
    def line(label, before, after, limit):
        A(f"  {label:<34} <= {limit:4.1f} %   {before:6.2f} [{verdict(before, limit)}]"
          f"   {after:6.2f} [{verdict(after, limit)}]")

    vh_u, vh_m = individual_pct(v_unmit, orders), individual_pct(v_mit, orders)
    A(f"  {'Criterion':<34} {'Limit':<11}{'AHF off [%]':>13}{'AHF on [%]':>16}")
    A(_rule())
    line("Project target THD_V", thdv_unmit, thdv_mit, cfg.target_thdv)
    A("")
    A("  IEEE Std 519-2022 Table 1 (V <= 1.0 kV)")
    line("THD_V", thdv_unmit, thdv_mit, cfg.limit_thdv_ieee)
    line("largest individual V_h", max(vh_u.values()), max(vh_m.values()), cfg.limit_vh_ieee)
    A("")
    checks_u = current_limit_checks(i_load, orders, rsce)
    checks_m = current_limit_checks(i_grid, orders, rsce)
    A(f"  IEEE Std 519-2022 Table 2 (Isc/IL = {rsce:.1f}; IL = I1 at rated load, so TDD = THD_I)")
    for (label, x_u, lim), (_, x_m, _) in zip(checks_u, checks_m):
        line(label, x_u, x_m, lim)
    A("")
    A("  EN 50160, LV (applies to 95 % of the 10-min mean rms values over one week;")
    A("  a steady-state operating point is compared here with the same limits)")
    line("THD_V", thdv_unmit, thdv_mit, cfg.limit_thdv_en50160)
    for h, lim in EN50160_VH.items():
        if h in vh_u:
            line(f"V{h}", vh_u[h], vh_m[h], lim)
    A("")
    A(f"  AHF injected current   : {i_ahf_rms:.1f} A rms  "
      f"(peak {np.max(np.abs(wf['i_ahf'])):.1f} A)")
    A(f"  AHF unit rating        : {cfg.ahf_i_rating:.0f} A rms  "
      f"-> loading {100*i_ahf_rms/cfg.ahf_i_rating:.1f} %   "
      f"[{'OK' if i_ahf_rms <= cfg.ahf_i_rating else 'UNDERSIZED'}]")
    A(_rule("="))
    report = "\n".join(out)
    print(report)

    results = dict(
        orders=orders, i_load=i_load, i_inj=i_inj, i_grid=i_grid,
        v_unmit=v_unmit, v_mit=v_mit, t=t, wf=wf, report=report,
        thdi_unmit=thdi_unmit, thdi_mit=thdi_mit,
        thdv_unmit=thdv_unmit, thdv_mit=thdv_mit,
        thdv_self_unmit=thdv_self_unmit, thdv_self_mit=thdv_self_mit,
        thdv_floor=thdv_floor, dpf=dpf, k_v=k_v, rsce=rsce, thdv_closed=thdv_closed,
        i_ahf_rms=i_ahf_rms,
    )

    if make_csv:
        export_csv(results, cfg)
    if make_plots:
        make_figures(results, cfg)
    return results


def export_csv(res, cfg, path=None):
    here = os.path.dirname(os.path.abspath(__file__))
    path = path or os.path.join(here, "..", "figures", "harmonic_spectrum.csv")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fund = res["orders"] == 1
    i1 = np.abs(res["i_load"][fund][0])
    v1_unmit = np.abs(res["v_unmit"][fund][0])
    v1_mit = np.abs(res["v_mit"][fund][0])
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["order", "f_Hz", "I_load_A", "I_load_pct", "I_grid_A",
                    "I_grid_pct", "V_unmit_pct", "V_mit_pct"])
        for i, h in enumerate(res["orders"]):
            w.writerow([h, h * cfg.f1,
                        f"{np.abs(res['i_load'][i]):.4f}",
                        f"{100*np.abs(res['i_load'][i])/i1:.4f}",
                        f"{np.abs(res['i_grid'][i]):.4f}",
                        f"{100*np.abs(res['i_grid'][i])/i1:.4f}",
                        f"{100*np.abs(res['v_unmit'][i])/v1_unmit:.4f}",
                        f"{100*np.abs(res['v_mit'][i])/v1_mit:.4f}"])
    print(f"\n[csv]  spectrum written to {os.path.normpath(path)}")


def make_figures(res, cfg, outdir=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    here = os.path.dirname(os.path.abspath(__file__))
    outdir = outdir or os.path.join(here, "..", "figures")
    os.makedirs(outdir, exist_ok=True)

    t, wf, orders = res["t"], res["wf"], res["orders"]
    ms = t * 1000.0
    two = ms <= 40.0        # show two fundamental cycles

    # --- Fig 1: waveform correction --------------------------------------
    fig, ax = plt.subplots(3, 1, figsize=(10, 8.5), sharex=True)
    ax[0].plot(ms[two], wf["i_load"][two], lw=1.8, color="#c0392b")
    ax[0].set_ylabel("i_load [A]")
    ax[0].set_title(f"Non-linear load current  --  THD_I = {res['thdi_unmit']:.2f} %")
    ax[1].plot(ms[two], wf["i_ahf"][two], lw=1.8, color="#2980b9")
    ax[1].set_ylabel("i_AHF [A]")
    ax[1].set_title("AHF injected current (phase-opposed harmonic image)")
    ax[2].plot(ms[two], wf["i_grid"][two], lw=1.8, color="#27ae60")
    ax[2].set_ylabel("i_grid [A]")
    ax[2].set_xlabel("time [ms]")
    ax[2].set_title(f"Resulting grid current  --  THD_I = {res['thdi_mit']:.2f} %")
    for a in ax:
        a.grid(alpha=0.3); a.axhline(0, color="k", lw=0.6)
    fig.suptitle("Active Harmonic Filter -- time-domain cancellation", fontweight="bold")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig1_waveform_correction.png"), dpi=160)
    plt.close(fig)

    # --- Fig 2: FFT spectra ----------------------------------------------
    f_a, m_a = fft_spectrum(wf["i_load"], cfg)
    f_b, m_b = fft_spectrum(wf["i_grid"], cfg)
    sel = f_a <= 1400
    i1 = cfg.i1_rms
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(f_a[sel], 100 * m_a[sel] / i1, lw=1.4, color="#c0392b", label=f"load (THD_I = {res['thdi_unmit']:.2f} %)")
    ax.plot(f_b[sel], 100 * m_b[sel] / i1, lw=1.4, color="#27ae60", label=f"grid, AHF on (THD_I = {res['thdi_mit']:.2f} %)")
    ax.set_yscale("log"); ax.set_ylim(1e-3, 200)
    ax.set_xlabel("frequency [Hz]"); ax.set_ylabel("current, % of I1  (log)")
    ax.set_title("Current harmonic spectrum (scipy.fft, 10-cycle rectangular window)")
    for h in [5, 7, 11, 13]:
        ax.axvline(h * cfg.f1, color="grey", ls=":", lw=0.8)
        ax.text(h * cfg.f1, 130, f"h{h}", ha="center", fontsize=8, color="grey")
    ax.grid(alpha=0.3, which="both"); ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig2_fft_spectrum.png"), dpi=160)
    plt.close(fig)

    # --- Fig 3: PCC voltage ----------------------------------------------
    fig, ax = plt.subplots(figsize=(10, 4.6))
    ax.plot(ms[two], wf["v_unmit"][two], lw=1.8, color="#c0392b",
            label=f"AHF off -- THD_V = {res['thdv_unmit']:.2f} %")
    ax.plot(ms[two], wf["v_mit"][two], lw=1.8, color="#27ae60",
            label=f"AHF on  -- THD_V = {res['thdv_mit']:.2f} %")
    ax.set_xlabel("time [ms]"); ax.set_ylabel("v_PCC [V]")
    ax.set_title("Phase-to-neutral voltage at the Point of Common Coupling")
    ax.grid(alpha=0.3); ax.axhline(0, color="k", lw=0.6); ax.legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig3_pcc_voltage.png"), dpi=160)
    plt.close(fig)

    # --- Fig 4: AHF attenuation vs order ---------------------------------
    k = ahf_response(orders, cfg)
    att = np.abs(1 - k)
    m = orders != 1
    fig, ax = plt.subplots(figsize=(9, 4.4))
    ax.bar(orders[m].astype(str), 20 * np.log10(att[m]), color="#2980b9", width=0.55)
    ax.set_xlabel("harmonic order h"); ax.set_ylabel("20log10|1 - g_h e^{-j th_h}| [dB]")
    ax.set_title(f"AHF attenuation vs harmonic order (BW = {cfg.f_bw/1000:.1f} kHz, "
                 f"delay = {cfg.t_delay*1e6:.0f} us)")
    ax.grid(alpha=0.3, axis="y")
    ax.set_ylim(20 * np.log10(att[m].min()) - 2.0, 0)      # room for the value labels
    for i, (o, a) in enumerate(zip(orders[m], att[m])):
        ax.text(i, 20 * np.log10(a) - 1.0, f"{20*np.log10(a):.1f}", ha="center", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig4_ahf_attenuation.png"), dpi=160)
    plt.close(fig)

    print(f"[plots] 4 figures written to {os.path.normpath(outdir)}")


def sparkline(x: np.ndarray, width: int = 24) -> str:
    """One fundamental period of `x` as Unicode blocks (lowest = min, highest = max)."""
    y = x[np.linspace(0, len(x) - 1, width).round().astype(int)]
    lo, hi = x.min(), x.max()
    return "".join("▁▂▃▄▅▆▇█"[int(round(7 * (v - lo) / (hi - lo)))] for v in y)


def ascii_plot(x: np.ndarray, width: int = 60, height: int = 11) -> str:
    """One fundamental period of `x` as a text plot, with a dashed zero line."""
    pk = np.max(np.abs(x))
    row = np.round((1 - x / pk) * (height - 1) / 2).astype(int)
    grid = [[" "] * width for _ in range(height)]
    grid[height // 2] = ["-"] * width
    for c, chunk in enumerate(np.array_split(row, width)):
        for k in range(chunk.min(), chunk.max() + 1):       # join steep edges
            grid[k][c] = "#"
    lines = ["".join(g).rstrip() for g in grid]
    lines[height // 2] += "  0"
    return "\n".join(lines)


def ascii_report(res, cfg) -> str:
    """Text rendering of the three currents (used verbatim in docs/03)."""
    n = cfg.samples_per_cycle
    load, inj, grid = (res["wf"][k][:n] for k in ("i_load", "i_ahf", "i_grid"))
    out = [" ACTIVE HARMONIC FILTER -- WAVEFORM CORRECTION AT THE PCC",
           f" {cfg.u_ll:.0f} V / {cfg.i1_rms:.0f} A / {cfg.f1:.0f} Hz -- one fundamental "
           f"period ({1000/cfg.f1:.0f} ms)", ""]
    for title, x, note in [
        (f"[1] LOAD CURRENT  --  six-pulse rectifier, THD_I = {res['thdi_unmit']:.2f} %", load,
         f"<-- flat top, CF = {crest_factor(load):.3f} (< sqrt2)"),
        (f"[2] AHF INJECTED CURRENT  --  {res['i_ahf_rms']:.0f} A rms, "
         f"{np.max(np.abs(inj)):.0f} A peak", inj,
         f"<-- inverted harmonic image, {cfg.t_delay*1e6:.0f} us late"),
        (f"[3] RESULTING GRID CURRENT  --  THD_I = {res['thdi_mit']:.2f} %", grid,
         f"<-- CF = {crest_factor(grid):.3f}, close to sqrt(2)"),
    ]:
        pk = np.max(np.abs(x))
        out += [" " + title, f"     +{pk:.0f} A", ascii_plot(x), f"     -{pk:.0f} A   {note}", ""]
    out += [" Sparklines (one period, each scaled to its own min/max)",
            f"   load {sparkline(load)}", f"   AHF  {sparkline(inj)}",
            f"   grid {sparkline(grid)}"]
    return "\n".join(out)


def main():
    p = argparse.ArgumentParser(description="AHF / THD simulation for a 3-phase EV depot")
    p.add_argument("--plots", action="store_true", help="render PNG figures")
    p.add_argument("--csv", action="store_true", help="export the spectrum to CSV")
    p.add_argument("--ascii", action="store_true", help="print text waveforms (docs/03)")
    p.add_argument("--i1", type=float, default=None, help="override fundamental current [A]")
    p.add_argument("--bw", type=float, default=None, help="override AHF bandwidth [Hz]")
    p.add_argument("--delay", type=float, default=None, help="override AHF residual delay [us]")
    a = p.parse_args()

    if a.i1 is not None and a.i1 <= 0:
        p.error("--i1 must be > 0")
    if a.bw is not None and a.bw <= 0:
        p.error("--bw must be > 0")
    if a.delay is not None and a.delay < 0:
        p.error("--delay must be >= 0 (a negative delay is non-causal)")

    cfg = SystemConfig()
    if a.i1 is not None:
        cfg.i1_rms = a.i1
    if a.bw is not None:
        cfg.f_bw = a.bw
    if a.delay is not None:
        cfg.t_delay = a.delay * 1e-6

    results = run(cfg, LoadSpectrum(), make_plots=a.plots, make_csv=a.csv)
    if a.ascii:
        if hasattr(sys.stdout, "reconfigure"):
            sys.stdout.reconfigure(encoding="utf-8")      # block characters on Windows
        print("\n" + ascii_report(results, cfg))


if __name__ == "__main__":
    main()
