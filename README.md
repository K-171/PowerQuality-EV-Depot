<div align="center">

# Power Quality & Harmonics in High-Power EV Charging Depots

### Active Harmonic Filtering · THD Modelling · RCD Selection under Smooth DC Leakage

*Q1 of a four-part energy engineering portfolio*

[![Python](https://img.shields.io/badge/Python-3.9%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![NumPy](https://img.shields.io/badge/NumPy-2.x-013243?logo=numpy&logoColor=white)](https://numpy.org/)
[![SciPy](https://img.shields.io/badge/SciPy-1.15-8CAAE6?logo=scipy&logoColor=white)](https://scipy.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![IEEE 519](https://img.shields.io/badge/IEEE-519--2022-00629B)](https://standards.ieee.org/)
[![IEC 62423](https://img.shields.io/badge/IEC-62423%20%7C%2062955-0072C6)](https://webstore.iec.ch/)

</div>

---

## Abstract

A 590 kVA electric-vehicle fast-charging depot behind a 1000 kVA / 6 % transformer draws **18.9 %
current distortion** and drives the busbar to **8.3 % voltage distortion** — non-compliant with both
IEEE 519-2022 and EN 50160. This repository contains a validated model of that system, a physically
motivated Active Harmonic Filter that brings the Point of Common Coupling to **2.65 % THD_V**, and a
rigorous treatment of the safety failure mode that travels with the same converters: **magnetic
desensitisation ("blinding") of Type A residual current devices under smooth DC earth leakage.**

Every number in this repository is reproducible from `src/ahf_thd_simulation.py`, which validates
itself at each run by cross-checking an analytic phasor-domain THD against a `scipy.fft` computation
on the synthesized waveform. In the reference case the two agree to **machine precision (Δ ≈ 1e-15)**.

---

## Headline results

| Metric | AHF off | AHF on | Δ |
|---|---:|---:|---:|
| **THD_I** (ref. fundamental, IEEE 519) | **18.89 %** | **2.41 %** | −87.2 % |
| THD_I (ref. total rms, IEC distortion factor) | 18.56 % | 2.41 % | −87.0 % |
| **THD_V @ PCC** | **8.28 %** | **2.65 %** | −68.0 % |
| RMS current | 865.0 A | 850.3 A | −1.7 % |
| Crest factor | 1.282 | 1.413 | → √2 |
| True power factor ceiling (μ = 1/√(1+THD²)) | 0.983 | 0.9997 | — |

| Compliance check | AHF off | AHF on |
|---|:---:|:---:|
| Project target — THD_V < 3 % | 🔴 FAIL | 🟢 **PASS** (2.65 %) |
| IEEE 519-2022 — THD_V < 5 % (V ≤ 1 kV) | 🔴 FAIL (8.28 %) | 🟢 PASS |
| EN 50160 — THD_V < 8 % (LV) | 🔴 FAIL (8.28 %) | 🟢 PASS |

> **The caveat that matters:** of the 2.65 % residual, **1.93 % is background distortion imported from
> the MV supply** and only 1.82 % is self-generated. No depot-side filter of any size can remove
> imported distortion. **Measure the background before you write an AHF specification.**

<div align="center">

| ![waveform](figures/fig1_waveform_correction.png) |
|:--:|
| *Time-domain cancellation: load current, AHF injection, resulting grid current* |

| ![spectrum](figures/fig2_fft_spectrum.png) |
|:--:|
| *Current spectrum via `scipy.fft`, 10-cycle rectangular window per IEC 61000-4-7* |

</div>

---

## Repository structure

```
PowerQuality-EV-Depot-Q1/
├── README.md                                  ← you are here
├── LICENSE
├── docs/
│   ├── 01_mathematical_model_and_simulation.md   THD derivations + Simulink/LTspice build guide
│   ├── 02_rcd_blinding_explainer.md              Magnetics of Type A blinding + Type A/B comparison
│   └── 03_linkedin_post.md                       Portfolio / outreach asset
├── src/
│   ├── ahf_thd_simulation.py                  Main model (numpy + scipy.fft)
│   └── requirements.txt
├── figures/
│   ├── fig1_waveform_correction.png
│   ├── fig2_fft_spectrum.png
│   ├── fig3_pcc_voltage.png
│   ├── fig4_ahf_attenuation.png
│   └── harmonic_spectrum.csv
└── report/
    └── PowerQuality_EV_Depot_Q1.pdf           Publication-ready technical report
```

---

## Quick start

```bash
git clone https://github.com/<your-handle>/PowerQuality-EV-Depot-Q1.git
cd PowerQuality-EV-Depot-Q1

python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r src/requirements.txt

python src/ahf_thd_simulation.py --plots --csv
```

Parametric exploration:

```bash
python src/ahf_thd_simulation.py --i1 1200            # heavier depot loading
python src/ahf_thd_simulation.py --delay 20           # faster AHF control loop (µs)
python src/ahf_thd_simulation.py --bw 4000            # wider current-loop bandwidth (Hz)
```

Sweeping `--delay` from 20 µs to 200 µs recovers the linear delay law of §4.3 in
[`docs/01`](docs/01_mathematical_model_and_simulation.md) and is the most instructive single
experiment in the repository.

---

## System under study

| Parameter | Value | Note |
|---|---|---|
| Nominal voltage | 400 V L-L (230.9 V L-N) | TN-S, 3-phase 4-wire |
| Fundamental current | 850 A | ≈ 589 kVA — 12 × 60 kW chargers at 0.8 diversity |
| Source impedance | `R_s` = 2.0 mΩ, `L_s` = 45 µH | 1000 kVA / 6 % transformer + ~30 m busway |
| Short-circuit power / ratio | 11.2 MVA, `R_sce` = 19 | |
| Load signature | h = 6k ± 1: 15.5 / 8.9 / 4.5 / 3.2 / 1.9 / 1.4 / 0.9 / 0.7 % | 3 % line reactor, DC-link capacitor |
| Utility background distortion | V₅ 1.5 %, V₇ 1.0 %, V₁₁ 0.5 %, V₁₃ 0.4 % | irreducible floor = 1.93 % |
| AHF | 200 A rms, `f_bw` = 2 kHz, `T_d` = 60 µs | loaded to 79 % |
| Acquisition | 10 cycles / 200 ms, `f_s` = 25.6 kHz, Δf = 5 Hz | IEC 61000-4-7 |

---

## The three results worth taking away

**1 — `THD_V ≈ K / R_sce`, and `K` is `h²`-weighted.**

```
              K                                ┌────────────────────
THD_V  ≈  ────────        with          K  =   │ Σ_{h≥2} h² · (I_h/I₁)²
            R_sce                              └────────────────────
```

`K` is a pure signature of the **load**; `R_sce = S_sc/S_load` is a pure signature of the **network**.
The closed form predicts 6.76 % against an exact solution of 6.75 % — 0.2 % error. Because of the `h²`
weighting, the 13th harmonic — five times smaller than the 5th in current — still contributes 29 % as
much voltage distortion. **A THD_I specification alone does not protect you.**

**2 — AHF residual grows *linearly* with harmonic order, from delay alone.**

```
A(h) = |1 − g_h·e^{jθ_h}|      →      2·|sin(θ_h/2)| ≈ h·ω₁·T_d       for g_h = 1
```

+6 dB of residual per doubling of harmonic order, *even for a filter with perfect gain*. At
`T_d` = 60 µs: −20.5 dB on the 5th, −6.8 dB on the 25th. Halving `T_d` buys ~6 dB at every order;
doubling the bandwidth buys almost nothing. **"98 % cancellation" is meaningless without the order.**

**3 — RCD blinding severity is geometry-independent.**

```
 H_dc        I_dc
──────  =  ─────────
H_ac,pk    √2 · I_Δn
```

60 mA of smooth DC on a 30 mA RCD → 141 %: the flux excursion never crosses zero. And the ratio
inverts the intuition — **a 10 mA RCD is blinded by one third of the DC that blinds a 30 mA one.**
On a depot, leakage sums arithmetically in the PE: twelve chargers each at a legal 4 mA present 48 mA
to a shared upstream Type A. Per-charger RDC-DDs do not fix this.

> **Design rule:** every RCD in series with a potential smooth-DC source must itself be DC-tolerant —
> not just the one nearest the charger.

Full magnetics treatment, including why the mechanism at 6 mA is **incremental permeability collapse**
rather than bulk saturation to `B_s` (which would need ~750 mA), and how a Type B's fluxgate channel
*weaponises* the same saturation: [`docs/02_rcd_blinding_explainer.md`](docs/02_rcd_blinding_explainer.md).

---

## Model validation

The script prints this block on every run. It is not decoration — it is the acceptance test:

```
==============================================================================
 FFT CROSS-CHECK  (analytic phasor  vs  scipy.fft on the waveform)
==============================================================================
  THD_I unmitigated [%]    analytic =  18.8897   FFT =  18.8897   delta = 0.00e+00   OK
  THD_I mitigated   [%]    analytic =   2.4132   FFT =   2.4132   delta = 1.78e-15   OK
  THD_V unmitigated [%]    analytic =   8.2768   FFT =   8.2768   delta = 3.55e-15   OK
  THD_V mitigated   [%]    analytic =   2.6526   FFT =   2.6526   delta = 1.33e-15   OK
```

Independent cross-checks embedded in the model:

- **Parseval** — `I_rms` from the spectrum equals `I₁·√(1+THD²)` to 4 decimal places.
- **THD_F ↔ THD_R conversion** — `THD_R = THD_F/√(1+THD_F²)` reproduces the directly computed value exactly.
- **Crest factor** — 1.282 for the flat-topped six-pulse waveform (< √2, as required), 1.413 → √2 for the corrected sinusoid.
- **Closed-form `K/R_sce`** — within 0.2 % of the exact impedance-domain solution.
- **AHF attenuation** — the exact `|1 − g_h e^{jθ_h}|` and the small-angle `2 sin(θ_h/2)` agree to < 2 % up to the 13th.

---

## Reproducing in MATLAB/Simulink and LTspice

[`docs/01_mathematical_model_and_simulation.md`](docs/01_mathematical_model_and_simulation.md) gives a
block-by-block build guide for both, including the traps that silently corrupt results:

- Simulink: **omitting the `1.5/f_sw` transport delay** in the AHF control path — the single most
  common reason a simulated filter outperforms every real product on the market.
- LTspice: **`plotwinsize` ≠ 0** — waveform compression destroys high-order harmonic amplitudes and
  makes the resulting THD meaningless.
- LTspice: the `SINE()` phase argument is the **6th** parameter, not the 5th. Getting it wrong sets a
  damping factor and produces an exponentially diverging source.

Acceptance criteria for a validated Simulink model are listed in §6, Step 5.

---

## Standards referenced

| Standard | Scope in this work |
|---|---|
| **IEEE Std 519-2022** | THD_V / TDD limits, individual-order current limits |
| **IEC 61000-4-7** | 10-cycle measurement window, harmonic grouping |
| **IEC 61000-2-4** | Compatibility levels in industrial plants |
| **IEC 61000-3-12** | Origin of the `R_sce` short-circuit ratio concept |
| **EN 50160** | LV supply voltage characteristics |
| **IEC 60364-7-722** | LV installations — supplies for electric vehicles |
| **BS 7671 Section 722** (Reg. 722.531.3.101) | 30 mA RCD per charging point; DC > 6 mA must not impair operation |
| **IEC 61008-1 / 61009-1** | RCCB / RCBO general rules; cl. 9.9.4 Type A test with 6 mA superimposed smooth DC |
| **IEC 62423** | Type F and Type B RCDs; Type B response to residual DC and to AC up to 1 kHz |
| **IEC 62955** | RDC-DD for Mode 3 EV charging; 6 mA smooth-DC threshold |
| **IEC 61851-1 / -23** | Mode 3 and Mode 4 charging architectures |
| **IEC 60479-1** | Body-current / time zones underlying the 30 mA sensitivity choice |

---

## Limitations and honest scope

This is a **steady-state, single-phase-equivalent, frequency-domain** study. It deliberately does not model:

- **Unbalance and negative/zero-sequence effects.** The depot is assumed balanced; real depots are not.
  Triplen harmonics in the neutral are out of scope and are a genuine sizing issue for a 4-wire busway.
- **Harmonic resonance with power-factor-correction capacitors.** If PFC capacitors are present, the
  parallel resonance `h_res ≈ √(S_sc/Q_c)` can amplify a nearby order by an order of magnitude. Adding
  a capacitor bank to this model without checking `h_res` would be a serious error.
- **AHF closed-loop dynamics and stability.** `g_h` and `θ_h` are prescribed, not derived from a
  controller design. Use the Simulink model for stability work.
- **Charger current as a function of state of charge.** Harmonic content rises as chargers taper at
  high SoC; the spectrum here is a single operating point.
- **Thermal derating.** Transformer K-factor / factor-K derating and cable sizing under harmonic
  loading are the subject of Q2.

---

## Roadmap

- [x] **Q1 — Power quality & harmonics** *(this repository)*
- [ ] **Q2** — Transformer K-factor derating, neutral conductor sizing, cable losses under harmonic loading
- [ ] **Q3** — Protection coordination & selectivity for EV depots; earthing system selection (TN-S / TT / IT)
- [ ] **Q4** — SCADA / IEC 61850 integration and OT-IT power-quality monitoring architecture

---

## Author

**\<Your Name>** — 4th-year Electromechanical & Industrial Digitalization engineering student,
**ENSAM Meknès**.

Corrections, disagreements and field data are welcome — open an issue.

## License

MIT — see [LICENSE](LICENSE). The engineering content is provided for educational purposes. **Any
real installation must be designed and verified by a competent person against the applicable national
wiring rules.** Nothing here substitutes for a site-specific harmonic study or an insulation
coordination assessment.
