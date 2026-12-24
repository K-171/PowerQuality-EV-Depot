<div align="center">

# Power Quality & Harmonics in High-Power EV Charging Depots

### Active Harmonic Filtering · THD Modelling · RCD Selection under Smooth DC Leakage

*Q1 of a four-part energy engineering portfolio*

[![Python](https://img.shields.io/badge/Python-3.9%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![NumPy](https://img.shields.io/badge/NumPy-%E2%89%A51.24-013243?logo=numpy&logoColor=white)](https://numpy.org/)
[![SciPy](https://img.shields.io/badge/SciPy-%E2%89%A51.10-8CAAE6?logo=scipy&logoColor=white)](https://scipy.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![IEEE 519](https://img.shields.io/badge/IEEE-519--2022-00629B)](https://standards.ieee.org/)
[![IEC 62423](https://img.shields.io/badge/IEC-62423%20%7C%2062955-0072C6)](https://webstore.iec.ch/)

</div>

---

## Abstract

A 590 kVA electric-vehicle fast-charging depot behind a 1000 kVA / 6 % transformer draws **18.9 %
current distortion** and drives the busbar to **7.9 % voltage distortion**. That is just under the 8 %
total limit of IEEE 519-2022 and EN 50160, but the 5th-harmonic voltage (5.6 %) breaks the IEEE 519
individual limit of 5 %, and every IEEE 519 current limit checked (TDD and all bands up to h = 25) is exceeded. This repository contains a
reproducible model of that system, a physically motivated Active Harmonic Filter that brings the Point of
Common Coupling to **2.68 % THD_V** and full compliance, and a rigorous treatment of the
safety failure mode that travels with the same converters: **magnetic
desensitisation ("blinding") of Type A residual current devices under smooth DC earth leakage.**

The harmonic results are reproducible from `src/ahf_thd_simulation.py` and the RCD magnetics results from
`src/rcd_magnetics_simulation.py`. The operating envelope, the capacitor-bank resonance and the ten-year cost come
from `src/depot_sensitivity_and_tco.py`. At each run the first script verifies
its own numerical / FFT pipeline by comparing the analytic phasor-domain THD with a `scipy.fft` computation
on the synthesized waveform (agreement to **machine precision, Δ ≈ 1e-15**). That check proves the
arithmetic, not the physics; circuit-level validation is the purpose of the Simulink and LTspice builds.

---

## Headline results

| Metric | AHF off | AHF on | Δ |
|---|---:|---:|---:|
| **THD_I** (ref. fundamental, IEEE 519) | **18.89 %** | **2.41 %** | −87.2 % |
| THD_I (ref. total rms, IEC distortion factor) | 18.56 % | 2.41 % | −87.0 % |
| **THD_V @ PCC** | **7.92 %** | **2.68 %** | −66.2 % |
| THD_V, self-generated only (clean supply) | 6.81 % | 1.36 % | −80.0 % |
| RMS current | 865.0 A | 850.2 A | −1.7 % |
| Crest factor | 1.282 | 1.413 | → √2 |
| Distortion factor μ = 1/√(1+THD_I²) — the power-factor ceiling | 0.983 | 0.9997 | — |
| Power factor μ·cos φ₁ (cos φ₁ = 0.987 lagging at the PCC) | 0.970 | 0.987 | — |

| Compliance check | AHF off | AHF on |
|---|:---:|:---:|
| Project target — THD_V ≤ 3 % | 🔴 FAIL (7.92 %) | 🟢 **PASS** (2.68 %) |
| IEEE 519-2022 Table 1 — THD_V ≤ 8 % (V ≤ 1 kV) | 🟡 PASS, no margin (7.92 %) | 🟢 PASS |
| IEEE 519-2022 Table 1 — individual V_h ≤ 5 % | 🔴 FAIL (V₅ = 5.62 %) | 🟢 PASS (1.66 %) |
| IEEE 519-2022 Table 2 — TDD ≤ 5 % (I_sc/I_L < 20) | 🔴 FAIL (18.89 %) | 🟢 PASS (2.41 %) |
| IEEE 519-2022 Table 2 — individual I_h, bands up to h = 25 | 🔴 FAIL (all four) | 🟢 PASS (all four) |
| EN 50160 — THD_V ≤ 8 %, V₅ ≤ 6 %, V₇ ≤ 5 %, V₁₁ ≤ 3.5 %, V₁₃ ≤ 3 % (LV) | 🟡 PASS, no margin | 🟢 PASS |

EN 50160 limits apply to 95 % of the 10-minute mean rms values over one week; the model compares a single
steady-state operating point with them. `I_L = I₁` at rated depot load, so TDD = THD_I here.

> **The caveat that matters:** the MV supply alone already carries **1.93 % background distortion**. On a
> perfectly clean supply the filtered depot would sit at **1.36 %**. The two do *not* combine as
> `√(1.93² + 1.36²)` — background and self-generated harmonics add as **phasors** at each order. A filter
> that compensates load current cannot remove imported distortion. **Measure the background before you
> write an AHF specification.**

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
PowerQuality-EV-Depot/
├── README.md                                  ← you are here
├── LICENSE
├── docs/
│   ├── 01_mathematical_model_and_simulation.md   THD derivations + Simulink/LTspice build guide
│   ├── 02_rcd_blinding_explainer.md              Magnetics of Type A blinding + Type A/B comparison
│   ├── 03_linkedin_post.md                       Portfolio / outreach asset
│   └── 04_sensitivity_resonance_tco.md           Load envelope, PFC resonance, AHF vs AFE cost
├── src/
│   ├── ahf_thd_simulation.py                  Harmonics + AHF model (numpy + scipy.fft)
│   ├── rcd_magnetics_simulation.py            Type A blinding + Type B fluxgate (Jiles-Atherton)
│   ├── depot_sensitivity_and_tco.py           THD_I vs TDD, capacitor resonance, 10-year cost
│   └── requirements.txt
├── figures/
│   ├── fig1_waveform_correction.png
│   ├── fig2_fft_spectrum.png
│   ├── fig3_pcc_voltage.png
│   ├── fig4_ahf_attenuation.png
│   ├── fig5_rcd_bh_loops.png
│   ├── fig6_rcd_blinding_threshold.png
│   ├── fig7_typeb_fluxgate.png
│   ├── fig8_load_and_soc_sweep.png
│   ├── fig9_pfc_resonance.png
│   ├── fig10_tco_ahf_vs_afe.png
│   ├── harmonic_spectrum.csv
│   ├── rcd_blinding_curve.csv
│   ├── fluxgate_response.csv
│   ├── depot_load_sweep.csv
│   ├── pfc_resonance_sweep.csv
│   └── tco_comparison.csv
└── report/
    ├── PowerQuality_EV_Depot_Q1.tex              Full report, LaTeX source
    ├── PowerQuality_EV_Depot_Q1.pdf              Full report (33 pages)
    ├── PowerQuality_EV_Depot_Q1_IEEE_Paper.tex   Technical paper, LaTeX source
    └── PowerQuality_EV_Depot_Q1_IEEE_Paper.pdf   Technical paper (8 pages, IEEE two-column format)
```

**Two documents, same results.** The [full report](report/PowerQuality_EV_Depot_Q1.pdf) contains every derivation, table and
design note. The [technical paper](report/PowerQuality_EV_Depot_Q1_IEEE_Paper.pdf) is a condensed version in the IEEE
two-column layout. It has not been submitted to, or reviewed by, the IEEE.

---

## Quick start

```bash
git clone https://github.com/K-171/PowerQuality-EV-Depot.git
cd PowerQuality-EV-Depot

python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r src/requirements.txt

python src/ahf_thd_simulation.py --plots --csv        # Part 1: harmonics, fig1-fig4
python src/rcd_magnetics_simulation.py --plots --csv  # Part 2: RCD magnetics, fig5-fig7 (~20 s)
python src/depot_sensitivity_and_tco.py --plots --csv # Load envelope, resonance, cost, fig8-fig10
```

Parametric exploration:

```bash
python src/ahf_thd_simulation.py --i1 1200            # heavier depot loading
python src/ahf_thd_simulation.py --delay 20           # faster AHF control loop (µs)
python src/ahf_thd_simulation.py --delay 0            # no transport delay: only the g_h roll-off remains
python src/ahf_thd_simulation.py --bw 4000            # wider current-loop bandwidth (Hz)
python src/ahf_thd_simulation.py --ascii              # text waveforms and sparklines used in docs/03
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
| Source impedance | `R_s` = 2.0 mΩ, `L_s` = 45 µH | MV grid + 1000 kVA / 6 % transformer + ~30 m LV feeder |
| Short-circuit power / ratio | 11.2 MVA, `R_sce` = 19 | |
| Displacement | I₁ at −12° from E₁ | cos φ₁ = 0.987 lagging at the PCC |
| Load signature | h = 6k ± 1: 15.5 / 8.9 / 4.5 / 3.2 / 1.9 / 1.4 / 0.9 / 0.7 % | 3 % line reactor, DC-link capacitor |
| Utility background distortion | V₅ 1.5 %, V₇ 1.0 %, V₁₁ 0.5 %, V₁₃ 0.4 %, V₁₇ 0.20 %, V₁₉ 0.15 % | open-circuit THD_V = 1.93 % |
| AHF (selective multi-resonant PR/SRF) | 200 A rms, `f_bw` = 2 kHz, `T_d` = 60 µs | loaded to 79 % |
| Acquisition | 10 cycles / 200 ms, `f_s` = 25.6 kHz, Δf = 5 Hz | IEC 61000-4-7 |

---

## The five results worth taking away

**1 — `THD_V ≈ K_v / R_sce`, and `K_v` is `h²`-weighted.**

```
              K_v                                ┌────────────────────
THD_V  ≈  ────────        with          K_v  =   │ Σ_{h≥2} h² · (I_h/I₁)²
            R_sce                                └────────────────────
```

`K_v` is a pure signature of the **load**; `R_sce = S_sc/S_load` is a pure signature of the **network**.
(`K_v` is not the IEEE C57.110 transformer K-factor, which is the subject of Q2.) The closed form predicts
6.76 % against an exact clean-supply solution of 6.81 % — a −0.7 % error. Because of the `h` weighting of
each harmonic voltage, the 13th — five times smaller than the 5th in current — still produces 54 % of the
5th's voltage (29 % in the squared sum). **A THD_I specification alone does not protect you.**

**2 — AHF residual grows *linearly* with harmonic order, from delay alone.**

```
A(h) = |1 − g_h·e^{−jθ_h}|     →      2·|sin(θ_h/2)| ≈ h·ω₁·T_d       for g_h = 1
```

+6 dB of residual per doubling of harmonic order, *even for a filter with perfect gain*. At
`T_d` = 60 µs: −20.5 dB on the 5th, −6.8 dB on the 25th. Halving `T_d` buys 5.9 dB on the 5th and 4.7 dB on
the 25th; doubling the bandwidth buys almost nothing. This holds for a **selective resonant (PR/SRF)
controller**, whose poles remove the loop phase lag at each order. A plain broadband first-order loop would
add ~80 µs of its own. **"98 % cancellation" is meaningless without the order.**

**3 — The DC bias that blinds an RCD is geometry-independent.**

```
 H_dc        I_dc
──────  =  ─────────
H_ac,pk    √2 · I_Δn
```

60 mA of smooth DC on a 30 mA RCD → 141 %: the magnetising field never changes sign. And the ratio
inverts the intuition — **a 10 mA RCD reaches the same relative bias with one third of the DC.**

A hysteretic Jiles-Atherton core model turns this ratio into trip currents (30 mA RCD, mA rms; range over
admissible materials):

| Smooth DC | Sinusoidal fault | Pulsating DC fault, same polarity |
|---:|---:|---:|
| 6 mA | 30.7 (30.5–30.9) | 37.4 (35.5–39.7) |
| 48 mA | **52.6** (49–54) | **108.8** (77–300) |

![blinding](figures/fig6_rcd_blinding_threshold.png)

The modelled Type B fluxgate reads the same DC linearly and with its sign: 16.9 mV/mA, within 0.04 % up to
±30 mA. The core parameters are representative, not a manufacturer's fit: read trends, not trip currents.

On a multi-post depot, leakage sums arithmetically in the PE: twelve chargers each at a legal 4 mA present
48 mA to a shared upstream 30 mA Type A — 113 % of its peak AC field. Per-charger RDC-DDs do not fix this.

**Scope:** the harmonic study models a Mode 4 DC depot (12 × 60 kW, isolated DC output with its own IT
system and IMD). The 30 mA / IEC 62955 architecture governs Mode 3 AC posts; on Mode 4 AC feeders the same
principle applies to Type B RCDs of higher rating, commonly 100–300 mA.

> **Design rule:** every RCD in series with a potential smooth-DC source must itself be DC-tolerant —
> not just the one nearest the charger.

Full magnetics treatment, including why the mechanism at 6 mA is **incremental permeability collapse**
rather than bulk saturation to `B_s` (which would need ~750 mA), and how a Type B's fluxgate channel
*weaponises* the same saturation: [`docs/02_rcd_blinding_explainer.md`](docs/02_rcd_blinding_explainer.md).

**4 — The capacitor bank that matches this depot's reactive power resonates on the 11th harmonic.**

The depot draws ≈ 92 kVAR at full load; the parallel resonance with `L_s` falls on h = 11 at **93.5 kVAR**. A plain
100 kVAR bank resonates at 532 Hz: `THD_V` goes from 7.9 % to about **31 %** and the capacitor current to **3.4 times**
its fundamental (limit 1.30, IEC 60831-1). With the AHF running, `THD_V` is still 12 %. The same bank with a 7 %
detuning reactor (189 Hz) gives 6.5 % and 1.04. The bank is not needed anyway: cos φ₁ is already 0.987.

![resonance](figures/fig9_pfc_resonance.png)

**5 — AHF or active front end is a purchase-price question, not an energy question.**

With indicative costs over ten years, the break-even AFE premium is **≈ 2 370 € per 60 kW charger** (1 950–2 790 € for an
AHF at 22–32 k€). Both options lose about the same power, so utilisation and tariff move the result by only a few
percent. These are orders of magnitude, not quotes.

**And one commissioning trap:** three chargers finishing their charge can show `THD_I = 35 %` while `TDD` is 2.2 % and
every IEEE 519 limit is met. `TDD` is not a free pass, though: without a filter this depot complies only with three
chargers or fewer at full power. Details: [`docs/04_sensitivity_resonance_tco.md`](docs/04_sensitivity_resonance_tco.md).

---

## Numerical / FFT pipeline verification

The script prints this block on every run:

```
==============================================================================
 NUMERICAL / FFT PIPELINE VERIFICATION  (analytic phasor  vs  scipy.fft)
==============================================================================
  THD_I unmitigated [%]    analytic =  18.8897   FFT =  18.8897   delta = 7.11e-15   OK
  THD_I mitigated   [%]    analytic =   2.4132   FFT =   2.4132   delta = 3.11e-15   OK
  THD_V unmitigated [%]    analytic =   7.9215   FFT =   7.9215   delta = 3.55e-15   OK
  THD_V mitigated   [%]    analytic =   2.6814   FFT =   2.6814   delta = 4.00e-15   OK
```

It shows that synthesis and FFT are exact inverses and that the window has zero spectral leakage. Both
sides start from the same phasors, so it says **nothing** about whether the circuit model is right. The
last digits of `delta` are rounding noise and vary between machines.

Consistency checks on the results:

- **Parseval** — `I_rms` from the spectrum equals `I₁·√(1+THD_I²)`.
- **THD_F ↔ THD_R conversion** — `THD_R = THD_F/√(1+THD_F²)`.
- **Crest factor** — 1.282 for the flat-topped six-pulse waveform (< √2, as expected), 1.413 → √2 for the corrected current.
- **Closed-form `K_v/R_sce`** — within 0.7 % of the exact clean-supply solution.
- **AHF attenuation** — the exact `|1 − g_h e^{−jθ_h}|` and the delay-only `2 sin(θ_h/2)` agree to < 2 % up to the 13th.

**Circuit-level check:** the LTspice netlist of [`docs/01`](docs/01_mathematical_model_and_simulation.md) §7.3
(prescribed load and filter currents, clean supply) returns THD_I = 2.413 % and THD_V = 1.364 % with the
filter on, against 2.413 % and 1.36 % here. The Simulink build has not been run as part of this repository.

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
| **IEEE Std 519-2022** | Table 1: THD_V ≤ 8 %, V_h ≤ 5 % (V ≤ 1 kV); Table 2: TDD and individual current limits |
| **IEC 61000-4-7** | 10-cycle measurement window, harmonic grouping |
| **IEC 61000-2-4** | Compatibility levels in industrial plants |
| **IEC 61000-3-12** | Origin of the `R_sce` short-circuit ratio concept |
| **EN 50160** | LV supply voltage characteristics (95 % of 10-min values over one week) |
| **IEC 60831-1** | LV shunt capacitors: 1.30 × rated current, continuous |
| **IEC 60364-7-722** | LV installations — supplies for electric vehicles |
| **BS 7671 Section 722** (Reg. 722.531.3.101) | 30 mA RCD per charging point; DC > 6 mA must not impair operation |
| **IEC 61008-1 / 61009-1** | RCCB / RCBO general rules; cl. 9.9.3 Type A test with 6 mA superimposed smooth DC |
| **IEC 62423** | Type F and Type B RCDs; Type B response to residual DC and to AC up to 1 kHz |
| **IEC 62955** | RDC-DD for Mode 3 EV charging; 6 mA smooth-DC threshold |
| **IEC 61851-1 / -23** | Mode 3 and Mode 4 charging architectures |
| **IEC 60479-1** | Body-current / time zones underlying the 30 mA sensitivity choice |

---

## Limitations and honest scope

This is a **steady-state, single-phase-equivalent, frequency-domain** study. It deliberately does not model:

- **Unbalance and negative/zero-sequence effects.** The depot is assumed balanced; real depots are not.
  Triplen harmonics in the neutral are out of scope and are a genuine sizing issue for a 4-wire busway.
- **Non-linear behaviour at resonance.** The capacitor-bank study is linear, with prescribed charger currents and
  assumed damping. It shows which banks resonate, not the voltage a real installation would reach.
- **Real RCD trip curves.** The core model is rate-independent and leaves out the relay mechanics, the secondary
  circuit and the ribbon anneal of a given product. It has not been compared with measurements.
- **AHF closed-loop dynamics and stability.** The model assumes a selective multi-resonant controller; `g_h` and `θ_h` are prescribed, not derived from a
  controller design. Use the Simulink model for stability work.
- **Measured charger spectra.** The rise of `I_h/I_1` during the taper follows an assumed law (`λ^−0.45`, range
  0.30–0.60), not a datasheet or a measurement.
- **Real prices.** The ten-year comparison uses indicative costs and leaves out failures and partial-load losses.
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

**Iliass KAOUACHI** — 4th-year Electromechanical & Industrial Digitalization engineering student,
**ENSAM Meknès**.

Corrections, disagreements and field data are welcome — open an issue.

## License

MIT — see [LICENSE](LICENSE). The engineering content is provided for educational purposes. **Any
real installation must be designed and verified by a competent person against the applicable national
wiring rules.** Nothing here substitutes for a site-specific harmonic study or an insulation
coordination assessment.
