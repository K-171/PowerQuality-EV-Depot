# Part 4 — Operating Envelope, Capacitor Resonance and Ten-Year Cost

**Q1 Energy Portfolio — Power Quality & Harmonics in High-Power EV Depots**
ENSAM Meknès · Electromechanical & Industrial Digitalization

> Parts 1 and 2 study one operating point: 12 chargers at rated depot load. This part varies the load, adds a
> power-factor-correction (PFC) bank, and compares the cost of the two ways to meet IEEE 519. Everything comes
> from [`src/depot_sensitivity_and_tco.py`](../src/depot_sensitivity_and_tco.py), which imports the network, the
> load signature and the AHF from Part 1.

---

## 1. Operating envelope: `THD_I` is not `TDD`

Both use the same harmonic currents. Only the denominator changes:

```
THD_I = √(Σ I_h²) / I_1        I_1 = fundamental current at this moment
TDD   = √(Σ I_h²) / I_L        I_L = maximum demand current, fixed (850 A here)       (1)
```

**Taper assumption.** At charging power `λ` (p.u.), every ratio `I_h/I_1` is multiplied by `λ^−b`, with
`b = 0.45` and a range of 0.30–0.60. This stands for the shorter conduction blocks of a lightly loaded bridge.
It is an engineering sensitivity assumption, **not a datasheet curve and not a fit**. The harmonic current itself
then varies as `λ^(1−b)`: it falls, but more slowly than the power.

![Operating envelope](../figures/fig8_load_and_soc_sweep.png)

| AHF off | `I_1/I_L` | `THD_I` | `TDD` | `THD_V` | IEEE 519 Table 2 | AHF loading if on |
|---|---:|---:|---:|---:|:---:|---:|
| 12 chargers, 100 % | 100 % | 18.9 % | 18.9 % | 7.92 % | FAIL | 79 % |
| 6 chargers, 100 % | 50 % | 18.9 % | 9.4 % | 4.62 % | FAIL | 40 % |
| 3 chargers, 100 % | 25 % | 18.9 % | 4.7 % | 3.10 % | pass | 20 % |
| 12 chargers, 25 % | 25 % | **35.2 %** | **8.8 %** | 4.39 % | FAIL | 37 % |
| 3 chargers, 25 % | 6 % | **35.2 %** | **2.2 %** | 2.40 % | pass | 9 % |

- **Switching chargers off does not change `THD_I`.** Numerator and denominator fall together. Only the taper
  makes `THD_I` rise.
- **The commissioning mistake.** With three chargers finishing their charge, the analyser shows `THD_I = 35 %`,
  twice the full-load value. Yet `TDD` is 2.2 %, `THD_V` is close to the 1.93 % background, and every Table 2
  criterion passes. The stress on the network follows the harmonic *amperes*, which is what `TDD` measures.
- **The opposite mistake.** `TDD` does not excuse everything. Without a filter this depot meets Table 2 only with
  **three chargers or fewer** at full power. Twelve chargers tapering together still give `TDD = 8.8 %`
  (7.2–10.8 % over the range of `b`), above the 5 % limit.
- **AHF sizing.** The harmonic ratio rises during the taper, but the AHF current falls. Full load remains the
  sizing case.
- With the AHF on, `TDD ≤ 2.4 %` and `THD_V ≤ 2.7 %` at every point.

---

## 2. Capacitor bank at the PCC

### 2.1 Where the resonance falls

A plain bank and the source inductance form a parallel resonant circuit. Neglecting losses:

```
Q_c(h) = U_LL² / (h² · ω₁ · L_s)          h_res ≈ √(S_sc / Q_c)                        (2)
```

| Resonance on order | 13 | **11** | 7 | 5 |
|---|---:|---:|---:|---:|
| `Q_c` | 67.0 kVAR | **93.5 kVAR** | 231 kVAR | 453 kVAR |

**The trap on this depot.** The reactive demand at full load is **≈ 92 kVAR** (572 kW, cos φ₁ = 0.987). A bank sized
to cancel it lands almost exactly on the 11th harmonic. The usual 100 kVAR catalogue size resonates at
532 Hz (h = 10.6): not on the 11th, but close enough.

The bank is not needed in the first place. cos φ₁ is already 0.987, and the rest of the power-factor gap (0.970) is
distortion, which a capacitor cannot correct.

### 2.2 Results at full load

Damping: `R_s = 2 mΩ` (constant with frequency), capacitor `tan δ = 0.002`, detuning reactor X/R = 50, and a 30 kW
resistive auxiliary load. The height of a peak depends on this damping; its position does not.

![Resonance](../figures/fig9_pfc_resonance.png)

| `Q_c` | Plain: `THD_V` (without aux. load) | Plain: `I_C,rms/I_C,1` | Plain, AHF on: `THD_V` | 7 % detuned: `THD_V` | 7 % detuned: `I_C,rms/I_C,1` |
|---:|---:|---:|---:|---:|---:|
| 0 | 7.9 % | — | 2.7 % | 7.9 % | — |
| 50 kVAR | 13.3 % (13.4 %) | 1.87 | 4.7 % | 7.1 % | 1.05 |
| **93.5 kVAR** | **55 %** (159 %) | **6.1** | 22 % | 6.6 % | 1.04 |
| **100 kVAR** | **31 %** (35 %) | **3.4** | 12 % | **6.5 %** | **1.04** |
| 150 kVAR | 14.5 % (14.5 %) | 1.42 | 5.0 % | 6.0 % | 1.03 |
| 231 kVAR | 96 % (175 %) | 6.8 | 34 % | 5.3 % | 1.03 |
| 300 kVAR | 20.6 % (20.7 %) | 1.57 | 6.6 % | 4.8 % | 1.02 |

> **How to read the large values.** The model is linear and the charger currents are prescribed. Above roughly
> 15–20 % `THD_V` a real bridge would react and a protection would trip. Read "the bank resonates", not "the voltage
> will be 55 %".

- **No useful plain bank is acceptable here.** From 5 to 300 kVAR, every size exceeds both 8 % `THD_V` and the
  1.30 current ratio of IEC 60831-1.
- **The AHF does not cure the resonance.** With 100 kVAR, `THD_V` is still 12 % with the filter running, because the
  bank also amplifies the background distortion and the filter residual. A real AHF could also become unstable on
  such a network; that is not modelled.
- **7 % detuning removes the problem.** The bank is tuned to 189 Hz (`h = 1/√0.07 = 3.78`) and is inductive
  above that. No impedance peak remains above h = 4, and `|Z_PCC|` stays below the bare source impedance from the
  5th up.
- **The peak moves, it does not vanish.** With 100 kVAR it sits at 179 Hz. That is harmless with balanced
  6-pulse loads, but a strong 3rd harmonic or interharmonics near 180 Hz would need checking.
- The reactor raises the capacitor voltage by 1/(1 − 0.07) = 1.075. Specify capacitors rated well above 400 V
  (440 V or more).
- Detuning is not a filter: at 100 kVAR `THD_V` is 6.5 %, and the chargers' own current distortion is unchanged.

---

## 3. Ten-year cost: 6-pulse + AHF against active front end

**All costs are indicative European / Moroccan industrial orders of magnitude, not quotes.** Each one is a
dataclass field in the script. Type B protection is included in both columns and cancels out.

| Assumption | 6-pulse + 200 A AHF | 12 AFE chargers |
|---|---|---|
| Extra investment | 27 k€ installed (22–32 k€) | 3 000 € per charger (2 000–4 500 €) |
| Maintenance | 2 % of the investment per year | same rule, 2 % |
| Converter losses | 2.5 % of rated kVA = 3.46 kW | 0.5 % of 572 kW = 2.86 kW |
| Network-path losses above a pure active current | 0.11 kW | 0.01 kW |
| Common | 10 years, 5 % real rate, 0.12 €/kWh, 2 500 full-load h/yr | same |

![Cost comparison](../figures/fig10_tco_ahf_vs_afe.png)

| Net present cost | 6-pulse + AHF | AFE |
|---|---:|---:|
| Type B protection (placeholder) | 6 000 € | 6 000 € |
| Investment | 27 000 € | 36 000 € |
| Maintenance | 4 170 € | 5 560 € |
| Energy losses | 8 283 € | 6 646 € |
| **Total** | **45 453 €** | **54 206 €** |

**Break-even AFE premium: ≈ 2 370 € per charger.** Below it the AFE is cheaper, above it the AHF is.

| One parameter at a time | Break-even, low → high |
|---|---:|
| AHF installed cost, 22 → 32 k€ | 1 951 → 2 785 € |
| AFE maintenance, 0 → 2 % of the premium | 2 734 → 2 368 € |
| AHF losses, 2 → 3 % | 2 252 → 2 484 € |
| AFE efficiency penalty, 0.4 → 0.6 % | 2 464 → 2 273 € |
| Full-load hours, 1 500 → 4 500 h/yr | 2 321 → 2 463 € |
| Tariff, 0.08 → 0.20 €/kWh | 2 329 → 2 447 € |
| Discount rate, 3 → 8 % | 2 379 → 2 355 € |

- **Hours and tariff hardly matter.** The two options lose almost the same power (3.6 against 2.9 kW), so energy
  cancels out of the comparison. **The decision is a comparison of two purchase prices**: get quotes.
- **No filter pays for itself on losses.** The harmonic `I²R` loss in `R_s` is only 155 W without a filter.
  The AHF consumes about twenty times more. It is bought for compliance, not for savings.

**What the comparison leaves out.** Partial-load and standby losses, spare parts and failures (one AHF is a single
point of failure, twelve AFEs are not), floor space, resale value, and transformer eddy losses (Q2). An AFE sold as
"`THD_I` < 5 %" has no guaranteed margin against the 5 % `TDD` limit: ask for the measured spectrum. Many recent DC
fast chargers already have an active rectifier, in which case there is no premium to pay.

---

## 4. Self-verification

At each run the script checks that: equation (2) matches the numerical impedance peak (error 0.02 %); the detuned
bank has no peak above h = 4 for 10–300 kVAR; the network without a bank reproduces the Part 1 PCC voltage;
`TDD = THD_I` at full demand and `TDD < THD_I` everywhere else; the net present cost at a zero discount rate equals
the plain sum; and both options cost the same at the break-even premium. These are checks of the numerics, **not a
validation against a real depot**.

---

## References

- **IEEE Std 519-2022** — Table 1 (voltage) and Table 2 (current, `TDD` referred to the maximum demand current `I_L`)
- **IEC 60831-1** — *Shunt power capacitors of the self-healing type for AC systems up to 1 000 V*: continuous
  operation at up to 1.30 times the rated current
- **EN 50160** — `THD_V ≤ 8 %` in LV
