# Part 2 — RCD "Blinding": The Physics of Magnetic Desensitisation Under Smooth DC Leakage

**Q1 Energy Portfolio — Power Quality & Harmonics in High-Power EV Depots**
ENSAM Meknès · Electromechanical & Industrial Digitalization

> **The failure mode in one sentence:** a Type A RCD subjected to more than a few milliamps of
> *smooth* DC residual current does not fail loudly — it silently re-rates itself upward, so a
> device stamped **30 mA** may need 50 mA, 100 mA or more to respond, while continuing to pass
> its own test button and a standard AC insulation/RCD tester.

---

## 1. Where does smooth DC leakage come from in an EV installation?

This is the question most treatments skip, and it determines which mitigation is appropriate.

### 1.1 Mode 3 (AC charging, IEC 61851-1)

In Mode 3 the EVSE (wallbox / depot AC post) only switches and meters **AC**. The AC/DC conversion
happens **inside the vehicle**, in the On-Board Charger (OBC). The DC leakage therefore originates in
equipment the installation designer does not control and cannot inspect:

| Source | Mechanism | Character |
|---|---|---|
| OBC DC output stage → chassis | Degraded insulation, condensation, ageing potting | **Smooth DC**, resistive |
| HV traction battery (400 / 800 V) → chassis | Insulation resistance of the pack, coolant ingress, ageing | **Smooth DC**, resistive |
| Single semiconductor failure in the OBC input bridge | One diode/IGBT open or short → half-wave rectification | **Pulsating DC** with a mean of `I_pk/π ≈ 0.318·I_pk` |
| PFC boost stage | Asymmetric switching, unbalanced boost inductors | **Smooth DC** superimposed on ripple |
| EMI Y-capacitors (line → PE) | Displacement current at 50 Hz and at `f_sw` | AC + HF — *not* DC, but consumes the same trip budget |

**This is precisely why IEC 62955 exists.** The EVSE cannot know what vehicle will plug in, so the
protection has to be specified for the worst credible vehicle, not the best.

### 1.2 Mode 4 (DC fast charging, IEC 61851-23)

Here the AC/DC conversion is *inside the charger*. The DC output side is normally an **IT (unearthed)**
system with an **Insulation Monitoring Device (IMD)** per IEC 61851-23 / IEC 61557-8, so the DC
architecture is different. But the **AC input** of the charger — a six-pulse or active front end — still
sits on the LV busbar behind an RCD, and DC-side insulation degradation can still couple a DC
component into the PE conductor through the internal AC/DC path. **The AC-side RCD selection problem
does not disappear at Mode 4; it just gets less attention.**

> **Scope bridge between Part 1 and Part 2.** Part 1 models a **Mode 4** depot: `12 × 60 kW` DC fast chargers
> (IEC 61851-23) with a galvanically isolated DC-DC output stage, so the vehicle side is an IT system
> supervised by an IMD, and a vehicle-side insulation fault does not return through the AC-side RCD. The
> **30 mA / IEC 62955 / BS 7671 Reg. 722.531.3.101** architecture discussed below governs **Mode 3** AC
> charging posts, where the vehicle's on-board charger is connected directly to the AC circuit. On **Mode 4 AC
> feeders** the same magnetics apply to faults on the rectifier side of the isolation barrier, but the
> device is normally a feeder-level **Type B RCD of higher rating, commonly 100–300 mA**, chosen for fault
> and fire protection and to ride through the standing leakage of the EMI filters. Many depots contain both
> modes on one busbar, which is where the aggregation rule of §6.1 matters most.

### 1.3 Order of magnitude

A single healthy vehicle typically leaks well under 1 mA DC. A degraded pack, or a depot with
**twelve Mode 3 posts on one busbar**, aggregates: leakage currents from parallel loads **add
arithmetically in the PE conductor**. This is the depot-specific trap — twelve vehicles each leaking a
"negligible" 1.5 mA present **18 mA of smooth DC** to a common upstream RCD.

---

## 2. How a Type A RCD actually senses residual current

```
                  summation current transformer (toroid)
                  ┌───────────────────────────────────┐
   L1 ────────────┼──────────────────────────────────┼──────▶  to load
   L2 ────────────┼──────────────────────────────────┼──────▶
   L3 ────────────┼──────────────────────────────────┼──────▶
   N  ────────────┼──────────────────────────────────┼──────▶
                  │   nanocrystalline / Mu-metal core │
                  │   µ_i ≈ 8·10⁴ … 1.5·10⁵           │
                  └────────────┬──────────────────────┘
                               │  N_s ≈ 1000 … 3000 turns
                               ▼
                     ┌──────────────────────┐
                     │ polarised relay      │──▶ trip
                     │ (permanent magnet)   │
                     └──────────────────────┘
   PE conductor passes OUTSIDE the window ── this is what makes it a residual sensor
```

The four (or two) live conductors pass through the window; the PE does **not**. The core therefore
sees the *vector sum*:

```
ī_Δ = ī_L1 + ī_L2 + ī_L3 + ī_N                                              (1)
```

which is zero in a healthy circuit and equal to the earth-leakage current otherwise. With a single
primary pass (`N_p = 1`), the magnetising field is

```
        N_p · i_Δ        i_Δ
H  =  ───────────  =  ───────                                               (2)
           l_e           l_e
```

`l_e = π·(OD+ID)/2` is the mean magnetic path length. For a representative 40 A RCD toroid
(OD 25 mm, ID 15 mm, height 10 mm): **`l_e = 62.8 mm`, `A_e = 37.5 mm²`**, giving

```
H  =  0.0159 A/m per milliamp of residual current
```

The geometric section is `10 mm × (25 − 15)/2 mm = 50 mm²`. A tape-wound nanocrystalline core is not solid
metal: with a ribbon stacking (fill) factor of **0.75**, `A_e = 50 mm² × 0.75 = 37.5 mm²`.

The secondary EMF that drives the trip mechanism is

```
              dΦ                    dB                          dH
e_s  =  −N_s ──── =  −N_s·A_e ·──── =  −N_s·A_e·µ₀·µ_Δ(H) ·────           (3)
              dt                    dt                          dt
```

**Equation (3) contains the whole story.** The output signal is proportional to `µ_Δ` — the
**incremental (small-signal) permeability at the operating point**, *not* the catalogue initial
permeability `µ_i`. Everything that follows is about what a DC bias does to `µ_Δ`.

---

## 3. The blinding mechanism, step by step

### Step 1 — DC produces a *constant* magnetising field; AC does not

Decompose the residual current as `i_Δ(t) = I_DC + √2·I_AC·cos(ω t)`. From (2):

```
H(t) = H_DC + H_AC,pk·cos(ω t)      with   H_DC = I_DC/l_e ,  H_AC,pk = √2·I_AC/l_e
```

An AC residual current makes the operating point swing *symmetrically about the origin* — the core
returns to `B ≈ 0` every half cycle. A **smooth DC residual current shifts the whole excursion off the
origin and keeps it there**, permanently, for as long as the vehicle is plugged in.

### Step 2 — The bias is large *relative to the signal you must detect*

Take the ratio of the two fields. The geometry cancels **exactly**:

```
        H_DC          I_DC
      ───────  =  ───────────                                               (4)
      H_AC,pk      √2 · I_Δn
```

This is a genuinely useful result: **the relative DC bias does not depend on core size — only on
the ratio of the DC leakage to the RCD's rated sensitivity.** How much trip signal is lost at a given bias then
depends on the core material and on the fault waveform; Step 5 computes it.

| `I_DC` | vs 10 mA RCD | vs **30 mA RCD** | vs 100 mA RCD | vs 300 mA RCD |
|---|---|---|---|---|
| 6 mA | 42.4 % | **14.1 %** | 4.2 % | 1.4 % |
| 10 mA | 70.7 % | 23.6 % | 7.1 % | 2.4 % |
| 30 mA | 212 % | **70.7 %** | 21.2 % | 7.1 % |
| 60 mA | 424 % | **141 %** | 42.4 % | 14.1 % |

Read the last row: at **60 mA of smooth DC on a 30 mA RCD, the DC field exceeds the entire AC
peak field.** The magnetising field never changes sign — the core is driven permanently from one side.

**Note the counter-intuitive consequence of (4): the more sensitive the RCD, the more vulnerable it is.**
A 10 mA RCD (used for medical locations, some socket circuits) is blinded by *one third* of the DC that
would give a 30 mA device the same relative bias. Fitting a more sensitive RCD to "be safer" around DC leakage makes things
worse, not better.

### Step 3 — The permeability collapses long before bulk saturation

Here is where most explanations become sloppy, so let us be precise.

**"Saturation" in the textbook sense — reaching `B_s ≈ 1.2 T` — requires far more current than 6 mA.**
For `B = µ₀·µ_i·H`:

| `µ_i` | `H` at `B_s = 1.2 T` | equivalent `I_DC` in the window |
|---|---|---|
| 50 000 | 19.1 A/m | ≈ 1 200 mA |
| 80 000 | 11.9 A/m | ≈ 750 mA |
| 150 000 | 6.4 A/m | ≈ 400 mA |

At `I_DC = 6 mA`, `H_DC = 0.0955 A/m` → `B_DC ≈ 9.6 mT` on an 80 000-µ core — **0.8 % of `B_s`**.
So *bulk* saturation is not the mechanism at 6 mA. What actually happens is subtler and more
important:

1. **Incremental permeability collapse (the dominant effect).** The `µ_i > 10⁵` figures quoted for
   nanocrystalline and Mu-metal cores are *initial* permeabilities, measured at vanishing field with the
   domain structure completely unpinned. In these materials, magnetisation near the origin proceeds
   almost entirely by **frictionless 180° domain-wall motion** — which is exactly why `µ_i` is so
   enormous. A small unidirectional field **displaces and pins the domain walls against their
   anisotropy barriers**, and the *reversible* mobility that remains for a superimposed AC excitation —
   the incremental permeability `µ_Δ = (1/µ₀)·(∂B/∂H)|_{H_DC}` — falls steeply within the first fraction
   of an A/m. A core selected *because* it is exquisitely soft is, for the same reason, exquisitely
   sensitive to DC bias. **Softness and DC immunity are directly opposed design objectives.**

2. **Asymmetric flux excursion.** With `H_DC ≠ 0`, the positive and negative half-cycles no longer
   produce equal `|ΔB|`. A voltage-independent RCD trips via a **permanent-magnet polarised relay**
   whose armature releases only when the flux change of the *correct polarity* delivers enough
   volt-seconds to overcome the holding magnet. The biased half-cycle is clipped, the volt-second
   product of the useful polarity drops, and the trip threshold rises.

3. **The specified fault waveform is already DC-biased.** A Type A is defined by its ability to trip on
   **pulsating DC** residual current. A half-wave rectified fault of peak `I_pk` carries a mean of
   `I_pk/π ≈ 0.318·I_pk` — the core is *already* biased by the fault waveform itself. Additional
   *smooth* DC stacks on top of a design margin that has already been partly consumed. **This, not
   `B_s`, is the origin of the 6 mA number.**

### Step 4 — The observable consequence

From (3), the trip signal is proportional to `µ_Δ`. For a *fixed* fault current it falls with `µ_Δ(H_DC)`:

```
     ΔB(I_DC)        µ_Δ(H_DC)
     ─────────   =   ──────────          at constant fault current              (5)
      ΔB(0)           µ_Δ(0)
```

It is tempting to conclude `I_trip,effective ∝ 1/µ_Δ`. **That overestimates the threshold for an AC fault**,
because `µ_Δ` is not constant: a larger AC fault swings the core back out of its biased region and recovers
permeability. The threshold has to be solved on the actual hysteresis loop, which is done next.

### Step 5 — Numerical check: hysteretic core model

[`src/rcd_magnetics_simulation.py`](../src/rcd_magnetics_simulation.py) integrates a **Jiles-Atherton**
hysteresis model on the toroid of §2 (`l_e = 62.83 mm`, `A_e = 37.5 mm²`). The nominal core has `B_s = 1.2 T`,
`H_c = 0.47 A/m`, `B_r/B_s = 0.60` and `µ_i ≈ 106 000`. For each `I_DC` the script finds the steady-state minor
loop, then solves for the fault current that restores the zero-bias flux swing of a 30 mA fault. A cycle's
rectified volt-seconds are `2·N_s·A_e·ΔB_pp`, so the flux-swing and volt-second criteria are the same.

![B(H) loops](../figures/fig5_rcd_bh_loops.png)

| `I_DC` | AC fault: swing kept | AC fault: `I_trip,eff` | Pulsating DC fault: swing kept | Pulsating DC fault: `I_trip,eff` |
|---:|---:|---:|---:|---:|
| 0 mA | 100 % | 30.0 mA | 100 % | 30.0 mA |
| **6 mA** | 96 % | **30.7 mA** (30.5–30.9) | 80 % | **37.4 mA** (35.5–39.7) |
| 30 mA | 38 % | 41.6 mA (39–43) | 41 % | 71.9 mA (58–109) |
| **48 mA** | 19 % | **52.6 mA** (49–54) | 28 % | **108.8 mA** (77–300) |
| 60 mA | 14 % | 60.3 mA (56–62) | 22 % | 144.9 mA (91 to > 700) |

*Thresholds in mA rms for a 30 mA RCD. The pulsating fault is half-wave rectified with the same polarity as
`I_DC`. Ranges: spread over six other materials that meet the same loop criteria.*

![Trip threshold](../figures/fig6_rcd_blinding_threshold.png)

What the numbers say:

- **At 6 mA the loss is modest**, and visible mainly on the pulsating fault: 20 % of the swing, against 4 % for
  AC. That is consistent with 6 mA being a *qualification* limit, not the point where protection disappears.
- **At 48 mA (twelve chargers at 4 mA) the AC swing has collapsed to 19 %.** Dividing by `µ_Δ` would predict
  157 mA; the solved threshold is **53 mA**. That is already above the ≈ 40 mA start of zone AC-4 (IEC 60479-1,
  curve c1) for exposures longer than about 3 s.
- **The pulsating fault is the dangerous case.** A same-polarity unipolar fault cannot pull the core back, so
  its threshold runs away: ≈ 110 mA at 48 mA of DC. For some admissible materials there is no trip at all below
  700 mA once `I_DC` reaches 60 mA.
- **Sensitivity.** For AC faults on the same core, more sensitive devices do blind earlier: a 50 % rise in
  threshold takes 17 mA of DC at 10 mA, 36 mA at 30 mA, and more than 100 mA at 100 mA — the trend of
  equation (4), but not strictly proportional. For **pulsating** faults the trend does not hold: the figures are
  10, 12 and 5 mA, because a 100 mA unipolar fault already works close to the knee without any bias.

**Limits of the model.** The Jiles-Atherton parameters are **representative** of a soft nanocrystalline toroid.
They were chosen on loop shape only and are not a fit to a manufacturer's core. The model is rate-independent
(no eddy currents) and ignores the relay mechanics and the secondary circuit. **Real, manufacturer-specific trip
curves depend on the ribbon anneal and on the relay.** Use these results for trends and orders of magnitude,
never as the trip current of a real device.

**The safety consequence.** The 30 mA threshold is chosen with reference to the body-current/time zones
of **IEC 60479-1**, to keep a shock event out of zone AC-4 (where ventricular fibrillation becomes
probable) for realistic disconnection times. A device that has silently re-rated itself to
50–100 mA or more no longer provides *additional protection against direct contact* in any
meaningful sense — while remaining fully compliant-looking on paper, in the consumer unit, with a green
flag showing.

---

## 4. Why the blinding is invisible to normal testing

This deserves its own section because it is what turns a technical curiosity into a real hazard.

| Test | What it actually does | Why it misses blinding |
|---|---|---|
| **Test button** | Injects an AC current through an internal resistor from line to the load side of the toroid | Purely AC; verifies the mechanism, **not** the sensitivity. Passes with a badly biased core. |
| **Standard RCD tester (AC ramp / `×1 I_Δn`)** | AC test current, EV usually **unplugged** during testing | The DC bias is *absent at the moment of test*. The device passes, then blinds again as soon as a vehicle connects. |
| **Insulation resistance test** | 500 V DC, circuit isolated | Measures insulation, not RCD sensitivity. Chargers are normally disconnected for this test. |
| **Visual inspection** | — | There is nothing to see. |

**The only reliable verification is a ramp test performed with a controlled smooth DC superimposed**, or
a DC-capable leakage clamp measurement on the PE conductor *while vehicles are charging at full power*.
Neither is in a routine periodic-inspection schedule.

> **Field practice takeaway:** on any depot commissioning, measure the PE conductor with a
> **true-DC-capable leakage clamp (Hall or fluxgate, not a plain CT clamp)** under full simultaneous
> charging load. A plain AC leakage clamp reads ~0 mA on a pure DC leakage and will tell you everything
> is fine.

---

## 5. How a Type B RCD solves it — by *weaponising* the same saturation

The elegant part: the DC-detection channel of a Type B RCD deliberately drives its core into deep
saturation and reads the *asymmetry*. This is a **fluxgate / magnetic modulator**.

```
   ┌──── CHANNEL 1: conventional Type A summation CT ─────────────────────┐
   │  passive, voltage-independent → AC + pulsating DC, 50/60 Hz          │
   └──────────────────────────────────────────────────────────────────────┘

   ┌──── CHANNEL 2: fluxgate DC sensor ──────────────────────────────────┐
   │                                                                      │
   │   auxiliary oscillator (kHz) drives an excitation winding that       │
   │   saturates a second core symmetrically, ±B_s, every half period.    │
   │                                                                      │
   │   I_DC = 0   →  saturation instants are symmetric                    │
   │                 → excitation current contains ODD harmonics only     │
   │                                                                      │
   │   I_DC ≠ 0   →  the DC MMF advances one saturation instant and       │
   │                 delays the other → the waveform loses half-wave      │
   │                 symmetry → EVEN harmonics appear                     │
   │                                                                      │
   │   Synchronous demodulation of the 2nd harmonic yields an output      │
   │   proportional to and signed with I_DC, resolving well below 1 mA.   │
   └──────────────────────────────────────────────────────────────────────┘
                    ▼
              OR-combined trip decision
```

The physics is worth stating plainly: **a signal that is invisible to a linear transformer becomes
visible the moment you make the transformer deliberately non-linear.** The DC breaks the half-wave
symmetry `f(t + T/2) = −f(t)`, and loss of half-wave symmetry is *exactly* the condition for even
harmonics to exist in a Fourier series. The 2nd-harmonic amplitude is the measurement.

The cost of this elegance: **Channel 2 needs an auxiliary supply.** A Type B RCD's DC function is
therefore *voltage-dependent* — which is why Type B devices are physically larger, carry electronics,
and must be specified with attention to their behaviour on loss of the auxiliary supply.

An **RDC-DD to IEC 62955** uses the same fluxgate principle, but as a dedicated, simplified, DC-only
detector with a single fixed threshold of 6 mA, built into the EVSE.

### 5.1 Numerical check: the second harmonic measures the DC

The same script drives the core at `2 kHz`, `18 A/m` peak (about 38 × `H_c`) and applies `scipy.fft` to the sense
voltage over an integer number of cycles, as in Part 1.

![Fluxgate](../figures/fig7_typeb_fluxgate.png)

| `I_DC` | −6 mA | 0 | 0.5 mA | 1 mA | 6 mA | 30 mA | 60 mA |
|---|---:|---:|---:|---:|---:|---:|---:|
| `e_2f` demodulated [mV rms, 20 turns] | −101.4 | 0 | 8.45 | 16.9 | 101.4 | 506.7 | 1012.3 |
| `e_2f / e_1f` | −1.03 % | 0 | 0.086 % | 0.17 % | 1.03 % | 5.14 % | 10.26 % |

- At `I_DC = 0` the even harmonics are at the numerical noise floor (below −300 dB): odd orders only.
- The output is **signed** (180° phase reversal for −6 mA) and **linear**: 16.9 mV/mA, within 0.04 % up to ±30 mA
  and 0.15 % at 60 mA. The same DC that costs channel 1 most of its signal is read directly by channel 2.
- This is an ideal, noise-free channel. In a real device the resolution is set by electronics noise, core
  asymmetry and temperature drift, and at 2 kHz eddy currents widen the loop.

---

## 6. Architecture comparison: Type A + RDC-DD vs Type B

| Criterion | **Type A + RDC-DD** | **Type B** |
|---|---|---|
| **Governing standard** | IEC 61008-1 / 61009-1 (Type A) **+** IEC 62955 (RDC-DD) | IEC 62423 (in addition to IEC 61008-1 / 61009-1) |
| **AC sinusoidal residual** | ✅ Type A channel | ✅ |
| **Pulsating DC residual** | ✅ Type A channel | ✅ |
| **Pulsating DC on smooth DC** | ✅ up to **6 mA** superimposed (IEC 61008-1 cl. 9.9.3) | ✅ full range |
| **Smooth DC residual** | ⚠️ **Detected and disconnected at ≥ 6 mA — not *measured* or *protected against* beyond that.** The RDC-DD's job is to remove the supply *before* the Type A is compromised. | ✅ **Trips on smooth DC as a protective function**, with a defined `I_Δn` |
| **Frequency range** | ≈ 50/60 Hz + pulsating DC | **Up to 1 000 Hz** (IEC 62423) — covers VSD and converter switching leakage |
| **DC detection principle** | Fluxgate module, single 6 mA threshold | Fluxgate / magnetic modulator channel with graded response |
| **Physical location** | RDC-DD is **inside the EVSE**; Type A in the distribution board | Single device in the distribution board (or as an RCBO) |
| **Auxiliary supply** | RDC-DD requires it (it is inside a powered appliance) | **Required** for the DC channel; AC/pulsating channel usually remains passive |
| **Behaviour on aux-supply loss** | EVSE de-energises → intrinsically safe | Device-dependent — **check the datasheet.** Some Type B units trip on aux loss, others only inhibit the DC function |
| **What happens above 6 mA DC** | RDC-DD **opens the contactor / stops the charging session**. Protection is preserved by *removing the source*. | Type B **trips on the DC fault itself**. Protection is preserved by *detecting the fault*. |
| **Relative cost (device)** | ~1× (Type A) + a small RDC-DD premium, usually already in the EVSE price | Typically **5–10×** the cost of an equivalent Type A |
| **DIN width** | Type A 2/4 modules | Type B commonly 4–6 modules — **check the board schedule before specifying** |
| **Retrofit to existing board** | ✅ Easy *if* the EVSE is RDC-DD equipped | ⚠️ May not physically fit an existing consumer unit |
| **Protects non-EV circuits on the same RCD** | ❌ **No.** The RDC-DD is inside one charger and only protects against that charger's DC. | ✅ Yes — protection is at the board and covers everything downstream |
| **Depot with many chargers on one busbar** | ⚠️ Weak point: each RDC-DD sees only its own charger, but the **upstream Type A sees the arithmetic sum** of all chargers' sub-6 mA leakage | ✅ Robust — the DC channel measures the true summed residual |
| **BS 7671 / IEC 60364-7-722 acceptance** | ✅ Accepted route | ✅ Accepted route |

### 6.1 The `R_sce`-of-safety: the depot aggregation trap

The single most important line in the table above is the second-to-last row.

An RDC-DD guarantees that **one charger** contributes less than 6 mA of smooth DC. It says nothing
about **twelve Mode 3 chargers on one busbar**. Leakage currents in the PE conductor sum arithmetically. Twelve
compliant chargers each sitting at a perfectly legal 4 mA present **48 mA of smooth DC** to any shared
upstream 30 mA Type A RCD — eight times its 6 mA qualification limit, and **113 % of the peak AC field** it is
supposed to be sensing: by equation (4), `48 / (√2 × 30) = 113.1 %`. In the model of §3 Step 5 the effective trip
current becomes ≈ 53 mA for an AC fault and ≈ 110 mA for a pulsating one.

```
    ┌──────────────────────────────────────────────────────────────┐
    │  RULE:  every RCD in series with a potential smooth-DC        │
    │  source must itself be DC-tolerant — not just the one         │
    │  nearest the charger.  A Type B downstream does NOT protect   │
    │  a Type A upstream: operational (non-fault) DC leakage flows  │
    │  through both, continuously, whenever a vehicle is plugged in.│
    └──────────────────────────────────────────────────────────────┘
```

### 6.2 Selection guidance

| Situation | Recommended architecture |
|---|---|
| Single domestic wallbox, EVSE certified with integral RDC-DD | Type A + RDC-DD — the economical, standards-compliant route |
| Single wallbox, EVSE with **no** documented RDC-DD | **Type B** |
| Any RCD **shared** between an EV circuit and other circuits | **Type B** |
| **Depot / multiple chargers on a common upstream RCD** | **Type B on the common upstream device**, regardless of what each charger contains |
| Circuit also feeding a VSD or frequency converter | **Type B** (Type F only tolerates 10 mA and only handles composite mixed-frequency residuals up to ~1 kHz on single-phase drive circuits) |
| Any three-phase charger | **Type B** — Type F is defined for single-phase applications |

### 6.3 A note on Type F and "Type EV"

- **Type F** (IEC 62423) extends Type A to composite mixed-frequency residual currents from
  **single-phase** frequency converters, and tolerates smooth DC up to **10 mA** rather than 6 mA. It is
  *not* a substitute for Type B on a three-phase EV circuit.
- **"Type EV"** devices integrate the Type A function and the 6 mA smooth-DC detection into a single
  DIN-rail unit. Functionally this is the Type A + RDC-DD architecture in one enclosure — it carries the
  same aggregation caveat of §6.1.

---

## 7. Where this intersects with Part 1 (harmonics)

The two halves of this study are not independent, and the connection is the part that gets missed:

1. **The same converter creates both problems.** The rectifier front end that injects 5th/7th/11th/13th
   harmonics into the phase conductors is the same stage whose DC bus leaks smooth DC into the PE.

2. **High-frequency leakage consumes the RCD's trip budget.** The EMI Y-capacitors and the
   common-mode `dv/dt` of the converter push a continuous HF leakage current — often 2–5 mA per
   charger — through the same toroid. That current is *not* a fault, but it sits on top of the trip
   threshold. Combine it with smooth DC bias, and nuisance tripping and blinding become two ends of the
   same margin problem.

3. **The front-end choice pulls AHF sizing and RCD selection in opposite directions.** An **active front end
   (AFE)** charger with `THD_I < 5 %` drastically cuts the low-frequency harmonics, and with them the AHF
   rating. **It does not reduce earth leakage.** An AFE switches at 10–50 kHz with a higher `dv/dt` and usually
   needs larger EMI Y-capacitors, so its **high-frequency common-mode earth leakage is typically higher**
   than that of a diode front end. This reinforces the need for **Type B / HF-tolerant RCDs**, and for a check of
   the standing leakage per feeder. Better chargers are often cheaper than mitigating worse ones, but
   the comparison to put in front of the client is (AHF capex + losses) vs. (AFE price premium), with
   **Type B protection in both columns**.

---

## 8. Summary — the five things to remember

1. The relative bias is **`I_DC / (√2·I_Δn)`** — geometry-independent, and *worse* for more sensitive RCDs.
   In the core model, 48 mA of DC moves a 30 mA device to ≈ 53 mA (AC fault) or ≈ 110 mA (pulsating DC fault).
2. At 6 mA the mechanism is **incremental permeability collapse and flux asymmetry**, not bulk
   saturation to `B_s` (which needs several hundred mA). The 6 mA figure comes from the **qualification
   margin** of IEC 61008-1 cl. 9.9.3, where a Type A must still trip with 6 mA of smooth DC superimposed.
3. The failure is **silent**: the test button and a standard AC RCD tester both pass a blinded device.
4. A Type B's fluxgate channel **exploits** saturation — DC breaks half-wave symmetry, which creates
   even harmonics, which are what the device measures.
5. On a depot, **leakage sums arithmetically in the PE**. Per-charger RDC-DDs do not protect a shared
   upstream Type A. Specify **Type B upstream**.

---

## References

- **IEC 61008-1** — *Residual current operated circuit-breakers without integral overcurrent protection (RCCBs) — Part 1: General rules*. Clause 9.9.3: Type A verification with superimposed smooth DC up to 6 mA.
- **IEC 61009-1** — *Residual current operated circuit-breakers with integral overcurrent protection (RCBOs)*
- **IEC 62423** — *Type F and Type B residual current operated circuit-breakers…* (defines Type B: residual DC and residual AC up to 1 000 Hz; Type F: 10 mA smooth DC tolerance)
- **IEC 62955** — *Residual direct current detecting device (RDC-DD) to be used for mode 3 charging of electric vehicles*. 6 mA smooth-DC threshold, chosen specifically so as not to impair an upstream Type A or Type F RCD.
- **IEC 60364-7-722** — *Low-voltage electrical installations — Requirements for special installations or locations: supplies for electric vehicles*
- **BS 7671:2018 + Amendments, Section 722**, Regulation **722.531.3.101** — each charging point individually protected by a 30 mA RCD of Type A, F or B; where DC fault current > 6 mA can occur, appropriate measures (Type B, or Type A + RDC-DD) are required
- **IEC 61851-1 / -23** — *Electric vehicle conductive charging system* (Mode 3 / Mode 4 architectures, DC-side IT system and IMD)
- **IEC 60479-1** — *Effects of current on human beings and livestock* (body-current/time zones underlying the 30 mA choice)
- **IEC 61557-8** — *Insulation monitoring devices for IT systems*
