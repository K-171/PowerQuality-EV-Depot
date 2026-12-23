# Part 1 — Mathematical Model, Derivations and Simulation Build Guide

**Q1 Energy Portfolio — Power Quality & Harmonics in High-Power EV Depots**
ENSAM Meknès · Electromechanical & Industrial Digitalization

---

## 1. The physical problem in one paragraph

A three-phase AC/DC fast charger presents a **six-pulse diode or active rectifier** to the grid. Its
input current is not a sinusoid: it is drawn in conduction blocks synchronised with the line-to-line
voltage envelope. Because the load is balanced and three-wire, triplen harmonics (3, 9, 15…) cancel
in the delta/zero-sequence path and the **characteristic orders are `h = 6k ± 1` — 5, 7, 11, 13, 17,
19, 23, 25**. The 5th and 11th are *negative-sequence*, the 7th and 13th are *positive-sequence* —
which is why the 5th and 11th are the ones that heat motors and torque-pulse machines elsewhere on
the busbar. These currents are a symptom. The *problem* is the **voltage** they create by flowing
through the source impedance, because every other user on the Point of Common Coupling (PCC) is
forced to accept that distorted voltage.

---

## 2. Fourier decomposition and rms — the foundation

Any periodic current of period `T = 1/f₁` that satisfies the Dirichlet conditions expands as

```
                    ∞
i(t) = I₀  +   Σ   √2 · I_h · cos( h·ω₁·t + φ_h )          ω₁ = 2π f₁
                   h=1
```

where `I_h` is the **rms** magnitude of order `h` (hence the `√2` converting to peak) and `φ_h` its
phase. In phasor form, `Ī_h = I_h · e^{jφ_h}`.

### 2.1 Parseval / orthogonality → total rms

Over one period, harmonics of different order are orthogonal:

```
 1  T
 ─ ∫  cos(hω₁t + φ_h)·cos(kω₁t + φ_k) dt  =  0        for h ≠ k
 T  0                                     =  ½·cos(φ_h − φ_k)   for h = k
```

Squaring the series and integrating, every cross-term vanishes and each squared term contributes
`(√2 I_h)² · ½ = I_h²`. Therefore

```
          ┌──────────────────────
I_rms  =  │ I₀² + Σ_{h≥1} I_h²                                              (1)
          └──────────────────────
```

**This single result is why THD matters commercially**: cables, transformers and busbars are sized on
`I_rms`, but the *useful* power is carried almost entirely by `I₁`. Harmonics are pure loss.

### 2.2 THD referred to the fundamental (THD_F)

```
              ┌────────────
              │ Σ_{h≥2} I_h²
THD_I,F  =    └────────────        × 100 %                                  (2)
                   I₁
```

This is the IEEE 519 definition and what virtually every power-quality analyser displays. Identically
for voltage:

```
              ┌────────────
              │ Σ_{h≥2} V_h²
THD_V,F  =    └────────────        × 100 %                                  (3)
                   V₁
```

### 2.3 THD referred to total rms (THD_R) — and the exact conversion

Some IEC documents and older instruments normalise to `I_rms` instead (the "distortion factor"):

```
THD_I,R  =  √(Σ_{h≥2} I_h²) / I_rms
```

From (1) with `I₀ = 0`, `I_rms² = I₁²(1 + THD_F²)`, hence the **exact** conversion

```
              THD_F                              THD_R
THD_R  =  ─────────────         ⇔     THD_F = ─────────────                 (4)
          √(1 + THD_F²)                        √(1 − THD_R²)
```

> **Worked check (this project):** `THD_F = 18.8897 %` → `THD_R = 18.8897/√(1+0.188897²) = 18.5614 %`.
> The simulation returns exactly `18.5614 %`. At 19 % the two definitions already differ by 0.33
> percentage points — enough to argue about on a compliance report. **Always state which one you used.**

### 2.4 Corollary: the true power factor ceiling

With a (nearly) sinusoidal voltage, only the fundamental current carries active power:

```
P = 3·V₁·I₁·cos φ₁          S = 3·V₁·I_rms
```

```
        P        I₁                     cos φ₁
PF  =  ─── =  ────── · cos φ₁  =  ─────────────────  =  μ · cos φ₁          (5)
        S      I_rms               √(1 + THD_F²)
```

`μ = 1/√(1+THD_F²)` is the **distortion factor**, `cos φ₁` the **displacement factor**.

> **Worked check:** at `THD_I = 18.89 %`, `μ = 0.98262`. Even a charger with *perfect* unity
> displacement power factor can never exceed **PF = 0.983** at the meter. This is the number to put in
> front of a facilities manager who is being billed on kVA.

---

## 3. From harmonic current to PCC voltage distortion

### 3.1 Thévenin model of the PCC

The upstream network (MV grid + distribution transformer + LV feeder) reduces, per phase and per
harmonic, to an EMF `Ē_h` behind a series impedance:

```
 Ē_h    Z_s(h) = R_s + j·h·ω₁·L_s
  ●───────[ R_s ]───[ j·h·ω₁·L_s ]───●  PCC  ───▶ Ī_h  (non-linear load)
                                      │
                                     (other users on the bus)
```

Applying superposition at each harmonic frequency:

```
V̄_PCC,h  =  Ē_h  −  Z_s(h) · Ī_h                                           (6)
```

Two distinct contributions:

* `Ē_h` — **background distortion imported from the utility**. The depot did not create it, and *a filter that
  compensates the load current cannot remove it*. It is the level THD_V tends to as the filter improves.
* `Z_s(h)·Ī_h` — **self-generated distortion**. This is the part an AHF attacks.

For an ideal source (`Ē_h = 0` for `h ≥ 2`), substituting (6) into (3):

```
                ┌──────────────────────────────
                │ Σ_{h≥2} |R_s + j·h·ω₁·L_s|² · I_h²
THD_V  =        └──────────────────────────────      × 100 %                (7)
                            V₁
```

`V₁` here is the actual fundamental at the PCC, `|V_PCC,1|` = 227.1 V in this study (230.9 V nominal less
the drop across `Z_s`). The same normalisation is used for every THD_V in this repository.

### 3.2 The engineer's closed form — why THD_V is an `h²`-weighted problem

In any real LV network `h·ω₁·L_s ≫ R_s` for `h ≥ 5`, so `|Z_s(h)| ≈ h·ω₁·L_s = h·|Z_s(1)|`.
The fundamental short-circuit current at the PCC is `I_sc = V₁/|Z_s(1)|`, giving `|Z_s(1)| = V₁/I_sc`
and therefore `V_h/V₁ ≈ h·I_h/I_sc`. Substituting into (3):

```
                 1     ┌──────────────────           I₁    ┌────────────────────
THD_V   ≈       ───    │ Σ_{h≥2} h²·I_h²    =       ───    │ Σ_{h≥2} h²·(I_h/I₁)²
                I_sc   └──────────────────           I_sc  └────────────────────
```

Introducing the **short-circuit ratio** `R_sce = S_sc / S_load = I_sc / I₁`:

```
          ┌─────────────────────────────┐
          │             K_v             │          ┌────────────────────
          │  THD_V  ≈  ───────    with  │  K_v  =  │ Σ_{h≥2} h² · (I_h/I₁)²    (8)
          │             R_sce           │          └────────────────────
          └─────────────────────────────┘
```

`K_v` is a **pure signature of the load**, independent of the network. (It is written `K_v`, for *voltage*,
to keep it distinct from the IEEE C57.110 transformer K-factor used in Q2.) `R_sce` is a **pure signature of
the network**, independent of the load. Equation (8) cleanly separates the two and is the fastest
feasibility test you can run on a depot before touching a simulator.

> **Worked check (this project):** `K_v = 1.2866`, `I_sc = 16 175 A`, `I₁ = 850 A` → `R_sce = 19.03`.
> Closed form: `THD_V ≈ 1.2866/19.03 = 6.76 %`. Exact solution of (7): **6.81 %**. Error −0.7 %.
>
> **Read (8) carefully.** The 13th harmonic, at only 3.2 % of `I₁`, contributes `13²×0.032² = 0.173` to
> `K_v²` — 29 % of the contribution of the 5th (`0.601`) despite being **5× smaller in current**. In volts,
> `V₁₃` is 54 % of `V₅`. *A THD_I specification alone does not protect you.* This is exactly why IEEE 519
> tabulates individual-order current limits (`h<11`, `11≤h<17`, `17≤h<23`, `23≤h<35`, `h≥35`) that
> tighten with order, rather than a single THD number.

---

## 4. Active Harmonic Filter: the cancellation algebra

### 4.1 Ideal shunt injection

The AHF is a current-controlled VSI in **shunt** at the PCC. KCL at the injection node:

```
ī_grid(t) = ī_load(t) + ī_AHF(t)
```

Ideally `ī_AHF(t) = −Σ_{h≥2} √2 I_h cos(hω₁t + φ_h)` — an exact phase-opposed replica of the load's
harmonic content, with the fundamental deliberately excluded (an AHF must never source or sink
fundamental active power beyond its own losses).

### 4.2 Real injection: the two error terms that actually decide performance

No converter reproduces `−Ī_h` exactly. The model represents a **selective
multi-resonant PR / SRF harmonic controller** — the one built in §6, Step 4 — for which two physically
distinct error terms remain:

| Mechanism | Symbol | Origin |
|---|---|---|
| High-frequency magnitude roll-off (finite bandwidth) | `g_h` | current regulator + LCL output filter |
| Residual (causal) transport delay `i(t − T_d)` | `θ_h` | harmonic extraction window, ADC → DSP compute, PWM update, dead-time |

Model:

```
Ī_AHF,h = − g_h · e^{−jθ_h} · Ī_load,h
```

with, for a roll-off of corner frequency `f_bw` and a residual uncompensated delay `T_d`:

```
        1
g_h = ────────────────                θ_h = h·ω₁·T_d                        (9)
      √(1 + (h·f₁/f_bw)²)
```

> **Why there is no loop phase lag in (9).** A resonant pole at `h·ω₁` gives the loop a very high gain at
> exactly that order, which drives the steady-state loop phase error there to zero. Only the causal delay
> `e^{−jh·ω₁·T_d}` and the magnitude `g_h` survive. A *broadband first-order loop* `1/(1 + j·h·f₁/f_bw)`
> has the same `g_h` but also lags by `atan(h·f₁/f_bw)`: at low frequency a group delay of
> `1/(2π·f_bw)` ≈ **80 µs** for `f_bw = 2 kHz`, which is more than the 60 µs transport delay. With such a
> loop the bandwidth, not the delay, would be the main limitation, and the conclusions of §4.3 would not hold.

The current the grid actually sees is therefore

```
Ī_grid,h = Ī_load,h · ( 1 − g_h·e^{−jθ_h} )
```

and the **attenuation of order h** is

```
          |Ī_grid,h|
A(h)  =  ───────────  =  | 1 − g_h·e^{−jθ_h} | =  √( 1 − 2·g_h·cos θ_h + g_h² )   (10)
          |Ī_load,h|
```

### 4.3 The key result: delay alone imposes a 6 dB/octave penalty

Set `g_h = 1` (a *perfect-gain* filter) in (10). Using `1 − e^{−jθ} = 2j·sin(θ/2)·e^{−jθ/2}`:

```
A(h) |_{g=1}  =  2·|sin(θ_h/2)|  ≈  θ_h  =  h·ω₁·T_d      for θ_h ≪ 1       (11)
```

```
          ┌───────────────────────────────────────────────────────────┐
          │  Residual harmonic content grows LINEARLY with order h,   │
          │  even for an AHF with perfect gain, purely because of      │
          │  control delay.  → +6 dB of residual per doubling of h.    │
          └───────────────────────────────────────────────────────────┘
```

**This is the single most useful thing to understand about AHF sizing.** It explains why every
manufacturer's datasheet quotes excellent 5th-harmonic performance and goes quiet about the 23rd, and
why a "98 % cancellation" claim is meaningless without stating the order.

> **Worked check (`T_d = 60 µs`, `f_bw = 2 kHz`):**
>
> | h | `θ_h` [rad] | `2·sin(θ_h/2)` (delay only) | `A(h)` exact, eq. (10) | `A(h)` [dB] |
> |---|---|---|---|---|
> | 5  | 0.0943 | 0.0942 | 0.0942 | −20.5 |
> | 7  | 0.1320 | 0.1319 | 0.1317 | −17.6 |
> | 11 | 0.2074 | 0.2070 | 0.2064 | −13.7 |
> | 13 | 0.2450 | 0.2444 | 0.2434 | −12.3 |
> | 25 | 0.4712 | 0.4669 | 0.4560 | −6.8 |
>
> In this selective-controller model the delay term dominates the roll-off term at every order — the linear
> approximation (11) is within 2 % up to the 13th. Halving `T_d` (better predictive control) buys 5.9 dB on
> the 5th, 5.5 dB on the 13th and 4.7 dB on the 25th, where `g_h` starts to matter; doubling `f_bw` buys
> less than 0.1 dB at any order.

### 4.4 AHF sizing

The converter must supply the full rms of everything it cancels:

```
I_AHF,rms = √( Σ_{h≥2} g_h²·I_h² )        →  158.4 A rms in this study
```

Sized at 200 A → 79 % loading. **Never size an AHF at 100 %**: the margin covers the
uncertainty of the load spectrum, and headroom is what preserves the phase margin of the current loop. Full load is
the sizing case: when chargers taper, the harmonic *ratio* rises but the harmonic amperes fall
([`docs/04`](04_sensitivity_resonance_tco.md) §1).

---

## 5. Results of the reference case

System: 400 V, 850 A fundamental (≈ 589 kVA), `R_s = 2.0 mΩ`, `L_s = 45 µH` (MV grid +
1000 kVA / 6 % transformer + ~30 m LV feeder; the transformer alone is about 9.6 mΩ / 30.5 µH), `R_sce = 19`.

Utility background distortion, open-circuit THD_V = 1.93 % (phases are cosine-referenced to `E₁`):

| h | 5 | 7 | 11 | 13 | 17 | 19 |
|---|---|---|---|---|---|---|
| `E_h/E₁` | 1.5 % | 1.0 % | 0.5 % | 0.4 % | 0.20 % | 0.15 % |
| phase | 35° | −120° | 80° | −60° | 10° | 150° |

**Displacement.** `I₁` is set 12° behind `E₁`. Since `V_PCC,1` itself lags `E₁` by 2.88°, `I₁` lags the PCC
voltage by 9.12°: `cos φ₁ = 0.987` lagging, as expected of a diode front end with a 3 % reactor. The whole
current block is delayed in time, so order `h` is delayed by `h·12°`: `φ_h = {180° for 6k−1, 0° for 6k+1} − 12°·h`.
The displacement changes no current metric, but it does move THD_V slightly through the phasor sum with the
background: with `I₁` only 7° behind `E₁` (`cos φ₁ = 0.998`) the unmitigated value would be 8.30 % instead
of 7.92 %. **The unmitigated case sits on the 8 % limit, not safely on either side of it.**

| Metric | AHF off | AHF on | Reduction |
|---|---|---|---|
| **THD_I** (ref. fundamental) | **18.89 %** | **2.41 %** | −87.2 % |
| THD_I (ref. total rms) | 18.56 % | 2.41 % | −87.0 % |
| **THD_V @ PCC** | **7.92 %** | **2.68 %** | −66.2 % |
| THD_V self-generated (clean supply, `E_h = 0`) | 6.81 % | 1.36 % | −80.0 % |
| rms current | 865.0 A | 850.2 A | −1.7 % |
| Peak current | 1109 A | 1202 A | — |
| Crest factor | 1.282 | 1.413 | → √2 |
| Power factor `μ·cos φ₁` | 0.970 | 0.987 | — |

**Voltage limits at the PCC** (% of `V₁`):

| Criterion | Limit | AHF off | AHF on |
|---|---:|---|---|
| Project target, THD_V | ≤ 3.0 | 7.92 **FAIL** | 2.68 **PASS** |
| IEEE 519-2022 Table 1 (`V ≤ 1.0 kV`), THD_V | ≤ 8.0 | 7.92 PASS (no margin) | 2.68 PASS |
| IEEE 519-2022 Table 1, any individual `V_h` | ≤ 5.0 | 5.62 (`V₅`) **FAIL** | 1.66 PASS |
| EN 50160 LV, THD_V | ≤ 8.0 | 7.92 PASS (no margin) | 2.68 PASS |
| EN 50160, `V₅` | ≤ 6.0 | 5.62 PASS | 1.66 PASS |
| EN 50160, `V₇` | ≤ 5.0 | 3.97 PASS | 1.42 PASS |
| EN 50160, `V₁₁` | ≤ 3.5 | 2.38 PASS | 0.96 PASS |
| EN 50160, `V₁₃` | ≤ 3.0 | 1.80 PASS | 0.52 PASS |

EN 50160 limits apply to **95 % of the 10-minute mean rms values over one week**. The table compares one
steady-state operating point with them; a site assessment needs the week-long measurement.

**Current limits, IEEE 519-2022 Table 2, `I_sc/I_L < 20`** (% of `I_L`). `I_L` is the maximum demand load
current; it is taken here as `I_L = I₁` at rated depot load, so **TDD = THD_I**:

| Band | Limit | AHF off | AHF on |
|---|---:|---|---|
| TDD | ≤ 5.0 | 18.89 **FAIL** | 2.41 PASS |
| `h < 11` | ≤ 4.0 | 15.50 **FAIL** | 1.46 PASS |
| `11 ≤ h < 17` | ≤ 2.0 | 4.50 **FAIL** | 0.93 PASS |
| `17 ≤ h < 23` | ≤ 1.5 | 1.90 **FAIL** | 0.60 PASS |
| `23 ≤ h < 35` | ≤ 0.6 | 0.90 **FAIL** | 0.38 PASS |

The limits are applied at the LV busbar studied here. For a depot with its own MV/LV transformer the
contractual PCC may be on the MV side, where other limits and another `I_sc` apply.

**The honest caveat, and the most valuable line in this study:** the MV supply alone brings **1.93 %**
background distortion. With a perfectly clean supply (`E_h = 0` for `h ≥ 2`) the same filtered depot would
reach **1.36 %**; with both present the total is 2.68 %. These do not combine in quadrature
(`√(1.93² + 1.36²) = 2.36 %`), because (6) is a **complex phasor sum** at each order:
`|Ē_h − Z_s·Ī_h|² = |Ē_h|² + |Z_s·Ī_h|² − 2·Re(Ē_h·(Z_s·Ī_h)*)`. The cross-term can help or hurt.
Self-generated distortion must therefore be computed with a clean supply, never by subtraction.

As a load-current filter improves, THD_V tends to the background level. **If the utility background were
3 %, even perfect load compensation would leave the PCC at about 3 %.** Always measure the background
*before* writing an AHF specification.

The crest factor moving from 1.282 → 1.413 is a useful independent sanity check: a flat-topped
six-pulse waveform has CF < √2, and a pure sinusoid has CF = √2 exactly.

---

## 6. Building the model in MATLAB / Simulink (Simscape Electrical)

> Written for R2021b and later; this build has not been run as part of the repository. Blocks are in **Simscape ▸ Electrical ▸ Specialized Power Systems**.

### Step 0 — Solver and global settings

1. New model → **Simulation ▸ Model Settings ▸ Solver**: `ode23tb (stiff/TR-BDF2)`, variable-step,
   **Max step size = 1e-5**, Relative tolerance `1e-4`.
2. Drop a **powergui** block. Open it → **Continuous**. *(Switch to Discrete, Ts = 5 µs, only once the
   circuit works — discretisation of a stiff AHF loop hides convergence bugs.)*
3. Model → Simulation stop time `0.4 s` (allows ≥ 2 settling cycles before the 0.2 s measurement window).

### Step 1 — Grid source

4. **Three-Phase Source** (`Three-Phase Programmable Voltage Source` if you want to inject background
   distortion).
   - Phase-to-phase rms: `400`, Frequency `50`, Phase of phase A `0`.
   - Internal connection: `Yg`.
   - **Specify impedance using short-circuit level**: check it → `Sc level = 11.2e6 VA`, `Base voltage 400`,
     `X/R = 7.1`. *(Equivalent to `R_s = 2 mΩ`, `L_s = 45 µH`. Verify: `X₁ = 2π·50·45e-6 = 14.14 mΩ`,
     `X/R = 14.14/2.0 = 7.07`.)*
   - To reproduce the background distortion, inject all six orders: 5 (1.5 %), 7 (1.0 %), 11 (0.5 %),
     13 (0.4 %), 17 (0.20 %), 19 (0.15 %), with the phases listed in §5. The *Programmable* source offers
     only two harmonic slots (A and B), so use one **Controlled Voltage Source** per phase, fed by a sum of
     sine waves, followed by a **Three-Phase Series RLC Branch** `R = 2 mΩ`, `L = 45 µH`.

### Step 2 — PCC busbar and metering

5. **Three-Phase V-I Measurement** block immediately downstream of the source. Label it `PCC`.
   Set both *Voltage measurement* = `phase-to-ground` and *Current measurement* = `yes`, output
   in **SI units** (not pu — pu will silently confuse your THD normalisation).
6. Fan out from the measurement to three branches: **load**, **AHF**, and (optionally) a linear load.

### Step 3 — Non-linear load (the charger front end)

Two options, in increasing order of fidelity:

**Option A — Harmonic current source (fast, deterministic, ideal for validating THD math).**

7. Three **Controlled Current Source** blocks (one per phase), each fed by a Simulink signal
   `Σ √2·I_h·cos(h·ω₁·t + φ_h − h·(k−1)·2π/3)`, `k = 1, 2, 3`, built from **Sine Wave** blocks + a **Sum**.
   **The factor `h` in the phase shift is essential**: it is what makes orders 5, 11, 17, 23 negative-sequence.
   Without it every order becomes positive-sequence. Use `I₁ = 850` and

   | h | 1 | 5 | 7 | 11 | 13 | 17 | 19 | 23 | 25 |
   |---|---|---|---|---|---|---|---|---|---|
   | `I_h/I₁` | 1 | 0.155 | 0.089 | 0.045 | 0.032 | 0.019 | 0.014 | 0.009 | 0.007 |
   | `φ_h` | −12° | 120° | −84° | 48° | −156° | −24° | 132° | −96° | 60° |

   These are the 180°/0° signs of the 120°-conduction expansion, each delayed by `12°·h`. Do not set all
   phases to zero: the waveform would be physically impossible.

   **Reference alignment (−90°).** These phases are *cosine*-referenced to `E₁`. Simscape's `Three-Phase
   Source` is *sine*-referenced: with *Phase of phase A* = 0° it produces `sin ω₁t = cos(ω₁t − 90°)`, i.e. it
   lags the Python reference by 90°. Either set *Phase of phase A* = **+90°**, or keep 0° and replace `φ_h`
   by `φ_h − h·90°` (background phases included). The **Sine Wave** block is also a sine: enter
   its phase as `φ_h + 90° − h·(k−1)·120°`.
   → With the clean or six-order source this reproduces the Python model and is the right first step: if
   Simulink and Python disagree here, the error is in your setup, not your physics.

**Option B — Actual six-pulse rectifier (physically faithful, needed for realistic dynamics).**

8. **Universal Bridge**: 3 arms, `Diodes`, snubber `Rs = 1e5 Ω`, `Cs = inf`.
9. AC side: **Three-Phase Series RLC Branch** in series as the line reactor. For 3 % impedance on a
   590 kVA base: `Z_base = 400²/590e3 = 0.271 Ω` → `Z_reactor = 8.14 mΩ` → `L = 8.14e-3/(2π·50) = 25.9 µH`.
   Set branch type `L`, `L = 25.9e-6 H`.
10. DC side: **Series RLC Branch** `L = 2 mH` (DC choke) then a parallel `C = 4700 µF` and a resistive
    load `R = V_dc²/P`. With `V_dc ≈ 1.35·400 = 540 V` and `P = 580 kW` → `R = 540²/580e3 = 0.503 Ω`.
11. Verify: the input current should show **flat-topped conduction blocks** (the 2 mH choke smooths out the two
    humps per half-cycle of a choke-less bridge). Tune `R` until `I₁ ≈ 850 A`: the LTspice version in §7.2 needs
    `R ≈ 0.46 Ω`. Expect THD_I ≈ 22 %, not 18.9 % — this circuit has its own spectrum.

### Step 4 — Active Harmonic Filter

12. **Universal Bridge**: 3 arms, `IGBT/Diodes`, `Ron = 1e-3`, forward voltage `1 V`, snubbers as above.
13. DC bus: **Series RLC Branch** `C = 10 mF`, initial voltage `750 V` (rule of thumb: `V_dc ≥ 1.6·U_LL`
    to retain current-slope authority — at 400 V take 700–800 V).
14. AC coupling: **LCL filter** — converter side `L₁ = 150 µH`, shunt `C_f = 30 µF` with damping
    `R_d = 1/(3·2π·f_res·C_f)`, grid side `L₂ = 50 µH`. Check `f_res = (1/2π)·√((L₁+L₂)/(L₁·L₂·C_f))`
    sits comfortably between `10·f₁` and `f_sw/2`.
15. **Harmonic extraction** — the heart of the controller. Two workable approaches:
    - *p–q instantaneous power theory*: **abc→αβ (Clarke)** → compute `p = v_α i_α + v_β i_β`,
      `q = v_α i_β − v_β i_α` → high-pass each at 25 Hz (2nd-order Butterworth) to isolate the
      oscillating components `p̃, q̃` → invert to get the harmonic current reference.
    - *SRF / multiple synchronous frames* (preferred, and what real units use): a **PLL** locked to `V_PCC`,
      then for each order `h ∈ {5, 7, 11, 13, 17, 19, 23, 25}` a Park transform at `∓h·ω₁`, a low-pass at 20 Hz to
      extract the DC term, and an inverse transform. Negative rotation for `h = 6k−1`, positive for
      `h = 6k+1`.
16. **Current controller**: PR (proportional-resonant) controllers in `αβ`, one resonant term per
    order — `G(s) = K_p + Σ_h 2·K_r·ω_c·s / (s² + 2·ω_c·s + (hω₁)²)`, `ω_c ≈ 5 rad/s`. This is the
    **selective multi-resonant controller that the Python model represents**: the resonant poles remove the
    loop phase lag at each `h`, leaving the roll-off `g_h` and the delay `T_d` of (9). The Python model treats
    all eight orders up to the 25th; a controller limited to 5–13 leaves the higher orders uncompensated.
17. **PWM Generator (2-Level)**, carrier `f_sw = 16 kHz`. Add a **Transport Delay** of `1.5/f_sw ≈ 94 µs`
    in the control path — *this is not optional*. Omitting it is the single most common reason a
    Simulink AHF outperforms every real product on the market. The `T_d = 60 µs` of the Python model is the
    *residual* after partial phase-lead compensation in the resonant terms; without any lead, use the full 94 µs
    in both models.
18. DC-bus voltage regulator: slow PI (bandwidth ≈ 10 Hz) whose output adds a small **fundamental
    active** current reference to cover converter losses.

### Step 5 — Measurement and validation

19. Add **powergui ▸ FFT Analysis** on the PCC current and voltage scopes.
    - *Start time*: `0.2 s` (after transients), *Number of cycles*: `10`, *Fundamental*: `50 Hz`,
      *Max frequency*: `2500 Hz`, *Display*: `Bar (relative to fundamental)`.
    - Read `THD` directly from the tool header.
20. **Acceptance criteria** — your Simulink model is validated when:
    - Option-A THD_I matches the Python model to **< 0.05 %**;
    - `THD_V(AHF off)` lands in the **6–9 %** band;
    - `THD_V(AHF on)` lands **below 3 %** (Python: 2.68 % with background, 1.36 % on a clean supply);
    - the AHF rms current is within **±10 %** of 158 A.
21. Sweep `T_d` from 20 µs to 200 µs and plot THD_I vs `T_d`. You should recover the linear law of
    equation (11) while `θ_h` stays small — that plot alone is worth a slide in any review.

---

## 7. Building the model in LTspice

LTspice is the wrong tool for a controlled AHF (no per-unit machines, no built-in FFT-per-harmonic
tables, awkward closed-loop control), but it is **excellent** for the rectifier front end and for
demonstrating open-loop cancellation cheaply.

The blocks below were run in LTspice. Combine them as **7.1 + 7.3A** (prescribed currents, compares directly
with Python) or **7.1 + 7.2 + 7.3B** (real diode bridge).

### 7.1 Three-phase source with series impedance

```spice
* ---- Three-phase 400 V L-L, 50 Hz, with source impedance ----
.param VLN=326.60 RS=2m LS=45u        ; VLN = peak phase-neutral = 400*sqrt(2)/sqrt(3)
Va  na 0  SINE(0 {VLN} 50 0 0 90)     ; +90 deg: SINE() becomes cos(w1*t), the phase reference
Vb  nb 0  SINE(0 {VLN} 50 0 0 -30)
Vc  nc 0  SINE(0 {VLN} 50 0 0 -150)
Rsa na a1 {RS}
Lsa a1 A  {LS}
Rsb nb b1 {RS}
Lsb b1 B  {LS}
Rsc nc c1 {RS}
Lsc c1 C  {LS}
* Nodes A, B, C are the PCC. I(Lsa) is the GRID current.
.param w1=2*pi*50 T1=20m
.tran 0 0.4 0.2 2u uic                ; skip 0.2 s of start-up, keep 10 cycles
.options plotwinsize=0 numdgt=7 reltol=1e-4
.four 50 25 -1 I(Lsa)
.four 50 25 -1 V(A)
```

> **Trap 1:** LTspice's `SINE` phase argument is in **degrees** and is the 6th parameter — the 5th is the
> damping factor. Writing `SINE(0 {VLN} 50 0 -120)` silently sets a damping factor of −120 and gives you
> an exponentially exploding source.
>
> **Trap 2:** `SINE()` is a *sine*, while the filter of §7.3 is written with `cos(...)`. With phases
> 0/−120/−240 the two references are 90° apart at the fundamental — and `h·90°` apart at order `h` — so the
> injection misses the load harmonics. The +90° above removes the mismatch.

`plotwinsize=0` disables waveform compression — **mandatory**, otherwise LTspice's data reduction
corrupts the high-order harmonic amplitudes and your THD is meaningless.

### 7.2 Six-pulse rectifier with line reactors

```spice
* ---- Line reactors (3 % on 590 kVA) ----
Lla A ra 25.9u
Llb B rb 25.9u
Llc C rc 25.9u
* I(Lla) is the LOAD current.

* ---- Six-pulse diode bridge, one RC snubber per diode ----
D1 ra dcp Dideal
D2 dcn rc Dideal
D3 rb dcp Dideal
D4 dcn ra Dideal
D5 rc dcp Dideal
D6 dcn rb Dideal
R1 ra  s1 10
C1 s1 dcp 0.1u
R2 dcn s2 10
C2 s2 rc  0.1u
R3 rb  s3 10
C3 s3 dcp 0.1u
R4 dcn s4 10
C4 s4 ra  0.1u
R5 rc  s5 10
C5 s5 dcp 0.1u
R6 dcn s6 10
C6 s6 rb  0.1u
.model Dideal D(Ron=1m Roff=1e6 Vfwd=0.9 epsilon=0.2)

* ---- DC link ----
Ldc  dcp dc1 2m
Cdc  dc1 dcn 4700u IC=540
Rload dc1 dcn 0.46                    ; tuned for I1 = 850 A rms
.four 50 25 -1 I(Lla)
```

The snubbers are not cosmetic: without them the diodes cut the reactor current with no path, and the
solver becomes very slow or diverges.

This bridge settles at `I₁ ≈ 850 A` with **THD_I ≈ 21.9 %** (`I₅` 18 %, `I₇` 10.8 %) and `I₁` about 16° behind
`E₁`. The Python spectrum (18.9 %, 12°) is a prescribed, representative one, so do not expect the two to match.

### 7.3 Simulated AHF (open-loop harmonic injection)

The filter is a behavioural current source per phase, injecting the phase-opposed load harmonics scaled by
`g_h` and **delayed** by `T_d`. Phases B and C use the same function shifted by `T₁/3` and `2T₁/3`,
which automatically gives order `h` its `h·120°` shift.

**A — Prescribed load current (same data as Python).** Replaces the bridge of §7.2:

```spice
* ---- Load harmonics: PEAK values = sqrt(2)*rms, whole block delayed by lag ----
.param lag=12*pi/180 Td=60u Fbw=2k
.param I1=1202.08 I5=186.32 I7=106.99 I11=54.09 I13=38.47
.param I17=22.84 I19=16.83 I23=10.82 I25=8.41
.func g(h) {1/sqrt(1+(h*50/Fbw)**2)}
.func osc(h,x) {cos(h*(w1*x-lag))}
.func hl(x) {-I5*osc(5,x)+I7*osc(7,x)-I11*osc(11,x)+I13*osc(13,x)-I17*osc(17,x)+I19*osc(19,x)-I23*osc(23,x)+I25*osc(25,x)}
.func hf(x) {-g(5)*I5*osc(5,x)+g(7)*I7*osc(7,x)-g(11)*I11*osc(11,x)+g(13)*I13*osc(13,x)-g(17)*I17*osc(17,x)+g(19)*I19*osc(19,x)-g(23)*I23*osc(23,x)+g(25)*I25*osc(25,x)}
BldA A 0 I=I1*osc(1,time)+hl(time)
BldB B 0 I=I1*osc(1,time-T1/3)+hl(time-T1/3)
BldC C 0 I=I1*osc(1,time-2*T1/3)+hl(time-2*T1/3)
* ---- AHF: -(g_h)*I_h, delayed by Td ----
BahfA A 0 I=-hf(time-Td)
BahfB B 0 I=-hf(time-T1/3-Td)
BahfC C 0 I=-hf(time-2*T1/3-Td)
```

Result: **THD of `I(Lsa)` = 2.413 %, THD of `V(A)` = 1.364 %**, against 2.413 % and 1.36 % (clean supply) in
Python. This is an independent circuit solution, not the FFT identity of §8.

**B — Diode bridge of §7.2.** The injection must be aligned with the harmonics actually present in `I(Lla)`:

```spice
* ---- AHF tuned on I(Lla): PEAK values and lags read from .four ----
.param Td=60u Fbw=2k
.param I5=233.8 I7=149.9 I11=79.8 I13=57.7
.param L5=-113.7 L7=90.0 L11=-34.5 L13=172.1      ; lags in degrees, as printed by .four
.func g(h) {1/sqrt(1+(h*50/Fbw)**2)}
.func osc(h,L,x) {cos(h*w1*x-L*pi/180)}
.func hf(x) {g(5)*I5*osc(5,L5,x)+g(7)*I7*osc(7,L7,x)+g(11)*I11*osc(11,L11,x)+g(13)*I13*osc(13,L13,x)}
BahfA A 0 I=-hf(time-Td)
BahfB B 0 I=-hf(time-T1/3-Td)
BahfC C 0 I=-hf(time-2*T1/3-Td)
```

- **Phase convention:** with the +90° sources of §7.1, `.four` prints the *lag* of each order in degrees
  (`+15.7°` for `I₁` means 15.7° behind `E₁`). That is why `L` enters with a minus sign.
- **Tune with the filter running.** The bridge reacts to the cleaner PCC voltage: `I₅` rises from 217 A to
  234 A peak and its phase moves by 14°. Values read with the filter off leave THD_I of `I(Lsa)` at about 7.8 %.
  Copy the new `.four` values of `I(Lla)` back into the parameters and repeat; about five passes converge to
  the values above.
- **Result:** THD of `I(Lsa)` ≈ 4.6 %. This is higher than case A because only four orders are treated and
  the bridge spectrum is richer. For the 5th the residual ratio is 22.2/233.8 = 0.095, against 0.094 from
  equation (10).

To see the delay penalty of equation (11), add `.step param Td 20u 200u 20u` to **case A**. In case B every
`Td` changes the bridge current, so the parameters would have to be re-tuned at each step.

### 7.4 Reading THD out of LTspice

1. Run, then plot `I(Lsa)` for the **grid** current. In case B, `I(Lla)` is the **load** current: the filter
   does not reduce its THD.
2. Read the `.four` tables in the **SPICE Error Log** (`Ctrl+L`): the first 25 harmonics and the THD.
3. Alternatively **View ▸ FFT**: window `Rectangular` (not Hanning — your window is already an integer number
   of cycles), number of samples `2^18`.
4. Compare **case A** with Python. If they disagree by more than ~1 %, suspect `plotwinsize`, the `.tran`
   start-save time, or a non-integer number of cycles in the saved window — in that order. Case B is a
   different load and is not expected to match.

---

## 8. Reproducing the Python results

```bash
cd src
pip install -r requirements.txt
python ahf_thd_simulation.py --plots --csv
```

**Numerical / FFT pipeline verification.** At every run the THD computed **analytically from the phasors**
and the THD computed **numerically by `scipy.fft` on the synthesized waveform** are printed side by side and
must agree to `< 1e-6 %`; in the reference run they agree to **machine precision (Δ ≈ 1e-15)**.

This verifies that synthesis and FFT are consistent inverses and that the 10-cycle window has zero spectral
leakage. It is **not** a validation of the circuit: both sides use the same phasors, so an error in the
source impedance or the filter model would pass unnoticed. Physical validation needs an independent solution,
such as the Simulink model of §6 or the LTspice netlist of §7.

---

## References

- IEEE Std 519-2022 — *Recommended Practice and Requirements for Harmonic Control in Electric Power Systems*
- IEC 61000-4-7 — *Testing and measurement techniques – General guide on harmonics and interharmonics measurement*
- IEC 61000-2-4 — *Compatibility levels in industrial plants for low-frequency conducted disturbances*
- IEC 61000-3-12 — *Limits for harmonic currents produced by equipment connected to public LV systems with input current > 16 A and ≤ 75 A per phase* (source of the `R_sce` concept)
- EN 50160 — *Voltage characteristics of electricity supplied by public electricity networks* (95 % of 10-min mean rms values over one week)
- IEC 60364-7-722 — *Low-voltage electrical installations — Requirements for special installations: supplies for electric vehicles*
