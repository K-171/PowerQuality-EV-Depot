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

* `Ē_h` — **background distortion imported from the utility**. The depot did not create it and *no
  filter on the depot side can remove it*. It sets an irreducible floor on achievable THD_V.
* `Z_s(h)·Ī_h` — **self-generated distortion**. This is the part an AHF attacks.

For an ideal source (`Ē_h = 0` for `h ≥ 2`), substituting (6) into (3):

```
                ┌──────────────────────────────
                │ Σ_{h≥2} |R_s + j·h·ω₁·L_s|² · I_h²
THD_V  =        └──────────────────────────────      × 100 %                (7)
                            V₁
```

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
          │              K              │        ┌────────────────────
          │  THD_V  ≈  ───────    with  │  K  =  │ Σ_{h≥2} h² · (I_h/I₁)²      (8)
          │             R_sce           │        └────────────────────
          └─────────────────────────────┘
```

`K` is a **pure signature of the load**, independent of the network. `R_sce` is a **pure signature of
the network**, independent of the load. Equation (8) cleanly separates the two and is the fastest
feasibility test you can run on a depot before touching a simulator.

> **Worked check (this project):** `K = 1.2866`, `I_sc = 16 175 A`, `I₁ = 850 A` → `R_sce = 19.03`.
> Closed form: `THD_V ≈ 1.2866/19.03 = 6.76 %`. Exact solution of (7): **6.75 %**. Error 0.2 %.
>
> **Read (8) carefully.** The `h²` weighting means the 13th harmonic, at only 3.2 % of `I₁`, contributes
> `13²×0.032² = 0.173` to `K` — 29 % of the contribution of the 5th (`0.601`) despite being **5× smaller
> in current**. *A THD_I specification alone does not protect you.* This is exactly why IEEE 519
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

No converter reproduces `−Ī_h` exactly. Two independent, physically distinct mechanisms degrade it:

| Mechanism | Symbol | Origin |
|---|---|---|
| Finite closed-loop current-control bandwidth | `g_h` | current regulator + LCL output filter roll-off |
| Residual transport delay | `θ_h` | harmonic extraction window, ADC → DSP compute, PWM update, dead-time |

Model:

```
Ī_AHF,h = − g_h · e^{jθ_h} · Ī_load,h
```

with, for a dominant first-order closed loop of bandwidth `f_bw` and residual uncompensated delay `T_d`:

```
        1                                   
g_h = ────────────────                θ_h = h·ω₁·T_d                        (9)
      √(1 + (h·f₁/f_bw)²)
```

The current the grid actually sees is therefore

```
Ī_grid,h = Ī_load,h · ( 1 − g_h·e^{jθ_h} )
```

and the **attenuation of order h** is

```
          |Ī_grid,h|
A(h)  =  ───────────  =  | 1 − g_h·e^{jθ_h} |  =  √( 1 − 2·g_h·cos θ_h + g_h² )   (10)
          |Ī_load,h|
```

### 4.3 The key result: delay alone imposes a 6 dB/octave penalty

Set `g_h = 1` (a *perfect-gain* filter) in (10). Using `1 − e^{jθ} = −2j·sin(θ/2)·e^{jθ/2}`:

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
> The delay term dominates over the bandwidth term at every order — the linear approximation (11) is
> within 2 % up to the 13th. Halving `T_d` (better predictive control) buys ~6 dB at *every* order;
> doubling `f_bw` buys almost nothing here.

### 4.4 AHF sizing

The converter must supply the full rms of everything it cancels:

```
I_AHF,rms = √( Σ_{h≥2} g_h²·I_h² )        →  158.4 A rms in this study
```

Sized at 200 A → 79 % loading. **Never size an AHF at 100 %**: harmonic content rises as chargers
de-rate at high state-of-charge, and headroom is what preserves the phase margin of the current loop.

---

## 5. Results of the reference case

System: 400 V, 850 A fundamental (≈ 589 kVA), `R_s = 2.0 mΩ`, `L_s = 45 µH` (1000 kVA / 6 % transformer
+ ~30 m busway), `R_sce = 19`. Utility background distortion: `V₅ = 1.5 %`, `V₇ = 1.0 %`, `V₁₁ = 0.5 %`,
`V₁₃ = 0.4 %`.

| Metric | AHF off | AHF on | Reduction |
|---|---|---|---|
| **THD_I** (ref. fundamental) | **18.89 %** | **2.41 %** | −87.2 % |
| THD_I (ref. total rms) | 18.56 % | 2.41 % | −87.0 % |
| **THD_V @ PCC** | **8.28 %** | **2.65 %** | −68.0 % |
| rms current | 865.0 A | 850.3 A | −1.7 % |
| Crest factor | 1.282 | 1.413 | → √2 |

| Compliance | Result |
|---|---|
| Project target THD_V < 3 % | **PASS** (2.65 %) |
| IEEE 519-2022, `V ≤ 1 kV`, THD_V < 5 % | AHF off: **FAIL** (8.28 %) → AHF on: **PASS** |
| EN 50160, LV, THD_V < 8 % | AHF off: **FAIL** (8.28 %) → AHF on: **PASS** |

**The honest caveat, and the most valuable line in this study:** of the 2.65 % residual THD_V,
**1.93 % is imported background distortion** from the MV supply and only **1.82 %** is self-generated
(`√(2.65² − 1.93²)`). Had the incoming supply been clean, the AHF would have reached ≈ 1.8 %. Conversely,
**if the utility background were 3 %, no depot-side filter of any size could meet a 3 % target.**
Always measure the background *before* writing an AHF specification.

The crest factor moving from 1.282 → 1.413 is a useful independent sanity check: a flat-topped
six-pulse waveform has CF < √2, and a pure sinusoid has CF = √2 exactly.

---

## 6. Building the model in MATLAB / Simulink (Simscape Electrical)

> Tested against R2021b and later. Blocks are in **Simscape ▸ Electrical ▸ Specialized Power Systems**.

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
   - To reproduce the background distortion, use the **Programmable** source and enable *Harmonic
     generation* → add orders 5 (1.5 %), 7 (1.0 %), 11 (0.5 %), 13 (0.4 %).

### Step 2 — PCC busbar and metering

5. **Three-Phase V-I Measurement** block immediately downstream of the source. Label it `PCC`.
   Set both *Voltage measurement* = `phase-to-ground` and *Current measurement* = `yes`, output
   in **SI units** (not pu — pu will silently confuse your THD normalisation).
6. Fan out from the measurement to three branches: **load**, **AHF**, and (optionally) a linear load.

### Step 3 — Non-linear load (the charger front end)

Two options, in increasing order of fidelity:

**Option A — Harmonic current source (fast, deterministic, ideal for validating THD math).**

7. Three **Controlled Current Source** blocks (one per phase), each fed by a Simulink signal
   `Σ √2·I_h·cos(hω₁t + φ_h − (k−1)·2π/3)` built from **Sine Wave** blocks + a **Sum**.
   Use `I₁ = 850`, and ratios `I₅/I₁ = 0.155 ∠180°`, `I₇ = 0.089 ∠0°`, `I₁₁ = 0.045 ∠180°`,
   `I₁₃ = 0.032 ∠0°`, `I₁₇ = 0.019`, `I₁₉ = 0.014`, `I₂₃ = 0.009`, `I₂₅ = 0.007`.
   *(The 180°/0° alternation is the sign pattern of the 120°-conduction Fourier expansion — do not
   set all phases to zero, you will get a physically impossible waveform.)*
   → This reproduces the Python model **exactly** and is the right first step: if Simulink and Python
   disagree here, the error is in your setup, not your physics.

**Option B — Actual six-pulse rectifier (physically faithful, needed for realistic dynamics).**

8. **Universal Bridge**: 3 arms, `Diodes`, snubber `Rs = 1e5 Ω`, `Cs = inf`.
9. AC side: **Three-Phase Series RLC Branch** in series as the line reactor. For 3 % impedance on a
   590 kVA base: `Z_base = 400²/590e3 = 0.271 Ω` → `Z_reactor = 8.14 mΩ` → `L = 8.14e-3/(2π·50) = 25.9 µH`.
   Set branch type `L`, `L = 25.9e-6 H`.
10. DC side: **Series RLC Branch** `L = 2 mH` (DC choke) then a parallel `C = 4700 µF` and a resistive
    load `R = V_dc²/P`. With `V_dc ≈ 1.35·400 = 540 V` and `P = 580 kW` → `R = 540²/580e3 = 0.503 Ω`.
11. Verify: the input current should show the characteristic **two humps per half-cycle** and settle
    at `I₁ ≈ 850 A`. Tune `R` to hit the target current.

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
      then for each order `h ∈ {5, 7, 11, 13}` a Park transform at `∓h·ω₁`, a low-pass at 20 Hz to
      extract the DC term, and an inverse transform. Negative rotation for `h = 6k−1`, positive for
      `h = 6k+1`.
16. **Current controller**: PR (proportional-resonant) controllers in `αβ`, one resonant term per
    order — `G(s) = K_p + Σ_h 2·K_r·ω_c·s / (s² + 2·ω_c·s + (hω₁)²)`, `ω_c ≈ 5 rad/s`. This is the
    block whose bandwidth `f_bw` and delay `T_d` you tuned in the Python model.
17. **PWM Generator (2-Level)**, carrier `f_sw = 16 kHz`. Add a **Transport Delay** of `1.5/f_sw ≈ 94 µs`
    in the control path — *this is not optional*. Omitting it is the single most common reason a
    Simulink AHF outperforms every real product on the market.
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
    - `THD_V(AHF on)` lands **below 3 %**;
    - the AHF rms current is within **±10 %** of 158 A.
21. Sweep `T_d` from 20 µs to 200 µs and plot THD_I vs `T_d`. You should recover the linear law of
    equation (11) — that plot alone is worth a slide in any review.

---

## 7. Building the model in LTspice

LTspice is the wrong tool for a controlled AHF (no per-unit machines, no built-in FFT-per-harmonic
tables, awkward closed-loop control), but it is **excellent** for the rectifier front end and for
demonstrating open-loop cancellation cheaply.

### 7.1 Three-phase source with series impedance

```spice
* ---- Three-phase 400 V L-L, 50 Hz, with source impedance ----
.param VLN  = 326.60   ; peak phase-neutral = 400*sqrt(2)/sqrt(3) = 230.94*1.4142
.param RS   = 2m
.param LS   = 45u

Va  na 0  SINE(0 {VLN} 50 0 0 0)
Vb  nb 0  SINE(0 {VLN} 50 0 0 -120)
Vc  nc 0  SINE(0 {VLN} 50 0 0 -240)

Rsa na  a1 {RS}    Lsa a1 A {LS}
Rsb nb  b1 {RS}    Lsb b1 B {LS}
Rsc nc  c1 {RS}    Lsc c1 C {LS}
* Nodes A, B, C are the PCC.
```

> **Trap:** LTspice's `SINE` phase argument is in **degrees** and is the 6th parameter — the 5th is the
> damping factor. Writing `SINE(0 {VLN} 50 0 -120)` silently sets a damping factor of −120 and gives you
> an exponentially exploding source.

### 7.2 Six-pulse rectifier with line reactors

```spice
* ---- Line reactors (3 % on 590 kVA) ----
Lla A ra 25.9u
Llb B rb 25.9u
Llc C rc 25.9u

* ---- Six-pulse diode bridge ----
D1 ra dcp Dideal    D4 dcn ra Dideal
D3 rb dcp Dideal    D6 dcn rb Dideal
D5 rc dcp Dideal    D2 dcn rc Dideal
.model Dideal D(Ron=1m Roff=1e9 Vfwd=0.9 epsilon=0.2)

* ---- DC link ----
Ldc  dcp dc1 2m
Cdc  dc1 dcn 4700u IC=540
Rload dc1 dcn 0.503

.tran 0 0.4 0.2 2u uic     ; skip 0.2 s of start-up, save 10 cycles at 2 µs
.options plotwinsize=0 numdgt=7 reltol=1e-4
```

`plotwinsize=0` disables waveform compression — **mandatory**, otherwise LTspice's data reduction
corrupts the high-order harmonic amplitudes and your THD is meaningless.

### 7.3 Simulated AHF (open-loop harmonic injection)

Model the filter as an ideal behavioural current source injecting the phase-opposed image with the
gain and delay you want to study:

```spice
* ---- AHF phase A: injects -(g_h) * I_h with delay Td ----
.param Td = 60u
.param I5=186.3 I7=107.0 I11=54.1 I13=38.5   ; PEAK values = sqrt(2)*rms
Bahf A 0 I = -( {I5}*cos(2*pi*250 *(time-{Td}) + pi)
              + {I7}*cos(2*pi*350 *(time-{Td}))
              + {I11}*cos(2*pi*550*(time-{Td}) + pi)
              + {I13}*cos(2*pi*650*(time-{Td})) )
```

Sweeping `Td` with `.step param Td 20u 200u 20u` reproduces equation (11) directly and is a very clean
demonstration of the delay penalty.

### 7.4 Reading THD out of LTspice

1. Run, then in the waveform window plot `I(Lla)`.
2. **View ▸ FFT**. Set: window `Rectangular` (not Hanning — your window is already an integer number
   of cycles), number of samples `2^18`, and check *Use current cursor*.
3. Better: use the SPICE directive `.four 50 25 -1 I(Lla)` and read the THD line printed in the
   **SPICE Error Log** (`Ctrl+L`). `.four` reports the first 25 harmonics and the THD directly.
4. Cross-check against the Python model. If LTspice and Python disagree by more than ~1 %, suspect
   `plotwinsize`, the `.tran` start-save time, or a non-integer number of cycles in the saved window —
   in that order.

---

## 8. Reproducing the Python results

```bash
cd src
pip install -r requirements.txt
python ahf_thd_simulation.py --plots --csv
```

The script performs an internal consistency proof at every run: the THD computed **analytically from
the phasors** and the THD computed **numerically by `scipy.fft` on the synthesized waveform** are
printed side by side and must agree to `< 1e-6 %`. In the reference run they agree to **machine
precision (Δ ≈ 1e-15)**. If that check ever fails, the model — not the grid — is broken.

---

## References

- IEEE Std 519-2022 — *Recommended Practice and Requirements for Harmonic Control in Electric Power Systems*
- IEC 61000-4-7 — *Testing and measurement techniques – General guide on harmonics and interharmonics measurement*
- IEC 61000-2-4 — *Compatibility levels in industrial plants for low-frequency conducted disturbances*
- IEC 61000-3-12 — *Limits for harmonic currents produced by equipment connected to public LV systems with input current > 16 A and ≤ 75 A per phase* (source of the `R_sce` concept)
- EN 50160 — *Voltage characteristics of electricity supplied by public electricity networks*
- IEC 60364-7-722 — *Low-voltage electrical installations — Requirements for special installations: supplies for electric vehicles*
