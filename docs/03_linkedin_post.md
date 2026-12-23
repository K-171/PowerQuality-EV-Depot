# Part 3 — LinkedIn Post Template

**Q1 Energy Portfolio — Power Quality & Harmonics in High-Power EV Depots**

---

## ⚠️ Read this before you paste

**LinkedIn body text uses a proportional font.** Multi-line ASCII plots *will* misalign and look
broken. Three options, in order of how well they perform:

| Option | How | Engagement impact |
|---|---|---|
| **A — Sparkline in the post** (recommended) | Use the single-line Unicode block sparklines below. Block characters are uniform-width and survive proportional rendering. | Best. Renders everywhere, mobile included. |
| **B — ASCII plot as image** | Screenshot the **ASCII DIAGRAM** block further down in this file (`docs/03_linkedin_post.md`) on a dark terminal background, post as the image. | Very strong. "Terminal screenshot" reads as authentic engineering. |
| **C — ASCII plot in the first comment** | Post text-only, drop the ASCII in comment #1 with the repo link. | Weakest visually, but the comment also boosts reach. |

The template below uses **Option A** inline, with **Option B** as the attached image.

---

## ▶ MAIN POST

---

12 fast chargers. One busbar. 18.9 % current distortion.

And the part nobody costs into the project: the RCD in that distribution board may have quietly
stopped being a 30 mA device.

Here's what a 590 kVA EV depot actually does to a 400 V busbar — and what it takes to fix it.

**THE SYMPTOM**

A 3-phase AC/DC fast charger presents a six-pulse rectifier to the grid. It doesn't draw a sinusoid.
It draws conduction blocks, rich in the characteristic orders h = 6k ± 1 — the 5th, 7th, 11th and 13th.

Simulated on the reference case (400 V, 850 A, MV grid + 1000 kVA / 6 % transformer + ~30 m LV feeder):

▪ Load current █████▅▅▄▄▁▁▁▁▁▁▁▂▄▄▅▆███ THD_I = 18.9 %
▪ AHF inject. ▅▆▅▃▂█▆▃▁▇▆▄▃▄▅▆▆▁▄▇▆▂▄▅ 158 A rms
▪ Grid current ███▇▇▆▅▄▃▂▂▁▁▁▁▂▃▃▄▅▆▇██ THD_I = 2.4 %

**THE ACTUAL PROBLEM**

Current distortion is the symptom. Voltage distortion at the Point of Common Coupling is the problem,
because every other user on that busbar is forced to accept it.

THD_V went from 7.92 % to 2.68 %. The starting point looks legal: a hair under the 8 % total limit of
IEEE 519-2022 and EN 50160. It isn't. The 5th-harmonic voltage alone is 5.6 %, over IEEE 519's 5 %
individual limit, and TDD and every current band I modelled are over the limit.

The mechanism is one equation:

THD_V ≈ K_v / R_sce, where K_v = √( Σ h²·(I_h/I₁)² )

Two things fall out of that weighting that are easy to miss:

1️⃣ K_v depends only on the load. R_sce (short-circuit ratio) depends only on the network. Same charger,
weaker transformer, completely different compliance outcome.

2️⃣ The 13th harmonic is 5× smaller than the 5th in current — and still produces 54 % of its
voltage. **A THD_I number alone does not protect you.** This is exactly why IEEE 519
tabulates individual-order limits that tighten with order.

**THE 6 dB/OCTAVE TRAP**

An Active Harmonic Filter injects a phase-opposed image of the harmonic content. Textbook.

But no converter is instantaneous. Even a selective resonant controller, which removes the loop's phase lag
at each harmonic, keeps a residual transport delay T_d. What is left of each harmonic is:

|1 − e^{−jθ}| = 2·|sin(θ/2)| ≈ h·ω₁·T_d

Read that carefully. **Residual distortion grows linearly with harmonic order — even for a filter
with perfect gain.** 60 µs of delay buys you −20.5 dB on the 5th and only −6.8 dB on the 25th.

Which is why every AHF datasheet leads with 5th-harmonic performance and goes quiet about the 23rd.
"98 % cancellation" is meaningless without stating the order.

**AND THE PART THAT'S ACTUALLY DANGEROUS**

While the harmonics are on the phase conductors, something else is happening on the PE.

(Scope: the harmonic study is a Mode 4 DC depot. The 30 mA story below is about Mode 3 AC posts, often on
the same site. Mode 4 AC feeders need the same thinking at 100–300 mA, Type B.)

AC-charged EVs can leak **smooth DC** to earth — from the on-board charger's DC stage, from a 400/800 V pack
with degraded insulation. A Type A RCD senses residual current through an ultra-soft magnetic toroid.
Smooth DC applies a permanent one-directional bias to that core.

The severity ratio is beautifully simple and completely geometry-independent:

H_dc / H_ac,peak = I_dc / (√2 · I_Δn)

60 mA of DC on a 30 mA RCD → 141 %. The magnetising field never changes sign.

The incremental permeability collapses, the trip signal collapses with it, and the device silently
re-rates itself upward. In my hysteresis model of a representative core, 48 mA of DC moves a 30 mA RCD to
about 53 mA for an AC fault, and to about 110 mA for a pulsating DC one.

**It still passes its own test button. It still passes a standard AC RCD tester** — because the
vehicle is unplugged when you test it.

Two counter-intuitive consequences:

▪ **More sensitive RCDs are MORE vulnerable** (for AC faults). 6 mA of DC is 14 % of the peak field on a 30 mA
device — and 42 % on a 10 mA one.

▪ **Leakage sums arithmetically in the PE.** Twelve chargers each at a perfectly legal 4 mA present
48 mA to a shared upstream 30 mA Type A: 113 % of its peak AC field. Per-charger RDC-DDs (IEC 62955) don't fix that. The upstream
device has to be Type B.

Which is the whole design rule in one line: **every RCD in series with a smooth-DC source must itself
be DC-tolerant — not just the one nearest the charger.**

**THE ELEGANT BIT**

A Type B RCD solves this by *weaponising* the same physics. Its fluxgate channel deliberately drives
a second core into saturation at kHz rates. Zero DC → symmetric saturation → odd harmonics only. Any
DC → half-wave symmetry breaks → **even harmonics appear**. Demodulate the 2nd harmonic and you've
measured the DC to well under a milliamp.

The signal that's invisible to a linear transformer becomes visible the moment you make the
transformer deliberately non-linear.

---

Full package is open-source — the Python/scipy.fft model, a tested LTspice netlist that reproduces it,
step-by-step Simulink and LTspice build guides, and the complete magnetics breakdown:

🔗 github.com/<your-handle>/PowerQuality-EV-Depot-Q1   ← replace `<your-handle>` before posting (no GitHub remote is configured yet)

Q1 of my energy portfolio. Q2 is transformer K-factor derating and cable sizing under harmonic loading.

If you commission EV infrastructure: **have you measured your PE conductor with a DC-capable leakage
clamp, under full simultaneous charging load?** An AC clamp reads ~0 mA on a pure DC leakage and tells
you everything is fine.

Genuinely curious what people are seeing in the field.

\#PowerQuality #ElectricalEngineering #EVCharging #Harmonics #ElectricalSafety #PowerElectronics #IEC #EnergyTransition

---

## ▶ ALTERNATE HOOK (safety-first framing — usually higher reach)

Use the same body; swap the opening for:

---

Your 30 mA RCD might be a 100 mA RCD.

It still passes the test button. It still passes your RCD tester. Nothing looks wrong.

The reason is a few dozen milliamps of smooth DC, and a magnetic core that is *too good* at its job.

Here's the physics — and why it matters on every EV charging installation being built right now.

---

## ▶ ASCII DIAGRAM (Option B — screenshot this block)

```
 ACTIVE HARMONIC FILTER -- WAVEFORM CORRECTION AT THE PCC
 400 V / 850 A / 50 Hz -- one fundamental period (20 ms)

 [1] LOAD CURRENT  --  six-pulse rectifier, THD_I = 18.89 %
     +1109 A
##########                                           #######
         ##                                         ##
          ##                                       ##
           #                                       #
           ##                                    ##
------------########----------------------########----------  0
                   ##                    ##
                    #                   ##
                    ##                  #
                     ##                ##
                      ##################
     -1109 A   <-- flat top, CF = 1.282 (< sqrt2)

 [2] AHF INJECTED CURRENT  --  158 A rms, 315 A peak
     +315 A
            ##                                   ##
            ###       #                #        ####
           ## #      ####            ####       #  #
 ###       #   #     #  ##          ##  #      #   #
## ###     #   #     #   ##        ##   #     ##   #       #
-----##----#----#----#----##-----###----#-----#----#-----##-  0
      ##   #    ##   #     ### ###       #   #      #   ##
       ## ##     #  #        ###         #  ##      #  ##
        ###      ## #                    #  #       ####
         ##       ###                    # #         #
                   ##                     ##
     -315 A   <-- inverted harmonic image, 60 us late

 [3] RESULTING GRID CURRENT  --  THD_I = 2.41 %
     +1202 A
#######                                                  ###
      ####                                            ####
         ###                                       ####
           ###                                   ###
             ###                               ###
---------------###---------------------------###------------  0
                 ##                        ###
                   ##                   ####
                    ####              ###
                       ####        ####
                          #########
     -1202 A   <-- CF = 1.413, close to sqrt(2)

 ----------------------------------------------------------------
  THD_I  18.89 %  ->   2.41 %      ( -87.2 % )
  THD_V   7.92 %  ->   2.68 %      ( -66.2 % )
  IEEE 519-2022: FAIL (V5, TDD, all I_h bands) -> PASS
 ----------------------------------------------------------------
  MV background alone: 1.93 %.  Depot alone, filtered: 1.36 %.
  They add as phasors, not in quadrature. A load-current filter
  cannot remove the imported part.
```

*(Waveforms are rendered directly from the simulation output — not drawn by hand.
Regenerate with `python src/ahf_thd_simulation.py --ascii`.)*

---

## ▶ POSTING NOTES

- **Best window:** Tue–Thu, 08:00–10:00 in your audience's timezone.
- **First 210 characters** are what shows before "…see more". The hook above is built to fit.
- **Do not put the repo link in the post body** if you want maximum reach — LinkedIn suppresses posts
  with external links. Put `Link in the first comment 👇` in the body and drop the URL as comment #1
  immediately after posting.
- **Reply to every comment in the first 90 minutes.** This is the single biggest reach multiplier.
- The closing question is deliberate — a post that ends with a *specific, answerable* technical
  question ("have you measured your PE with a DC-capable clamp?") outperforms a generic "thoughts?" by
  a wide margin.
- Tag no more than 2–3 people, and only ones who will actually engage.
