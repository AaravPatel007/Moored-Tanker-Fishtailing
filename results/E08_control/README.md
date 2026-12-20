# E08 — Can we stop the fishtailing? Hold-back tug and stern-thruster PD control

[← all results](../README.md)

- **Run:** `cd src; python -m experiments.E08_control` (about 20 minutes)
- **Code:** [`src/fishtail/control.py`](../../src/fishtail/control.py) (PD law, clip), thruster and tug terms in [`src/fishtail/model_rigid.py`](../../src/fishtail/model_rigid.py) (equations of
motion and `linear_matrices`), rest positions in [`src/fishtail/continuation.py`](../../src/fishtail/continuation.py)
- **Checks:** [`src/tests/test_control.py`](../../src/tests/test_control.py) (9 checks)
- **Output:** in this folder: the figures below (PNG) and [`summary.json`](summary.json). Demo: the **Tug** and
**Thruster** tabs.

## Question
Without control the base case (rigid hawser, bow attachment x_A/L = 0.5, L_H/L = 0.5, C_F = 0.03, like a 1:90 tank
model at 0.17 m/s) fishtails: γ swings ±33°, ψ ±11°, period 10.7 t*. Can (a) a hold-back tug or (b) the tanker's own
stern thruster stop it, and what does a thrust limit change?

## The two options
- **Hold-back tug:** a steady pull F_tug downstream at the stern (real SPM/FPSO practice to keep the hawser taut).
  Code: the wind force with β_W = 0 at x_W = stern. Not feedback, but its sideways part
  grows with ψ by geometry (a weathervane tail) and it adds to the hawser tension.
- **Stern thruster:** side force at x_T/L = −0.5, PD law N_c* = −k_p ψ − k_d r* (units ½ρU²L²T), clipped at
  thrust_limit × F_H0. Least-thrust gains ★: smallest peak |Y_T| (switched on during the full fishtail, worst of 4
  phases, no limit) with decay rate σ = −max Re λ ≥ σ_min = 0.05 U/L (our choice; a small swing halves in 14 t*).
- All forces given as fractions of F_H0 (PLACEHOLDER sizes: no published values found). Real-ship numbers: fig09 only, at the
  real ship's own friction.

## What we got

| Check | Result | Figure |
|---|---|---|
| Tug at the base case | **Hopf at F_tug = 0.301 F_H0**; the swing shrinks linearly to zero (same linear law as E05) | fig01 |
| Tug against friction | needed pull grows fast as C_F falls: ≈0.3 at C_F 0.03, ≈2.2 F_H0 at C_F 0.01 (real ship ≈1 m/s) | fig01 |
| Thruster root locus | Hopf at **k_d = 0.0064** (k_p = 0) or **k_p = 0.0131** (k_d = 0). k_d pulls the pair left until it meets the real axis; more k_d **overdamps** (one real λ moves back right) | fig02 |
| A limit of heading control | one eigenvalue, **−0.2205 U/L**, does not move with the gains (a slow sideways drift with almost no heading change), so σ ≤ 0.22 whatever the gains | fig02, fig03 |
| Gain map and ★ | ★ = **k_p 0.004, k_d 0.012**: σ = 0.055, peak thrust **0.082 F_H0**. Thrust needed grows mainly with k_p | fig03, fig04 |
| Time runs | ★ stops the full fishtail in ~70 t*; 4 × ★ in ~15 t* but needs 0.22 F_H0 at switch-on | fig05 |
| Saturation (★ gains) | limit ≥ 0.0136 F_H0: always stops. **0.0063–0.0113 F_H0: bistable**: the full fishtail survives (20–28°), a 3° nudge dies out. ≤ 0.0052: even the nudge grows into a swing | fig06 |
| Stability map | tug 0.5 F_H0 lowers the Hopf C_F from 0.0425 to 0.025 (L_H/L = 0.5); the ★ thruster much more, and for L_H/L ≥ 0.6 removes fishtailing at every C_F ≥ 0.0001 | fig07 |
| Bow vs stern thruster | stern: 98 % of the gain map stable; bow (x_T/L = +0.45): 83 %, and the damping gain hardly acts (the bow is next to the hawser point) | fig08 |
| Real ship, fixed kN settings | tuned at 1 m/s (thruster) or set at 94 kN = 2.7 F_H0 (tug): the tug fails above ≈1.1 m/s, the thruster above ≈1.4 m/s (forces scale with U², the settings do not) | fig09 |

## What it means (Strogatz)
- Both controls move the same Hopf bifurcation: the knob is now the tug pull or the gain.
- The eigenvalues describe small swings only. With a thrust limit the straight position can be stable while the
  big fishtail is also stable (bistability, Ch. 8): which one the ship ends in depends on where it starts.
- The −0.22 eigenvalue shows that what you measure limits what you can control: the heading does not see the drift.

## Caveats
- PLACEHOLDER sizes for the thrust limit, tug pull and positions (no published values found); σ_min = 0.05 is our choice.
- The tug line is assumed exactly downstream; a real tug pulls at an angle and moves.
- Real thrusters lose effect when the ship moves through the water (not modelled).

## Figures

**fig01** — hold-back tug: swing amplitude against tug pull (Hopf at 0.30 F_H0), and the pull needed as friction falls.

![fig01](./fig01_tug.png)

**fig02** — root locus of the stern thruster: the eigenvalues as the gains k_d and k_p grow.

![fig02](./fig02_root_locus.png)

**fig03** — decay rate over the two gains, with the Hopf line, the margin line and the least-thrust gains ★.

![fig03](./fig03_gain_map.png)

**fig04** — peak thrust needed over the gain map.

![fig04](./fig04_thrust_needed.png)

**fig05** — time runs from the full fishtail with the control switched on at t* = 0 (★ gains and 4 × ★).

![fig05](./fig05_time_runs.png)

**fig06** — thrust limit: which limits always stop the swing, which are bistable, which fail.

![fig06](./fig06_saturation.png)

**fig07** — stability map (L_H/L, C_F) without control, with the tug and with the ★ thruster.

![fig07](./fig07_stability_map.png)

**fig08** — bow thruster against stern thruster over the gain map.

![fig08](./fig08_bow_vs_stern.png)

**fig09** — real ship with fixed settings in kN: the tug fails above ≈ 1.1 m/s, the thruster above ≈ 1.4 m/s.

![fig09](./fig09_real_ship_speed.png)
