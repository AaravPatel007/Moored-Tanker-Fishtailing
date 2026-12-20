# Experiments

Each experiment answers **one question** by changing **one knob** (sometimes two).
Each lives in its own folder `EXX_name/` with:
- `run.py` — runs on its own from the project root: `python -m experiments.EXX_name.run`
- `README.md` — the question, what is varied, what we expected, what we got, and what it means physically.

Figures go to `figures/EXX_name/`, saved data to `data/EXX_name/`. The seven figures used in the report are in
`report/figures/`; the experiment folders hold the full set behind them.

| ID | Question | Knob(s) | Expected (theory / Simos 2001) | Result | Demo tab |
|---|---|---|---|---|---|
| E01 | Do our water forces match the published model and data? Is the bare hull unstable in yaw? | angle of attack α (0–180°), yaw rate r | Curves match Leite/Simos; Munk moment wins near α = 180° | Simos Fig. 4.9 reproduced; bare hull facing the current is a saddle (unstable in yaw) | – |
| E02 | Does current speed change the behaviour? | U, with `C_F` fixed vs `C_F(Re)` | Fixed `C_F`: same motion, faster. With `C_F(Re)`: faster current → less stable | As expected: speed enters only through the friction coefficient `C_F` | – |
| E03 | When does the ship stop trailing straight and sit at an angle? (pitchfork) | `x_A/L` | Straight position loses stability below x_Tcr/L = 0.36 (100 %), 0.19 (40 %) | **Pitchfork at 0.359 / 0.193**, supercritical; angle grows linearly (ψ\|ψ\| normal form) | Pitchfork |
| E04 | When does the ship start to fishtail? (Hopf) | `C_F` (↔ current speed), `L_H/L` | A complex eigenvalue pair crosses zero | **Hopf at C_F = 0.0425** (L_H/L = 0.5); period ≈ 8.5 L/U | Fishtailing, Hawser length |
| E05 | How big is the swing; super- or subcritical Hopf? | as E04, swept up then down | Supercritical: amplitude grows from zero, no hysteresis | **Supercritical**, no hysteresis; amplitude ∝ distance past threshold; periods match Simos Fig. 5.7 | Fishtailing |
| E06 | Where in the design space is the ship safe? (main result) | (`L_H/L`, `C_F`) and (`x_A/L`, `L_H/L`) | Reproduce Simos Fig. 5.3 | **Fig. 5.3 reproduced** (+0.5 % / +5.6 %); 12/12 time runs agree with the map | Hawser length |
| E07 | What changes with a real, stretchy rope that can go slack? | rope stiffness, `L_H/L` | Same boundaries as rigid; snap loads | Boundaries within 5 % of rigid; real ship at 1 m/s: rope slack 74 % of the time, **snatch load 14 × steady** | – |
| E08 | Can a hold-back tug or a stern thruster stop the fishtailing? | tug pull; gains `k_p, k_d`; thrust limit | Enough control → stable region grows; thrust limit restricts it | Tug needs 0.30 F_H0 (model) to ≈2.2 F_H0 (real ship); thruster works with 0.08 F_H0; **bistable** under a tight thrust limit | Tug, Thruster |
| E10 | What does a steady wind do to the pitchfork? | wind force, wind direction, `x_A/L` | Strogatz §3.6: imperfect pitchfork, fold, hysteresis, cusp | **Folds at ±0.153 F_H0** (x_A/L = 0.25), hysteresis, cusp; ship ends on the up-wind side | Wind |

## Interactive demo
All tabs are in one page, `interactive/index.html` (open it in a browser, or use the link in the top-level README).
The page only plays back results computed in Python: `python -m interactive.build_demos`. `index.html#wind` opens a
tab directly.
- **Pitchfork:** slider `x_A/L` → marker moves on the pitchfork diagram; ship settles straight or to one side.
- **Fishtailing:** slider for current speed (through `C_F`) → eigenvalues cross; ship's swing grows to a limit cycle.
- **Hawser length:** slider `L_H/L` → the same along the other axis of the stability map.
- **Wind:** two sliders, wind force and direction; x_A/L = 0.25 fixed. The ship keeps its history: each slider step
  starts from where the ship was resting, so hysteresis is visible. "Put the ship on" (or a click on the diagram)
  places it on any branch that exists for the current wind, including the unstable middle one with a nudge.
  Main diagram: rest heading vs wind force (◇ = fold, also marked on the slider). Second view: rest heading vs
  x_A/L for the current wind, over the grey no-wind pitchfork.
- **Tug:** sliders tug pull and C_F; swing amplitude vs pull with the Hopf point.
- **Thruster:** sliders k_d and k_p, a map of the decay rate over the two gains (Hopf line, margin line, ★), and a
  3-button thrust limit; red × = gains where the full fishtail survives at that limit (bistable).
  Every control run starts from the full uncontrolled fishtail with the control switched on at t* = 0.
