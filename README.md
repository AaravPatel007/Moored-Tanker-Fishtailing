# When Does a Moored Tanker Start to Fishtail? Pitchfork and Hopf Bifurcations of a Single-Point-Moored Tanker in Steady Current

## ▶ [Open the interactive Fishtailing Lab](https://aaravpatel007.github.io/Moored-Tanker-Fishtailing/interactive/)

**https://aaravpatel007.github.io/Moored-Tanker-Fishtailing/interactive/** — runs in any browser, no installation.
Move a slider and watch the moored ship trail straight, settle at an angle, or fishtail, next to its bifurcation
diagram, phase plane and eigenvalues.

---

Course project, *Non Linear Problems in Ocean Engineering* (OE5320). Author: Aarav Patel.

A tanker moored to a buoy by a single hawser in a steady current either trails straight, rests at an angle
(pitchfork bifurcation) or swings from side to side (Hopf bifurcation, limit cycle). This project reproduces the
published model of Simos (2001) for the Vidal de Negreiros VLCC and explains the results with the tools of
Strogatz, *Nonlinear Dynamics and Chaos*. No new results are claimed.

## What is where

| Folder | What it holds |
|---|---|
| [`report/`](report) | **The report**, [report.pdf](report/report.pdf) (LaTeX source and its 7 figures alongside) |
| [`results/`](results) | **All results**: one folder per experiment (E01–E10) with its write-up and figures shown inline; [start with the table](results/README.md) |
| [`interactive/`](interactive) | The interactive lab (the link above), a single web page that plays back the computed results |
| [`src/`](src) | All code: the model (`fishtail/`), one script per experiment (`experiments/`), the sympy derivation, the report-figure and demo builders, and the tests |

## Conventions

Sign conventions follow Simos (2001): `x` forward, `y` to port, `ψ > 0` = bow to port, `α = 180°` = current from
dead ahead. Angles in radians in code, degrees on figures; time on figures is `t* = U t / L`. Figures: stable
branches solid, unstable dashed; ▲ pitchfork, ● Hopf, ◇ fold. Figures are PNG (200 dpi).

## Running locally

Python 3 with NumPy, SciPy, Matplotlib, SymPy and pytest.

```bash
cd src
python -m experiments.E03_pitchfork        # one experiment; writes its figures and numbers to results/E03_pitchfork/
python -m report_figures.make_figures      # redraw the report figures into report/figures/
python -m demos.build_demos                # rebuild the lab's data in interactive/ (several minutes)
cd ..
python -m pytest                           # test suite (141 checks), from the repository root
```
