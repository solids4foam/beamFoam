# rigidBodyEndPendulumMonolithic: the pinned pendulum, solved monolithically

## Overview

The compound pendulum of `rigidBodyEndPendulum`: a rigid body
(`rigidBodyEnd`) is **pinned** to the end of a short, stiff rod and swings
under gravity, with the small-angle period

```text
T = 2 pi sqrt((J + m d^2)/(m g d))
```

Here the body is solved with **monolithic** coupling
(`rigidBodyCoupling monolithic`): its translation and rotation increments
are unknowns of the beam's Newton system, next to those of the rod cells.
Each time step has one beam solve, with no coupling iterations. The body's
force and moment balances are linearised exactly, including their
dependence on the rod cell next to the pin and the lever-arm terms of the
offset centre of mass, so the Newton iterations converge as for the beam
alone.

The two couplings solve the same equations, so this case should give the
results of `rigidBodyEndPendulum` to the tolerance of its coupling
iterations, with less work.

```sh
./Allrun
./Allclean
```

---

## Setup

As in `rigidBodyEndPendulum`, x points down; see its README for the rod,
body, gravity and initial motion. The differences are in the
`coupledTotalLagNewtonRaphsonBeamCoeffs` of `constant/beamProperties`:

| Entry | Value |
| --- | --- |
| `rigidBodyCoupling` | `monolithic` |
| `jacobianCheck` | 1: check the coupling blocks in the first time step |

The partitioned coupling controls (`nCouplingIterations`,
`couplingTolerance`, `couplingRelaxation`) are not used by the monolithic
coupling, and the partitioned stability limit (`rigidBodyEnd.H`) does not
apply.

`jacobianCheck 1` compares, in the first two Newton iterations of the first
time step, every column of the coupling blocks with its central finite
difference: the body translation and rotation columns of the rod cell's and
the body's rows, and the rod cell displacement and rotation columns of the
body's rows. The check is printed in `log.beamFoam`, and leaves the solution
unchanged (the run is identical without it).

---

## Output

`postProcessing/rigidBodyEnd/0/rigidBodyEnd.dat` has the body's motion and
the force from the beam, one line per time step (see `rigidBodyEndTwist`).
Its `couplingIterations` column is 1, the one beam solve per time step.

`postProcessing/0/beamConvergenceData.dat` has the solver work per time step:
`nNewton` is the Newton iterations of the beam solve, which include the
body.

---

## Results

- Jacobian check: every column agrees with its finite difference to
  1.1e-8 or better.
- The swing angle (`rotationSumZ`) gives T = 2.83796 s from its zero
  crossings over 3 periods, 3.4e-4 above the small-angle value, as in
  `rigidBodyEndPendulum`.
- Against `rigidBodyEndPendulum` (partitioned coupling, `couplingTolerance
  1e-10`), the body position differs by at most 3.1e-9 m (7e-8 of the swing)
  and the swing angle by 1e-9 rad over the 9 s. The pin force differs by up
  to 0.025 N of 196 N, in the rod's undamped axial vibration (see
  `rigidBodyEndPendulum`).
- Work: 26993 Newton iterations (3 per time step, 2 in a few), against
  210296 Newton iterations in 87139 beam solves for the partitioned
  coupling.

Restarted at t = 4.5 s and run on to 9 s, the body motion agrees with the
uninterrupted run to the precision of the written files (1e-9 rad). With
`writePrecision 17` the restarted run is identical to the uninterrupted one.

---

## Plots

If `python3` has numpy and matplotlib, `./Allrun` ends by writing
`pendulum.pdf`; otherwise run `plotResults.py` after the case with a Python
that has them. It shows, against time, the swing angle with the small-angle
solution, the pin force on the body with its running mean (as in
`rigidBodyEndPendulum`), and the Newton iterations per time step.
