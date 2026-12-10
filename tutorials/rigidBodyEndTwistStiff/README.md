# rigidBodyEndTwistStiff: a light welded body, solved monolithically

## Overview

The rod of `rigidBodyEndTwist`, clamped at one end, with a rigid body
(`rigidBodyEnd`) **welded** to the other and a step moment about the rod
axis applied to the body. Here the body is 10000 times lighter in rotation
(J = 5e-6 kg m²), so the torsional mode of rod and body is at 4529 rad/s,
4.5 rad per time step: far too fast for the time step to resolve. The case
settles on the static twist, which for a circular rod is exact at any twist:

```text
theta = M L/(G Ip)
```

The case shows two things:

- **Monolithic coupling** (`rigidBodyCoupling monolithic`), with the body's
  increments solved in the beam's Newton system, is not limited by the
  stiffness-to-inertia ratio of the coupling. The partitioned coupling of
  `rigidBodyEndTwist` fails here (see Results).
- **Settling.** A mode the time step does not resolve is not damped by the
  trapezoidal rule, so the twist would keep oscillating. A dissipative
  Newmark scheme damps it, and the regression test checks that the twist
  has settled before it compares it with the static twist.

```sh
./Allrun
./Allclean
```

---

## Setup

| Quantity | Value |
| --- | --- |
| Rod | as `rigidBodyEndTwist`: 2 m, radius 0.05 m, 40 cells |
| Torsional stiffness kt = G Ip/L | 102.57 N m/rad |
| Body | mass 1 kg, J = 5e-6 kg m², centre of mass at the rod end |
| Applied moment M | (102.57 0 0) N m: static twist 1 rad |
| Angular damping c | 0.005 N m s: damping ratio c/(2 sqrt(kt J)) = 0.11 |
| Time | dt = 1e-3 s to 0.2 s |
| Newmark | beta 0.3025, gamma 0.6 (dissipative) |
| Coupling | `rigidBodyCoupling monolithic` |

The partitioned stability number beta dt² kt/J (`rigidBodyEnd.H`) is 6.2,
against 5.1e-4 in `rigidBodyEndTwist`.

The Newmark parameters, `newmarkBeta(W)` and `newmarkGamma(W)` in
`d2dt2Schemes` in `system/fvSchemes`, are used by the beam and the body.
With gamma > 1/2 and beta = (gamma + 1/2)²/4 the scheme stays
unconditionally stable and damps the modes that the time step does not
resolve, at the cost of first-order accuracy in time (the trapezoidal rule,
gamma = 1/2, is second order). The case settles on a static state, which
the damping does not change.

---

## Output

`postProcessing/rigidBodyEnd/0/rigidBodyEnd.dat` has the body's motion and
the moment from the beam, one line per time step (see `rigidBodyEndTwist`).
Its `couplingIterations` column is 1, the one beam solve per time step.

`postProcessing/0/beamConvergenceData.dat` has the Newton iterations per
time step (`nNewton`).

---

## Results

With monolithic coupling and the dissipative scheme:

- the twist overshoots to 1.565 rad in the second time step, is within
  1e-3 rad of its final value after 0.033 s and within 1e-6 rad after
  0.069 s;
- at t = 0.2 s the twist (`rotationSumX`) is 1.0000186 rad, against 1 rad
  static (the same 1.9e-5 as in `rigidBodyEndTwist`), and the moment from
  the beam on the body is -102.570 N m, balancing the applied moment;
- 317 Newton iterations in 200 time steps (at most 2 per time step).

Restarted at t = 0.1 s and run on to 0.2 s, the run agrees with the
uninterrupted one.

The same case in other set-ups (not part of the tutorial):

- With the trapezoidal rule (beta 0.25, gamma 0.5) the twist does **not
  settle**: it still swings by 0.065 rad over 0.15 to 0.2 s, and by 0.027 rad
  over 0.45 to 0.5 s. Its value at 0.2 s is an unsettled transient, not an
  error of the static solution.
- With partitioned coupling and `couplingRelaxation 1` or 0.5, the coupling
  iterations do not converge, and the beam solve diverges in the second or
  third time step. With `couplingRelaxation 0.2` the coupling iterations
  converge, but to a spurious solution in which the body turns by about
  4 pi in every time step (the twist reaches 2500 rad at 0.2 s). The welded
  end follows only the body's orientation, which repeats every 2 pi, so it
  cannot rule that solution out. The monolithic Newton iterations start from
  the body's last state and stay on the physical solution.

---

## Plots

If `python3` has numpy and matplotlib, `./Allrun` ends by writing
`twistStiff.pdf`; otherwise run `plotResults.py` after the case with a Python
that has them. It shows, against time, the end twist with the static twist,
the moment from the beam on the body with the applied moment, and the
Newton iterations per time step.
