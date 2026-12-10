# rigidBodyEndPendulum: a rigid body pinned to a rod end

## Overview

A compound pendulum: a rigid body (`rigidBodyEnd`) is **pinned** to the end of
a short, stiff rod and swings under gravity. The pin passes a force but no
moment, so the body turns freely about the rod end, and the force acts on the
body through the arm from its centre of mass to the pin. For small angles the
period is

```text
T = 2 pi sqrt((J + m d^2)/(m g d))
```

with d the distance from the pin to the centre of mass. The case checks the
lever-arm terms of the coupling (offset centre of mass), gravity on the body,
and the pin joint. The body and the beam are solved in turn (partitioned
coupling); `rigidBodyEndPendulumMonolithic` is the same case with monolithic
coupling.

```sh
./Allrun
./Allclean
```

---

## Setup

x points down. The rod hangs along +x from its clamp, and the body hangs from
the rod end, with its centre of mass further down. It swings in the x-y plane.

| Quantity | Value |
| --- | --- |
| Rod | length 0.5 m along +x, radius 0.05 m, 20 cells |
| Rod material | E = 5e8 Pa, G = 1.923e8 Pa, rho = 1 kg/m³ |
| Body | m = 10 kg, J = 10 kg m², centre of mass (1.5 0 0): d = 1 m |
| Gravity | g = (9.81 0 0) m/s² |
| Initial motion | angular velocity 0.1 rad/s about z, amplitude 0.045 rad |
| Small-angle period T | 2.8370 s |
| Time | dt = 1e-3 s to 9 s, trapezoidal Newmark (beta 0.25, gamma 0.5) |
| Coupling | `nCouplingIterations 20`, `couplingTolerance 1e-10` |

The rod end needs a zero moment Theta condition (`momentBeamRotationNR` with
`moment uniform (0 0 0)`), so that it is free to rotate. A pinned body with a
condition that fixes the rotation stops with an error. The initial velocity
of the centre of mass, `angularVelocity ^ (1 0 0)`, keeps the pin at rest.

The partitioned stability number beta dt² k/m at the pin is 0.2 along the rod
(k = E A/L) and 0.003 across it (k = 3 E I/L³, m = 1/(1/m + d²/J)), so the
coupling converges in about 10 iterations per time step.

The body is advanced with the beam's Newmark parameters, `newmarkBeta(W)` and
`newmarkGamma(W)` in `d2dt2Schemes` in `system/fvSchemes`.

---

## Output

`postProcessing/rigidBodyEnd/0/rigidBodyEnd.dat` has the body's motion and
the force from the beam, one line per time step (see `rigidBodyEndTwist`).

`postProcessing/0/beamConvergenceData.dat` has the solver work per time step:
`nBeamSolves` is the number of coupling iterations (beam solves), and
`nNewton` the Newton iterations summed over them.

---

## Results

`rotationSumZ` in `postProcessing/rigidBodyEnd/0/rigidBodyEnd.dat` is the
swing angle. Its zero crossings over 3 periods give T = 2.83796 s, 3.4e-4
above the small-angle value. The amplitude (1.3e-4) and the rod's small
flexibility (the pin moves by 4e-5 m) account for the difference.

Restarted at t = 4.5 s and run on to 9 s, the body motion agrees with the
uninterrupted run to the precision of the written files (1e-9 rad).

---

## Plots

If `python3` has numpy and matplotlib, `./Allrun` ends by writing
`pendulum.pdf`; otherwise run `plotResults.py` after the case with a Python
that has them. It shows, against time:

- the swing angle, with the small-angle solution (omega0/Omega) sin(Omega t).
  They differ by at most 2.9e-4 rad after 3 periods, from the 3.4e-4 longer
  period;
- the pin force on the body. Gravity, applied at t = 0, starts an undamped
  axial vibration of the rod and body, so the force swings between 0 and
  -2 m g. Its running mean over 0.5 s stays within 0.6 N of -m g = -98.1 N.
  The vibration's physical period is 7.09 ms (k = EA/L = 7.854e6 N/m,
  m = 10 kg). The time step resolves it with only about 7 steps per period,
  and the trapezoidal rule lengthens it to 7.53 ms; the body motion and the
  mean pin force are not affected;
- the coupling iterations per time step.
