# rigidBodyEndBend: a rod bent into a quarter circle by a welded rigid body

## Overview

A rod is clamped at one end, and a rigid body (`rigidBodyEnd`) is **welded**
to the other: the rod's end face turns with the body, and the rod's end
moment acts back on the body. A step moment about z, applied to the body,
bends the rod. A constant end moment gives constant curvature M/(EI), so with

```text
M = EI pi/(2L)
```

the rod settles on a quarter circle of radius R = 2L/pi: the tip moves from
(L, 0) to (R, R), and the body turns by pi/2. The moment stays along z as the
body turns, so this static solution is exact at large rotation. Unlike
`rigidBodyEndTwist`, where the rotation is about the rod axis and the end
does not move, the welded joint here has to pass a large rotation of the end
face and a large end displacement together.

The body and the beam are solved in turn (partitioned coupling), with
coupling iterations in each time step until the body motion changes by less
than `couplingTolerance`.

```sh
./Allrun
./Allclean
```

---

## Setup

| Quantity | Value |
| --- | --- |
| Rod | length 2 m along +x, radius 0.05 m, 40 cells |
| Rod material | E = 5.4326e7 Pa, G = 2.0895e7 Pa, rho = 1 kg/m³ |
| Bending stiffness EI | 266.67 N m² |
| Body | mass 1 kg, J = 0.05 kg m², centre of mass at the rod end |
| Applied moment M | (0 0 209.4438) N m = EI pi/(2L) |
| Damping on the body | linear 14 N s/m, angular 5 N m s |
| Time | dt = 1e-3 s to 3 s, Newmark beta 0.3025, gamma 0.6 |
| Coupling | `nCouplingIterations 20`, `couplingTolerance 1e-10` |

The left end is clamped (`fixedValue` W and Theta). The right end has
`fixedValue` W and Theta conditions, which the body sets in every coupling
iteration.

The damping on the body settles the motion: about the straight rod, the
damping ratio is 0.8 in the slow mode (9.9 rad/s, mostly tip translation) and
0.5 in the fast mode (105 rad/s, mostly tip rotation). The Newmark parameters
add numerical damping (gamma > 0.5), which removes the vibration of the light
rod itself, started by the step moment. With the trapezoidal rule (beta 0.25,
gamma 0.5) the body settles on the same shape, but the end moment keeps
swinging by a few N m. The body is advanced with the beam's Newmark
parameters, `newmarkBeta(W)` and `newmarkGamma(W)` in `d2dt2Schemes` in
`system/fvSchemes`.

---

## Output

`postProcessing/rigidBodyEnd/0/rigidBodyEnd.dat` has one line per time step:
the body's displacement (the tip displacement, as the centre of mass is at
the tip), velocity and acceleration, the force from the beam, the coupling
iterations used and whether they converged, the orientation `Q` (9 entries,
body to global axes), `rotationSum` (the sum of the step rotation vectors,
which for this rotation about z is the body's rotation angle), the angular
velocity, and the torque and moment from the beam on the body.

`postProcessing/0/beamForcesMoments_left.dat` has the reaction at the clamp.

The body state is also written to `<time>/uniform/rigidBodyEnd` at every
write time, and read back when the run is restarted from that time.

---

## Results

At t = 3 s:

- the body has turned by 1.5707963 rad, pi/2 to 3e-8 rad, and `Q` turns the
  body x axis onto global y (`Qxx` 2e-9, `Qyx` 1);
- the tip is at x = y = 1.2730759 m, against 2L/pi = 1.2732395 m. The
  difference, 1.6e-4 m, is the mesh error: with 80 cells it is 4.1e-5 m, a
  quarter, so the tip position converges at second order;
- the moment from the beam on the body (`beamMomentZ`) and at the clamp
  (`M_z`) are -209.4438 N m, balancing the applied moment, and the force
  from the beam on the body is below 2e-9 N;
- the body overshoots pi/2 by 1% (1.5863 rad), and every time step
  converged, in 1.6 coupling iterations on average (7 at most).

Restarted at t = 1.5 s and run on to 3 s, the run agrees with the
uninterrupted one to the precision of the written files (1e-7 rad in the
rotation, 1e-7 m in the tip position).

---

## Plots

If `python3` has numpy and matplotlib, `./Allrun` ends by writing `bend.pdf`;
otherwise run `plotResults.py` after the case with a Python that has them. It
shows, against time:

- the body rotation, settling on pi/2;
- the tip position, x and y, settling on 2L/pi;
- the moment from the beam on the body, settling on -M;
- the coupling iterations per time step.
