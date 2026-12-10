#!/usr/bin/env python3
# -----------------------------------------------------------------------------
# License
#     This file is part of beamFoam, licensed under the GNU General Public
#     License <http://www.gnu.org/licenses/>.
#
# Script
#     plotResults.py
#
# Description
#     Plots the rigidBodyEndPendulumMonolithic results into pendulum.pdf: the
#     swing angle against the small-angle solution, the pin force against the
#     body's weight, and the Newton iterations per time step. Needs numpy and
#     matplotlib.
#
#     $ python3 plotResults.py
#
# -----------------------------------------------------------------------------

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


def readTable(fileName):
    """Read a postProcessing table into a dict of columns, by header name"""
    names = None
    rows = []
    with open(fileName) as f:
        for line in f:
            words = line.split()
            if not words:
                continue
            if words[0].startswith("#"):
                names = [w for w in words if w != "#"]
                names[0] = names[0].lstrip("#")
                continue
            rows.append([float(w) for w in words])
    data = np.array(rows)
    return {name: data[:, i] for i, name in enumerate(names)}


os.chdir(os.path.dirname(os.path.abspath(__file__)))

bodyFile = "postProcessing/rigidBodyEnd/0/rigidBodyEnd.dat"
if not os.path.isfile(bodyFile):
    sys.exit("No " + bodyFile + ": run the case first")

body = readTable(bodyFile)
t = body["Time"]

# Case values (constant/beamProperties, constant/g)
m = 10.0  # body mass (kg)
J = 10.0  # body moment of inertia about its centre of mass (kg m^2)
d = 1.0  # pin to centre of mass (m)
g = 9.81  # gravity (m/s^2)
omega0 = 0.1  # initial angular velocity (rad/s)

# Small-angle compound pendulum, starting at theta = 0 with omega0
Omega = np.sqrt(m*g*d/(J + m*d**2))
thetaSmallAngle = omega0/Omega*np.sin(Omega*t)

fig, axes = plt.subplots(3, 1, sharex=True, figsize=(7, 9))

ax = axes[0]
ax.plot(t, body["rotationSumZ"], "b-", lw=2, label="beamFoam")
ax.plot(t, thetaSmallAngle, "r--", lw=1.5, label="small-angle pendulum")
ax.set_ylabel("Swing angle (rad)")
ax.legend(loc="lower left")
ax.grid(True)

# Gravity, applied at t = 0, starts an undamped axial vibration of the rod
# and body (amplitude m g; period 7.09 ms, 7.53 ms with the trapezoidal rule
# at this time step): show its running mean over 0.5 s too
force = body["beamForceX"]
nWindow = int(round(0.5/(t[1] - t[0])))
forceMean = np.convolve(force, np.ones(nWindow)/nWindow, mode="valid")
tMean = t[nWindow//2:nWindow//2 + len(forceMean)]

ax = axes[1]
ax.plot(t, force, color="lightsteelblue", lw=0.3, label="force from the beam")
ax.plot(tMean, forceMean, "b-", lw=2, label="its 0.5 s running mean")
ax.axhline(-m*g, color="r", ls="--", label="-m g")
ax.set_ylabel("Pin force on the body, x (N)")
ax.legend(loc="lower right")
ax.grid(True)

# One beam solve per time step: show its Newton iterations
work = readTable("postProcessing/0/beamConvergenceData.dat")

ax = axes[2]
ax.step(work["Time"], work["nNewton"], "b-", lw=0.5, where="post")
ax.set_ylabel("Newton iterations")
ax.yaxis.get_major_locator().set_params(integer=True)
ax.set_xlabel("Time (s)")
ax.grid(True)

fig.tight_layout()
fig.savefig("pendulum.pdf")
print("Written pendulum.pdf")

# -----------------------------------------------------------------------------
