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
#     Plots the rigidBodyEndBend results into bend.pdf: the body rotation and
#     the tip position against the quarter circle, the moment balance on the
#     body, and the coupling iterations per time step. Needs numpy and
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

# Case values (constant/beamProperties)
L = 2.0  # rod length (m)
r = 0.05  # rod radius (m)
E = 5.4326e7  # Young's modulus (Pa)

# A constant end moment M = EI pi/(2L) bends the rod into a quarter circle
# of radius R = 2L/pi: the tip moves from (L, 0) to (R, R) and turns by pi/2
EI = E*np.pi*r**4/4
M = EI*np.pi/(2*L)
R = 2*L/np.pi

fig, axes = plt.subplots(4, 1, sharex=True, figsize=(7, 11))

ax = axes[0]
ax.plot(t, body["rotationSumZ"], "b-", lw=2, label="beamFoam")
ax.axhline(np.pi/2, color="r", ls="--", label="pi/2")
ax.set_ylabel("Body rotation about z (rad)")
ax.legend(loc="lower right")
ax.grid(True)

ax = axes[1]
ax.plot(t, L + body["dispX"], "b-", lw=2, label="tip x")
ax.plot(t, body["dispY"], "g-", lw=2, label="tip y")
ax.axhline(R, color="r", ls="--", label="2L/pi")
ax.set_ylabel("Tip position (m)")
ax.legend(loc="upper right")
ax.grid(True)

ax = axes[2]
ax.plot(t, body["beamMomentZ"], "b-", lw=2, label="moment from the beam")
ax.axhline(-M, color="r", ls="--", label="-M (applied moment)")
ax.set_ylabel("Moment on the body, z (N m)")
ax.legend(loc="upper right")
ax.grid(True)

ax = axes[3]
ax.step(t, body["couplingIterations"], "b-", where="post")
ax.set_ylabel("Coupling iterations")
ax.yaxis.get_major_locator().set_params(integer=True)
ax.set_xlabel("Time (s)")
ax.grid(True)

fig.tight_layout()
fig.savefig("bend.pdf")
print("Written bend.pdf")

# -----------------------------------------------------------------------------
