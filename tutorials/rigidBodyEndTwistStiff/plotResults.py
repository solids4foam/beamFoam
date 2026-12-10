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
#     Plots the rigidBodyEndTwistStiff results into twistStiff.pdf: the end
#     twist against the static twist, the moment balance on the body, and the
#     Newton iterations per time step. Needs numpy and matplotlib.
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
work = readTable("postProcessing/0/beamConvergenceData.dat")
t = body["Time"]

# Case values (constant/beamProperties)
L = 2.0  # rod length (m)
r = 0.05  # rod radius (m)
G = 2.0895e7  # shear modulus (Pa)
M = 102.57  # applied moment about x (N m)

thetaStatic = M*L/(G*np.pi*r**4/2)

fig, axes = plt.subplots(3, 1, sharex=True, figsize=(7, 9))

ax = axes[0]
ax.plot(t, body["rotationSumX"], "b-", lw=2, label="beamFoam")
ax.axhline(thetaStatic, color="g", ls=":", label="static, M L/(G Ip)")
ax.set_ylabel("End twist (rad)")
ax.legend(loc="lower right")
ax.grid(True)

ax = axes[1]
ax.plot(t, body["beamMomentX"], "b-", lw=2, label="moment from the beam")
ax.axhline(-M, color="g", ls=":", label="-M (applied moment)")
ax.set_ylabel("Moment on the body, x (N m)")
ax.legend(loc="upper right")
ax.grid(True)

ax = axes[2]
ax.step(work["Time"], work["nNewton"], "b-", where="post")
ax.set_ylabel("Newton iterations")
ax.yaxis.get_major_locator().set_params(integer=True)
ax.set_xlabel("Time (s)")
ax.grid(True)

fig.tight_layout()
fig.savefig("twistStiff.pdf")
print("Written twistStiff.pdf")

# -----------------------------------------------------------------------------
