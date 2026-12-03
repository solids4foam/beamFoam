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
#     Plots the rigidBodyEndTwist results into twist.pdf: the end twist
#     against the damped-oscillator solution, the moment balance on the body,
#     and the coupling iterations per time step. Needs numpy and matplotlib.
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
G = 2.0895e7  # shear modulus (Pa)
M = 102.57  # applied moment about x (N m)
J = 0.05  # body moment of inertia about x (kg m^2)
c = 1.0  # angular damping (N m s)

# The rod's own inertia (rho = 1 kg/m^3) is negligible against the body's, so
# the body twists as a damped oscillator J theta'' + c theta' + kt theta = M
Ip = np.pi*r**4/2
kt = G*Ip/L
thetaStatic = M/kt
omegaN = np.sqrt(kt/J)
zeta = c/(2*np.sqrt(kt*J))
omegaD = omegaN*np.sqrt(1 - zeta**2)
thetaPeak = thetaStatic*(1 + np.exp(-zeta*np.pi/np.sqrt(1 - zeta**2)))
thetaOscillator = thetaStatic*(
    1
  - np.exp(-zeta*omegaN*t)
   *(np.cos(omegaD*t) + zeta/np.sqrt(1 - zeta**2)*np.sin(omegaD*t))
)

fig, axes = plt.subplots(3, 1, sharex=True, figsize=(7, 9))

ax = axes[0]
ax.plot(t, body["rotationSumX"], "b-", lw=2, label="beamFoam")
ax.plot(t, thetaOscillator, "r--", lw=1.5, label="damped oscillator")
ax.axhline(thetaStatic, color="g", ls=":", label="static, M L/(G Ip)")
ax.axhline(thetaPeak, color="m", ls=":", label="oscillator peak")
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
ax.step(t, body["couplingIterations"], "b-", where="post")
ax.set_ylabel("Coupling iterations")
ax.yaxis.get_major_locator().set_params(integer=True)
ax.set_xlabel("Time (s)")
ax.grid(True)

fig.tight_layout()
fig.savefig("twist.pdf")
print("Written twist.pdf")

# -----------------------------------------------------------------------------
