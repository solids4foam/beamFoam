#!/bin/bash
#------------------------------------------------------------------------------
# License
#     This file is part of beamFoam, licensed under the GNU General Public
#     License <http://www.gnu.org/licenses/>.
#
# Script
#     regressionTest.sh
#
# Description
#     Regression test for the rigidBodyEndTwist tutorial: a rod clamped at one
#     end, with a rigid body welded to the other, twisted by a step moment on
#     the body until the angular damping settles it, 0 to 1.5 s.
#
#     Checks the final twist against the static twist M L/(G Ip), the moment
#     balance on the body and at the clamp, that every time step's coupling
#     iterations converged, and the results against references from this
#     tutorial's first version (OpenFOAM v2312/clang). Then restarts the case
#     from t = 0.76 s and checks that the restarted run agrees with the
#     uninterrupted one.
#
#     $ ./regressionTest.sh [--check-only]
#
#------------------------------------------------------------------------------

cd "${0%/*}" || exit 1
. ../RegressionFunctions

regression::run "$@"

body=postProcessing/rigidBodyEnd/0/rigidBodyEnd.dat
forces=postProcessing/0/beamForcesMoments_left.dat

# Static twist theta = M L/(G Ip), with Ip = pi r^4/2: M = 102.57 N m,
# L = 2 m, G = 2.0895e7 Pa, r = 0.05 m
thetaStatic=$(awk 'BEGIN {
    pi = atan2(0, -1)
    printf "%.8g", 102.57*2/(2.0895e7*pi*0.05^4/2)
}')
regression::check "Final twist vs M L/(G Ip) (rad)" \
    "$(regression::column "$body" rotationSumX final)" "$thetaStatic" 1e-4

# The beam balances the applied moment, on the body and at the clamp
regression::check "Final moment from the beam on the body vs -M" \
    "$(regression::column "$body" beamMomentX final)" -102.57 1e-4
regression::check "Final clamp moment M_x vs -M" \
    "$(regression::column "$forces" M_x final)" -102.57 1e-4

regression::check "Time steps whose coupling did not converge" \
    "$(regression::column "$body" nNotConverged final)" 0 0
regression::checkRange "Coupling iterations per time step (README: 2 to 4)" \
    "$(regression::column "$body" couplingIterations max)" 1 5

regression::check "Final twist" \
    "$(regression::column "$body" rotationSumX final)" 1.0000189 1e-5
regression::check "Largest twist" \
    "$(regression::column "$body" rotationSumX max)" 1.49123 1e-5
regression::check "Final moment from the beam on the body" \
    "$(regression::column "$body" beamMomentX final)" -102.57035 1e-5
regression::check "Final clamp moment M_x" \
    "$(regression::column "$forces" M_x final)" -102.56774 1e-5

regression::checkRange "Newton iterations (at most 10% more)" \
    "$(regression::column postProcessing/0/beamConvergenceData.dat \
        nNewton sum)" 0 7565

# Restart from t = 0.76 s: the body state is read back from
# 0.76/uniform/rigidBodyEnd. The written files have 8 digits
regression::restart 0.76
restartBody=restartTest/postProcessing/rigidBodyEnd/0.76/rigidBodyEnd.dat

regression::checkRange "Restart: largest difference in the twist (rad)" \
    "$(regression::columnDifference "$body" "$restartBody" rotationSumX)" \
    0 1e-6
regression::checkRange "Restart: largest difference in the beam moment (N m)" \
    "$(regression::columnDifference "$body" "$restartBody" beamMomentX)" \
    0 1e-4

regression::finish

#------------------------------------------------------------------------------
