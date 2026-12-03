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
#     Regression test for the rigidBodyEndBend tutorial: a rod clamped at one
#     end, with a rigid body welded to the other, bent into a quarter circle
#     by a step moment M = EI pi/(2L) on the body, 0 to 3 s.
#
#     Checks the final tip position against the quarter circle, x = y = 2L/pi,
#     the body's rotation and orientation against pi/2, the moment balance on
#     the body and at the clamp, that every time step's coupling iterations
#     converged, and the results against references from this tutorial's
#     first version (OpenFOAM v2312/clang). Then restarts the case from
#     t = 1.5 s and checks that the restarted run agrees with the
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

# Quarter circle of radius R = 2L/pi, L = 2 m: the tip, at x = L, y = 0 on
# the straight rod, moves to x = y = R and turns by pi/2. The tip position
# converges at second order in the mesh: 1.3e-4 of R with 40 cells, 3.2e-5
# with 80
radius=$(awk 'BEGIN { printf "%.8g", 2*2/atan2(0, -1) }')
halfPi=$(awk 'BEGIN { printf "%.8g", atan2(0, -1)/2 }')
tipX=$(awk -v d="$(regression::column "$body" dispX final)" \
    'BEGIN { printf "%.8g", 2 + d }')

regression::check "Final tip x vs 2L/pi (m)" "$tipX" "$radius" 2e-4
regression::check "Final tip y vs 2L/pi (m)" \
    "$(regression::column "$body" dispY final)" "$radius" 2e-4
regression::check "Final body rotation vs pi/2 (rad)" \
    "$(regression::column "$body" rotationSumZ final)" "$halfPi" 1e-6

# The orientation Q (body to global axes) turns the body x axis onto global y
regression::check "Final orientation Qxx" \
    "$(regression::column "$body" Qxx final)" 0 0 1e-6
regression::check "Final orientation Qyx" \
    "$(regression::column "$body" Qyx final)" 1 1e-6

# M = EI pi/(2L), with EI = E pi r^4/4: E = 5.4326e7 Pa, r = 0.05 m. The beam
# balances it on the body and at the clamp, and passes no force
moment=$(awk 'BEGIN {
    pi = atan2(0, -1)
    printf "%.8g", 5.4326e7*pi*0.05^4/4*pi/(2*2)
}')
regression::check "Final moment from the beam on the body vs -M" \
    "$(regression::column "$body" beamMomentZ final)" "-$moment" 1e-6
regression::check "Final clamp moment M_z vs -M" \
    "$(regression::column "$forces" M_z final)" "-$moment" 1e-6
for component in X Y
do
    regression::check "Final force from the beam on the body, $component" \
        "$(regression::column "$body" beamForce$component final)" 0 0 1e-6
done

regression::check "Time steps whose coupling did not converge" \
    "$(regression::column "$body" nNotConverged final)" 0 0
regression::checkRange "Coupling iterations per time step" \
    "$(regression::column "$body" couplingIterations max)" 1 10

regression::check "Final tip displacement, x" \
    "$(regression::column "$body" dispX final)" -0.72692408 1e-5
regression::check "Final tip displacement, y" \
    "$(regression::column "$body" dispY final)" 1.2730759 1e-5
regression::check "Largest body rotation" \
    "$(regression::column "$body" rotationSumZ max)" 1.58634 1e-5

regression::checkRange "Newton iterations (at most 10% more)" \
    "$(regression::column postProcessing/0/beamConvergenceData.dat \
        nNewton sum)" 0 11001

# Restart from t = 1.5 s, with the body turned by about pi/2: the body state,
# including its orientation, is read back from 1.5/uniform/rigidBodyEnd. The
# written files have 8 digits: the restarted run differs by 1e-7 in the
# rotation and 9e-5 N m in the moment. Restarting without the body state
# gives 1.6 rad and 1.3 m, as the rotation and displacement start from zero
regression::restart 1.5
restartBody=restartTest/postProcessing/rigidBodyEnd/1.5/rigidBodyEnd.dat

regression::checkRange "Restart: largest difference in the rotation (rad)" \
    "$(regression::columnDifference "$body" "$restartBody" rotationSumZ)" \
    0 1e-6
regression::checkRange "Restart: largest difference in the tip y (m)" \
    "$(regression::columnDifference "$body" "$restartBody" dispY)" \
    0 1e-6
regression::checkRange "Restart: largest difference in the beam moment (N m)" \
    "$(regression::columnDifference "$body" "$restartBody" beamMomentZ)" \
    0 1e-3

regression::finish

#------------------------------------------------------------------------------
