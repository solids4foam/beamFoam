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
#     Regression test for the rigidBodyEndTwistStiff tutorial: a light body
#     welded to the end of a rod, twisted by a step moment, with monolithic
#     coupling and a dissipative Newmark scheme, 0 to 0.2 s.
#
#     Checks that the twist has settled (the swing over the last 0.05 s), and
#     only then the static twist and the moment balance, one beam solve per
#     time step, and the results against references from this tutorial's
#     first version (OpenFOAM v2312/clang). Then restarts the case from
#     t = 0.1 s and checks that the restarted run agrees with the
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

# A twist that still oscillates is not settled, and its difference from the
# static twist is not an error of the static solution. With the trapezoidal
# rule the swing over the last 0.05 s is 0.06 rad here
swing=$(awk \
    -v max="$(regression::column "$body" rotationSumX max 0.15)" \
    -v min="$(regression::column "$body" rotationSumX min 0.15)" \
    'BEGIN { printf "%.8g", max - min }')
regression::checkRange "Settled: swing of the twist after t = 0.15 s (rad)" \
    "$swing" 0 1e-6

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

regression::checkRange "Beam solves per time step (monolithic: 1)" \
    "$(regression::column "$body" couplingIterations max)" 1 1

regression::check "Final twist" \
    "$(regression::column "$body" rotationSumX final)" 1.0000186 1e-5
regression::check "Largest twist" \
    "$(regression::column "$body" rotationSumX max)" 1.56529 1e-5
regression::check "Final moment from the beam on the body" \
    "$(regression::column "$body" beamMomentX final)" -102.57 1e-5
regression::check "Final clamp moment M_x" \
    "$(regression::column "$forces" M_x final)" -102.57 1e-5

regression::checkRange "Newton iterations (at most 10% more)" \
    "$(regression::column postProcessing/0/beamConvergenceData.dat \
        nNewton sum)" 0 349

# Restart from t = 0.1 s: the body state is read back from
# 0.1/uniform/rigidBodyEnd. The written files have 8 digits
regression::restart 0.1
restartBody=restartTest/postProcessing/rigidBodyEnd/0.1/rigidBodyEnd.dat

regression::checkRange "Restart: largest difference in the twist (rad)" \
    "$(regression::columnDifference "$body" "$restartBody" rotationSumX)" \
    0 1e-6
regression::checkRange "Restart: largest difference in the beam moment (N m)" \
    "$(regression::columnDifference "$body" "$restartBody" beamMomentX)" \
    0 1e-4

regression::finish

#------------------------------------------------------------------------------
