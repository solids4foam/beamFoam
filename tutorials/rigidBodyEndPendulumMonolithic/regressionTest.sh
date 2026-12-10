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
#     Regression test for the rigidBodyEndPendulumMonolithic tutorial: the
#     compound pendulum of rigidBodyEndPendulum, with the body solved in the
#     beam's Newton system (monolithic coupling), 0 to 9 s.
#
#     Checks the finite-difference check of the coupling blocks in the first
#     time step, one beam solve per time step, the period against the
#     small-angle period, that the pin passes no moment and carries the
#     body's weight on average, the results against those of the partitioned
#     coupling in rigidBodyEndPendulum, and against references from this
#     tutorial's first version (OpenFOAM v2312/clang). Then restarts the case
#     from t = 4.5 s and checks that the restarted run agrees with the
#     uninterrupted one.
#
#     $ ./regressionTest.sh [--check-only]
#
#------------------------------------------------------------------------------

cd "${0%/*}" || exit 1
. ../RegressionFunctions

regression::run "$@"

body=postProcessing/rigidBodyEnd/0/rigidBodyEnd.dat

# jacobianCheck 1: every column of the coupling blocks agrees with its
# central finite difference, in the first two Newton iterations
jacobianDifference=$(awk '
    /Jacobian check: largest relative difference/ {
        n++
        if ($NF > d) d = $NF
    }
    END {
        if (n != 2) { print "missing"; exit 1 }
        printf "%.8g", d
    }
' log.beamFoam)
regression::checkRange "Jacobian check: largest relative difference" \
    "$jacobianDifference" 0 1e-6

regression::checkRange "Beam solves per time step (monolithic: 1)" \
    "$(regression::column "$body" couplingIterations max)" 1 1

# Period from the zero crossings of the swing angle, after the start
period=$(awk '
    function isNumber(s) { return s ~ /^[-+]?[0-9.]+([eE][-+]?[0-9]+)?$/ }
    !isNumber($1) {
        offset = ($1 == "#") ? 1 : 0
        for (i = 1 + offset; i <= NF; i++)
        {
            if ($i == "rotationSumZ") { col = i - offset }
        }
        next
    }
    {
        t = $1
        y = $col
        if (started && t > 0.1 && yPrev*y < 0)
        {
            tCross = tPrev + (t - tPrev)*yPrev/(yPrev - y)
            if (!n) tFirst = tCross
            tLast = tCross
            n++
        }
        started = 1
        tPrev = t
        yPrev = y
    }
    END {
        if (n < 3) { print "missing"; exit 1 }
        printf "%.8g", 2*(tLast - tFirst)/(n - 1)
    }
' "$body")

# Small-angle period 2 pi sqrt((J + m d^2)/(m g d)): J = 10 kg m^2,
# m = 10 kg, d = 1 m, g = 9.81 m/s^2. The amplitude and the rod's flexibility
# lengthen it by 3.4e-4
periodSmallAngle=$(awk 'BEGIN {
    printf "%.8g", 2*atan2(0, -1)*sqrt((10 + 10*1^2)/(10*9.81*1))
}')
regression::check "Period vs small-angle period (s)" \
    "$period" "$periodSmallAngle" 1e-3

# A pin passes a force but no moment
for component in X Y Z
do
    regression::check "Largest moment from the beam on the body, $component" \
        "$(regression::column "$body" beamMoment$component maxabs)" 0 0 1e-12
done

# The pin carries the weight m g = 98.1 N on average (the rod's axial
# vibration, started by gravity at t = 0, averages out)
meanPinForce=$(awk -v n="$(grep -c '^[0-9]' "$body")" \
    -v s="$(regression::column "$body" beamForceX sum)" \
    'BEGIN { printf "%.8g", s/n }')
regression::check "Mean force from the beam on the body vs -m g (N)" \
    "$meanPinForce" -98.1 1e-3

# The partitioned coupling of rigidBodyEndPendulum solves the same equations:
# its references (regressionTest.sh there), to the tolerance of its coupling
# iterations
regression::check "Period vs partitioned coupling" "$period" 2.837959 1e-6
regression::check "Final swing angle vs partitioned coupling" \
    "$(regression::column "$body" rotationSumZ final)" 0.039738322 1e-6
regression::check "Final angular velocity vs partitioned coupling" \
    "$(regression::column "$body" omegaZ final)" 0.047725845 1e-5

regression::check "Period" "$period" 2.8379593 1e-5
regression::check "Largest swing angle" \
    "$(regression::column "$body" rotationSumZ maxabs)" 0.045147 1e-5
regression::check "Final swing angle" \
    "$(regression::column "$body" rotationSumZ final)" 0.039738322 1e-5
regression::check "Final angular velocity" \
    "$(regression::column "$body" omegaZ final)" 0.047725939 1e-5
regression::check "Final centre of mass displacement, y" \
    "$(regression::column "$body" dispY final)" 0.039760488 1e-5
regression::check "Mean force from the beam on the body" \
    "$meanPinForce" -98.104667 1e-5

regression::checkRange "Newton iterations (at most 10% more)" \
    "$(regression::column postProcessing/0/beamConvergenceData.dat \
        nNewton sum)" 0 29692

# Restart from t = 4.5 s: the body state is read back from
# 4.5/uniform/rigidBodyEnd. As in rigidBodyEndPendulum, the rod's undamped
# axial vibration keeps the rounding of the 8-digit files in the pin force.
# With 17 digits the restarted run is identical to the uninterrupted one
regression::restart 4.5
restartBody=restartTest/postProcessing/rigidBodyEnd/4.5/rigidBodyEnd.dat

regression::checkRange "Restart: largest difference in the swing angle (rad)" \
    "$(regression::columnDifference "$body" "$restartBody" rotationSumZ)" \
    0 1e-7
regression::checkRange "Restart: largest difference in the pin force (N)" \
    "$(regression::columnDifference "$body" "$restartBody" beamForceX)" \
    0 0.1

regression::finish

#------------------------------------------------------------------------------
