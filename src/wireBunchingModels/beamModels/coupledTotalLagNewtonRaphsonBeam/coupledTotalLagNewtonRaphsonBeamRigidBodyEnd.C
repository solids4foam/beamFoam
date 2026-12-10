/*---------------------------------------------------------------------------*\
License
    This file is part of beamFoam.

    beamFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    beamFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with beamFoam.  If not, see <http://www.gnu.org/licenses/>.

Description
    Coupling between the beam and a rigidBodyEnd (see rigidBodyEnd.H):
    partitioned, with the body and the beam solved in turn and coupling
    iterations within each time step, or monolithic, with the body's
    increments solved in the beam's Newton system.

    The body sets the beam end displacement through a fixedValue W
    condition on its patch (and, for a welded joint, the end rotation
    through a fixedValue Theta condition). The beam returns the end-face
    force (and, for a welded joint, the end moment).

\*---------------------------------------------------------------------------*/

#include "coupledTotalLagNewtonRaphsonBeam.H"
#include "fixedValueFvPatchFields.H"
#include "momentBeamRotationNRFvPatchVectorField.H"
#include "pseudoVector.H"
#include "spinTensor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace beamModels
{

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void coupledTotalLagNewtonRaphsonBeam::readRigidBodyEnd()
{
    const dictionary& coeffs = beamProperties();

    if (!coeffs.found("rigidBodyEnd"))
    {
        return;
    }

    if (Pstream::parRun())
    {
        FatalIOErrorInFunction(coeffs)
            << "rigidBodyEnd does not support parallel runs yet: run the "
            << "case in serial" << exit(FatalIOError);
    }

    const word coupling
    (
        coeffs.getOrDefault<word>("rigidBodyCoupling", "partitioned")
    );

    if (coupling == "monolithic")
    {
        rigidBodyEndMonolithic_ = true;
    }
    else if (coupling != "partitioned")
    {
        FatalIOErrorInFunction(coeffs)
            << "Invalid rigidBodyCoupling " << coupling << nl
            << "Valid options are: partitioned, monolithic"
            << exit(FatalIOError);
    }

    // The body is advanced with the beam's Newmark parameters, which are
    // only set for the Newmark scheme
    if (d2dt2SchemeName_ != "Newmark")
    {
        FatalIOErrorInFunction(coeffs)
            << "rigidBodyEnd needs the Newmark d2dt2Scheme in system/fvSchemes"
            << ", got " << d2dt2SchemeName_ << exit(FatalIOError);
    }

    const word defaultPatchName =
        endPatchIndex() >= 0
      ? mesh().boundaryMesh()[endPatchIndex()].name()
      : word("right");

    rigidBodyEndPtr_.reset
    (
        new rigidBodyEnd
        (
            mesh(),
            coeffs.subDict("rigidBodyEnd"),
            defaultPatchName,
            g().value(),
            betaN_,
            gammaN_
        )
    );

    const rigidBodyEnd& body = rigidBodyEndPtr_();

    if (!rigidBodyEndMonolithic_ && body.nJacobianChecks() > 0)
    {
        FatalIOErrorInFunction(coeffs)
            << "jacobianCheck checks the monolithic coupling blocks: it needs "
            << "rigidBodyCoupling monolithic" << exit(FatalIOError);
    }

    const label patchI = mesh().boundaryMesh().findPatchID(body.patchName());

    if (patchI < 0)
    {
        FatalErrorInFunction
            << "rigidBodyEnd patch " << body.patchName() << " not found"
            << abort(FatalError);
    }

    if (W_.boundaryField()[patchI].size() != 1)
    {
        FatalErrorInFunction
            << "rigidBodyEnd patch " << body.patchName() << " has "
            << W_.boundaryField()[patchI].size() << " faces: it must be "
            << "the end of a single beam (one face)" << abort(FatalError);
    }

    // The body must be the only thing that sets W on its patch. Conditions
    // derived from fixedValue (e.g. fixedBeamDisplacement, the force
    // conditions) reset or recompute the value, so the exact type is
    // required
    const word& WType = W_.boundaryField()[patchI].type();

    if (WType != fixedValueFvPatchVectorField::typeName)
    {
        FatalErrorInFunction
            << "rigidBodyEnd needs a fixedValue W boundary condition on "
            << "patch " << body.patchName() << ", got " << WType
            << abort(FatalError);
    }

    const word& ThetaType = Theta_.boundaryField()[patchI].type();

    if (body.welded())
    {
        if (ThetaType != fixedValueFvPatchVectorField::typeName)
        {
            FatalErrorInFunction
                << "A welded rigidBodyEnd needs a fixedValue Theta boundary "
                << "condition on patch " << body.patchName() << ", got "
                << ThetaType << abort(FatalError);
        }
    }
    else
    {
        // A pin passes no moment to the body, so the beam end must be free
        // to rotate: a zero moment condition. A condition that fixes the
        // rotation would clamp the beam end, and the end moment it carries
        // would never reach the body
        if (ThetaType != momentBeamRotationNRFvPatchVectorField::typeName)
        {
            FatalErrorInFunction
                << "A pinned rigidBodyEnd needs a momentBeamRotationNR Theta "
                << "boundary condition with zero moment on patch "
                << body.patchName() << ", so that the beam end is free to "
                << "rotate; got " << ThetaType << abort(FatalError);
        }
    }

    rigidBodyEndPatchIndex_ = patchI;

    if (!body.welded())
    {
        checkRigidBodyEndPinMoment();
    }

    // Length of the beam the body is attached to (the cell zone of the cell
    // next to the end face; the whole mesh if that cell is in no zone), only
    // used to warn about an implausible arm
    const scalarField& Lcells = L().primitiveField();
    const label endCell = mesh().boundaryMesh()[patchI].faceCells()[0];
    const label beamZone = mesh().cellZones().whichZone(endCell);
    scalar beamLength = 0;

    if (beamZone >= 0)
    {
        for (const label cellI : mesh().cellZones()[beamZone])
        {
            beamLength += Lcells[cellI];
        }
    }
    else
    {
        beamLength = sum(Lcells);
    }

    // The end position without W includes the reference displacement refWf
    // (e.g. the placement from setInitialPositionBeam). The beam force and
    // moment on the body are minus those on the end face
    rigidBodyEndPtr_().attach
    (
        mesh().Cf().boundaryField()[patchI][0]
      + refWf_.boundaryField()[patchI][0],
        W_.boundaryField()[patchI][0],
        -Q_.boundaryField()[patchI][0],
        rigidBodyEndBeamMoment(),
        beamLength
    );

    Info<< "rigidBodyCoupling " << coupling << endl;
}


scalar coupledTotalLagNewtonRaphsonBeam::evolvePartitionedRigidBodyEnd()
{
    rigidBodyEnd& body = rigidBodyEndPtr_();

    body.newTimeStep();
    if (body.welded())
    {
        storeWeldLambda0();
    }

    const label patchI = rigidBodyEndPatchIndex_;

    // Length that converts a rotation change to a displacement change. A
    // welded body can turn without its arm moving (e.g. a centre of mass
    // at the attachment), so its radius of gyration sets a lower bound
    const scalar armLength =
        body.welded()
      ? max(mag(body.arm(vector::zero)), body.radiusOfGyration())
      : mag(body.arm(vector::zero));

    // Coupling starts from the beam force and moment of the last accepted
    // state
    vector beamForce = body.beamForce();
    vector beamMoment = body.beamMoment();
    vector x = body.displacement();
    vector theta = vector::zero;

    scalar initialResidual = 0;
    label nBeamSolves = 0;
    bool converged = false;
    scalar change = GREAT;

    // Each pass moves the body with the latest beam force and moment, then
    // solves the beam with the end set by the body. The pass after the last
    // beam solve only measures the change, to tell whether it converged
    for (label iter = 1; ; ++iter)
    {
        const vector xNewmark = body.newmarkDisplacement(beamForce);
        const vector thetaNewmark =
            body.newmarkRotation(beamForce, theta, beamMoment);

        if (iter > 1)
        {
            // Change relative to the larger of the step and total motion,
            // so the test still works when the body is at rest. A welded
            // body's total motion includes its rotation, which may be all
            // it does
            const scalar totalMotion =
                mag(xNewmark)
              + (
                    body.welded()
                  ? armLength*body.totalRotation(thetaNewmark)
                  : 0
                );

            change =
                (mag(xNewmark - x) + armLength*mag(thetaNewmark - theta))
               /max
                (
                    max
                    (
                        mag(xNewmark - body.oldDisplacement())
                      + armLength*mag(thetaNewmark),
                        totalMotion
                    ),
                    VSMALL
                );

            Info<< "rigidBodyEnd coupling iteration " << iter - 1
                << ": relative change " << change << endl;

            if (change < body.couplingTolerance())
            {
                converged = true;
                break;
            }

            if (nBeamSolves >= body.nCouplingIterations())
            {
                break;
            }
        }

        const scalar w = iter > 1 ? body.couplingRelaxation() : 1;
        x = w*xNewmark + (1 - w)*x;
        theta = w*thetaNewmark + (1 - w)*theta;

        W_.boundaryFieldRef()[patchI][0] = rigidBodyEndAttachmentW(x, theta);

        if (body.welded())
        {
            setWeldRotationIncrement
            (
                weldRotationIncrement(body.stepRotation(theta))
            );
        }

        const scalar residual = evolveBeam();

        if (nBeamSolves == 0)
        {
            initialResidual = residual;
        }

        ++nBeamSolves;

        if (!body.welded())
        {
            checkRigidBodyEndPinMoment();
        }

        // Force and moment from the beam on the body
        beamForce = -Q_.boundaryField()[patchI][0];
        beamMoment = rigidBodyEndBeamMoment();
    }

    if (!converged)
    {
        WarningInFunction
            << "rigidBodyEnd coupling did not converge in "
            << nBeamSolves << " beam solves at time "
            << runTime().timeName() << ": relative change " << change
            << ", couplingTolerance " << body.couplingTolerance() << nl
            << "    Increase nCouplingIterations, or reduce deltaT or use "
            << "couplingRelaxation if the change does not decrease (see "
            << "rigidBodyEnd.H)" << endl;
    }

    body.accept(x, theta, beamForce, beamMoment, nBeamSolves, converged);
    body.write();

    Info<< "rigidBodyEnd: displacement " << body.displacement()
        << ", velocity " << body.velocity()
        << ", angular velocity " << body.angularVelocity()
        << ", beam force " << body.beamForce()
        << ", beam moment " << body.beamMoment()
        << ", beam solves " << nBeamSolves
        << (converged ? "" : " (not converged)") << endl;

    return initialResidual;
}


scalar coupledTotalLagNewtonRaphsonBeam::evolveMonolithicRigidBodyEnd()
{
    rigidBodyEnd& body = rigidBodyEndPtr_();

    body.newTimeStep();
    if (body.welded())
    {
        storeWeldLambda0();
    }

    // The Newton iterations start from the last accepted body state: the
    // old-time state in the first evolve() of a time step, or the state
    // accepted by the previous evolve() in the same time step (e.g. one per
    // PIMPLE outer corrector of a coupled solver)
    rigidBodyEndX_ = body.displacement();
    rigidBodyEndTheta_ = body.stepRotationVector();

    // evolveBeam() updates the body and the beam together
    const scalar residual = evolveBeam();

    if (!body.welded())
    {
        checkRigidBodyEndPinMoment();
    }

    // One beam solve. A Newton solve that does not converge stops the run
    // (checkConvergence), so the step has converged
    body.accept
    (
        rigidBodyEndX_,
        rigidBodyEndTheta_,
        -Q_.boundaryField()[rigidBodyEndPatchIndex_][0],
        rigidBodyEndBeamMoment(),
        1,
        true
    );
    body.write();

    Info<< "rigidBodyEnd: displacement " << body.displacement()
        << ", velocity " << body.velocity()
        << ", angular velocity " << body.angularVelocity()
        << ", beam force " << body.beamForce()
        << ", beam moment " << body.beamMoment()
        << ", Newton iterations " << iOuterCorr() << endl;

    return residual;
}


vector coupledTotalLagNewtonRaphsonBeam::rigidBodyEndAttachmentW
(
    const vector& x,
    const vector& theta
) const
{
    const rigidBodyEnd& body = rigidBodyEndPtr_();

    return body.attachmentDisplacement(x, theta) + body.attachmentOffset();
}


void coupledTotalLagNewtonRaphsonBeam::setRigidBodyEndIterate
(
    const vector& x,
    const vector& theta
)
{
    const label patchI = rigidBodyEndPatchIndex_;

    rigidBodyEndX_ = x;
    rigidBodyEndTheta_ = theta;

    W_.boundaryFieldRef()[patchI][0] = rigidBodyEndAttachmentW(x, theta);

    // W_ is otherwise unchanged since its last storePrevIter(), so this
    // only makes the boundary increment of the attachment W zero
    W_.storePrevIter();

    // The welded end face is turned by the beam solve, through the boundary
    // increment of Theta. It is zero during the Newton iterations, which turn
    // the end face with the body after every solve
    if (rigidBodyEndPtr_().welded())
    {
        setWeldRotationIncrement
        (
            weldRotationIncrement(rigidBodyEndPtr_().stepRotation(theta))
        );
    }
}


void coupledTotalLagNewtonRaphsonBeam::storeWeldLambda0()
{
    if (runTime().timeIndex() == weldTimeIndex_)
    {
        return;
    }

    weldTimeIndex_ = runTime().timeIndex();
    weldLambda0_ = Lambdaf_.boundaryField()[rigidBodyEndPatchIndex_][0];
}


vector coupledTotalLagNewtonRaphsonBeam::weldRotationIncrement
(
    const tensor& R
) const
{
    // Lambdaf_ excludes the reference rotation refLambdaf_, which is the
    // same on both sides and cancels. The increment is one coupling
    // iteration's turn of the end face, so always small
    return pseudoVector
    (
        R
      & weldLambda0_
      & Lambdaf_.boundaryField()[rigidBodyEndPatchIndex_][0].T()
    );
}


void coupledTotalLagNewtonRaphsonBeam::setWeldRotationIncrement
(
    const vector& increment
)
{
    const label patchI = rigidBodyEndPatchIndex_;

    // The fixedValue Theta condition turns the end face by the spatial
    // rotation vector Lambdaf & (Theta - Theta.prevIter())
    Theta_.boundaryFieldRef()[patchI][0] =
        Theta_.prevIter().boundaryField()[patchI][0]
      + (Lambdaf_.boundaryField()[patchI][0].T() & increment);
}


vector coupledTotalLagNewtonRaphsonBeam::rigidBodyEndBeamMoment() const
{
    if (!rigidBodyEndPtr_().welded())
    {
        return vector::zero;
    }

    // As for the force, the beam acts on the body with minus the end-face
    // moment
    return -M_.boundaryField()[rigidBodyEndPatchIndex_][0];
}


void coupledTotalLagNewtonRaphsonBeam::checkRigidBodyEndPinMoment() const
{
    const label patchI = rigidBodyEndPatchIndex_;

    // The moment the condition applied in the latest beam solve (a
    // momentSeries is evaluated when the condition is updated)
    const momentBeamRotationNRFvPatchVectorField& ThetaPatch =
        refCast<const momentBeamRotationNRFvPatchVectorField>
        (
            Theta_.boundaryField()[patchI]
        );

    if (max(mag(ThetaPatch.moment())) > SMALL)
    {
        FatalErrorInFunction
            << "A pinned rigidBodyEnd passes no moment: the "
            << "momentBeamRotationNR Theta condition on patch "
            << mesh().boundary()[patchI].name() << " must have zero moment "
            << "(also from a momentSeries), got " << ThetaPatch.moment()
            << " at time " << runTime().timeName() << abort(FatalError);
    }
}


rigidBodyMonolithicCoupling
coupledTotalLagNewtonRaphsonBeam::rigidBodyEndMonolithicCoupling()
{
    const rigidBodyEnd& body = rigidBodyEndPtr_();
    const label patchI = rigidBodyEndPatchIndex_;
    const label cellI = mesh().boundary()[patchI].faceCells()[0];

    const scalar pDelta = 1.0/mesh().deltaCoeffs().boundaryField()[patchI][0];

    // End-face force and moment per unit boundary increment of the
    // fixedValue W: the coefficients of that increment in the attachment
    // cell's force and moment rows
    const tensor Kb = CQW_.boundaryField()[patchI][0]/pDelta;
    const tensor KbM = CMQW_.boundaryField()[patchI][0]/pDelta;

    // The boundary contributions on their own give the end-face force as the
    // beam equations see it, and its dependence on the attachment cell's
    // unknowns
    Field<scalarSquareMatrix> dB(mesh().nCells(), scalarSquareMatrix(6, 0.0));
    Field<scalarSquareMatrix> lB
    (
        mesh().nInternalFaces(), scalarSquareMatrix(6, 0.0)
    );
    Field<scalarSquareMatrix> uB
    (
        mesh().nInternalFaces(), scalarSquareMatrix(6, 0.0)
    );
    Field<scalarRectangularMatrix> sB
    (
        mesh().nCells(), scalarRectangularMatrix(6, 1, 0.0)
    );

    assembleBoundaryConditions(dB, lB, uB, sB);

    const scalarSquareMatrix& dc = dB[cellI];
    const vector Qb(-sB[cellI](0, 0), -sB[cellI](1, 0), -sB[cellI](2, 0));

    const tensor dcW
    (
        dc(0, 0), dc(0, 1), dc(0, 2),
        dc(1, 0), dc(1, 1), dc(1, 2),
        dc(2, 0), dc(2, 1), dc(2, 2)
    );
    const tensor dcTheta
    (
        dc(0, 3), dc(0, 4), dc(0, 5),
        dc(1, 3), dc(1, 4), dc(1, 5),
        dc(2, 3), dc(2, 4), dc(2, 5)
    );

    // Arm r from the centre of mass to the attachment point. A change dTheta
    // of the step rotation vector turns the body by T & dTheta, and moves the
    // attachment point by (T & dTheta) ^ r = -(spin(r) & T) & dTheta
    const vector r = body.arm(rigidBodyEndTheta_);
    const tensor Sr = spinTensor(r);
    const tensor T = rotationTangentOperator(rigidBodyEndTheta_);
    const tensor SrT = (Sr & T);

    rigidBodyMonolithicCoupling coupling;

    coupling.active = true;
    coupling.attachmentCell = cellI;
    coupling.beamWRowCoeff = Kb;
    coupling.beamThetaRowCoeff = KbM;

    // Force balance, with the force from the beam on the body equal to minus
    // the end-face force:
    //     m a + c v - externalForce - m g + Qb = 0
    coupling.bodyCoeff = body.translationalJacobian()*tensor::I + Kb;
    coupling.bodyWCoeff = dcW;
    coupling.bodyThetaCoeff = dcTheta;
    coupling.bodySource = -body.translationalResidual(rigidBodyEndX_, -Qb);

    if (body.rotation())
    {
        coupling.rotationActive = true;

        coupling.beamWRowRotCoeff = -(Kb & SrT);
        coupling.beamThetaRowRotCoeff = -(KbM & SrT);
        coupling.bodyTransRotCoeff = -(Kb & SrT);

        // Moment balance about the centre of mass:
        //     J alpha + omega ^ (J omega) + cr omega - externalMoment
        //   + r ^ Qb = 0
        coupling.bodyRotTransCoeff = (Sr & Kb);
        coupling.bodyRotCoeff =
            body.rotationalInertiaJacobian(rigidBodyEndTheta_)
          + (spinTensor(Qb) & SrT)
          - (Sr & Kb & SrT);
        coupling.bodyRotWCoeff = (Sr & dcW);
        coupling.bodyRotThetaCoeff = (Sr & dcTheta);
        coupling.bodyRotSource =
            -body.rotationalResidual(rigidBodyEndTheta_, -Qb, vector::zero);
    }

    if (body.welded())
    {
        // The end face turns with the body: a change dTheta turns it by
        // T & dTheta, which enters the beam equations as the boundary
        // increment of the fixedValue Theta does. CF and CM are that
        // increment's coefficients in the attachment cell's force and moment
        // rows
        const tensor CF = CQTheta_.boundaryField()[patchI][0];

        // End-face moment:
        //     Mb = explicitM + CMTheta (DTheta_b - DTheta_c)/pDelta
        //        + CMTheta2 DTheta_b
        const tensor CMb =
            CMTheta_.boundaryField()[patchI][0]/pDelta
          + CMTheta2_.boundaryField()[patchI][0];

        const tensor CM = CMb + CMQTheta_.boundaryField()[patchI][0];

        // Pending boundary increment of Theta, as set by
        // assembleBoundaryConditions
        const vector& increment = DTheta_.boundaryField()[patchI][0];

        const vector Mb =
            explicitM_.boundaryField()[patchI][0] + (CMb & increment);

        coupling.beamWRowRotCoeff += (CF & T);
        coupling.beamThetaRowRotCoeff += (CM & T);
        coupling.bodyTransRotCoeff += (CF & T);

        // Moment balance with the moment from the beam on the body equal to
        // minus the end-face moment:
        //     ... + r ^ Qb + Mb = 0
        coupling.bodyRotCoeff += (Sr & CF & T) + (CMb & T);
        coupling.bodyRotThetaCoeff -=
            CMTheta_.boundaryField()[patchI][0]/pDelta;
        coupling.bodyRotSource =
            -body.rotationalResidual(rigidBodyEndTheta_, -Qb, -Mb);
    }

    return coupling;
}


void coupledTotalLagNewtonRaphsonBeam::checkRigidBodyEndJacobian()
{
    const rigidBodyEnd& body = rigidBodyEndPtr_();
    const label patchI = rigidBodyEndPatchIndex_;
    const label cellI = mesh().boundary()[patchI].faceCells()[0];
    const vector x0 = rigidBodyEndX_;
    const vector theta0 = rigidBodyEndTheta_;

    // Copies of the fields the check changes, put back after every
    // evaluation so that the check leaves the solution unchanged. The
    // coefficient fields are included because boundary conditions may read
    // them before they are recomputed.
    // Maintenance: any state or coefficient field added to this beam model
    // that the assembly or updateSolutionVariables() changes must be added
    // to this list and to restore() below. A missing field is not reported:
    // the run with jacobianCheck is then silently no longer identical to the
    // run without it (compare the two after such a change)
    auto backup = [](const regIOobject& f)
    {
        return IOobject
        (
            f.name() + "JacobianCheck",
            f.instance(),
            f.db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        );
    };

    const volVectorField W0(backup(W_), W_);
    const volVectorField W0PrevIter(backup(W_.prevIter()), W_.prevIter());
    const volVectorField Theta0(backup(Theta_), Theta_);
    const volVectorField Theta0PrevIter
    (
        backup(Theta_.prevIter()), Theta_.prevIter()
    );
    const volVectorField U0(backup(U_), U_);
    const volVectorField Accl0(backup(Accl_), Accl_);
    const volVectorField Omega0(backup(Omega_), Omega_);
    const volVectorField dotOmega0(backup(dotOmega_), dotOmega_);
    const volVectorField DW0(backup(DW_), DW_);
    const volVectorField DTheta0(backup(DTheta_), DTheta_);
    const volTensorField Lambda0(backup(Lambda_), Lambda_);
    const surfaceTensorField Lambdaf0(backup(Lambdaf_), Lambdaf_);
    const surfaceVectorField K0(backup(K_), K_);
    const surfaceVectorField Gamma0(backup(Gamma_), Gamma_);
    const surfaceVectorField Q0(backup(Q_), Q_);
    const surfaceVectorField M0(backup(M_), M_);
    const surfaceVectorField explicitQ0(backup(explicitQ_), explicitQ_);
    const surfaceVectorField explicitM0(backup(explicitM_), explicitM_);
    const surfaceVectorField explicitMQ0(backup(explicitMQ_), explicitMQ_);
    const surfaceTensorField CQW0(backup(CQW_), CQW_);
    const surfaceTensorField CQTheta0(backup(CQTheta_), CQTheta_);
    const surfaceTensorField CMTheta0(backup(CMTheta_), CMTheta_);
    const surfaceTensorField CMTheta20(backup(CMTheta2_), CMTheta2_);
    const surfaceTensorField CMQW0(backup(CMQW_), CMQW_);
    const surfaceTensorField CMQTheta0(backup(CMQTheta_), CMQTheta_);

    // Values, internal and boundary (forced, so that fixedValue conditions
    // take them too)
    auto put = [](auto& f, const auto& saved)
    {
        f.primitiveFieldRef() = saved.primitiveField();

        forAll(f.boundaryField(), pI)
        {
            f.boundaryFieldRef()[pI] == saved.boundaryField()[pI];
        }
    };

    auto restore = [&]()
    {
        put(W_, W0PrevIter);
        W_.storePrevIter();
        put(W_, W0);
        put(Theta_, Theta0PrevIter);
        Theta_.storePrevIter();
        put(Theta_, Theta0);
        put(U_, U0);
        put(Accl_, Accl0);
        put(Omega_, Omega0);
        put(dotOmega_, dotOmega0);
        put(DW_, DW0);
        put(DTheta_, DTheta0);
        put(Lambda_, Lambda0);
        put(Lambdaf_, Lambdaf0);
        put(K_, K0);
        put(Gamma_, Gamma0);
        put(Q_, Q0);
        put(M_, M0);
        put(explicitQ_, explicitQ0);
        put(explicitM_, explicitM0);
        put(explicitMQ_, explicitMQ0);
        put(CQW_, CQW0);
        put(CQTheta_, CQTheta0);
        put(CMTheta_, CMTheta0);
        put(CMTheta2_, CMTheta20);
        put(CMQW_, CMQW0);
        put(CMQTheta_, CMQTheta0);
        rigidBodyEndX_ = x0;
        rigidBodyEndTheta_ = theta0;
    };

    // Rows of the system at a body iterate, for the current beam state: the
    // attachment cell's force and moment rows from the full assembly (the
    // other contributions to them do not depend on the body), and the
    // coupling blocks with the body rows
    auto evaluate = [&]
    (
        const vector& x,
        const vector& theta,
        vector& cellForce,
        vector& cellMoment
    )
    {
        setRigidBodyEndIterate(x, theta);

        // Strain at the current W, as updateSolutionVariables() sets it
        Gamma_ =
        (
            refLambdaf_.T()
          & ((Lambdaf_.T() & (dR0Ds_ + fvc::snGrad(W_))) - dR0Ds_)
        );

        W_.boundaryFieldRef().updateCoeffs();
        Theta_.boundaryFieldRef().updateCoeffs();
        updateEqnCoefficients();

        Field<scalarSquareMatrix> d
        (
            mesh().nCells(), scalarSquareMatrix(6, 0.0)
        );
        Field<scalarSquareMatrix> l
        (
            mesh().nInternalFaces(), scalarSquareMatrix(6, 0.0)
        );
        Field<scalarSquareMatrix> u
        (
            mesh().nInternalFaces(), scalarSquareMatrix(6, 0.0)
        );
        Field<scalarRectangularMatrix> source
        (
            mesh().nCells(), scalarRectangularMatrix(6, 1, 0.0)
        );

        assembleMatrixCoefficients(d, l, u, source);

        const scalarRectangularMatrix& s = source[cellI];
        cellForce = vector(s(0, 0), s(1, 0), s(2, 0));
        cellMoment = vector(s(3, 0), s(4, 0), s(5, 0));

        return rigidBodyEndMonolithicCoupling();
    };

    // Move the attachment cell by a Newton increment of its displacement
    // (direction i < 3) or rotation (i >= 3), with the body and the rest of
    // the beam fixed, as the beam solve would
    auto moveCell = [&](const direction i, const scalar delta)
    {
        DW_ == dimensionedVector(DW_.dimensions(), Zero);
        DTheta_ == dimensionedVector(DTheta_.dimensions(), Zero);

        if (i < 3)
        {
            DW_.primitiveFieldRef()[cellI][i] = delta;
        }
        else
        {
            DTheta_.primitiveFieldRef()[cellI][i - 3] = delta;
        }

        DW_.correctBoundaryConditions();
        DTheta_.correctBoundaryConditions();

        // The body sets the attachment W, and the end face of a welded joint
        DW_.boundaryFieldRef()[patchI][0] = Zero;

        if (body.welded())
        {
            DTheta_.boundaryFieldRef()[patchI][0] = Zero;
        }

        updateSolutionVariables();
    };

    vector cellForce0, cellMoment0;
    const rigidBodyMonolithicCoupling c0 =
        evaluate(x0, theta0, cellForce0, cellMoment0);
    restore();

    const scalar epsX = 1e-6*max(mag(x0), 1e-3*mag(mesh().bounds().span()));
    const scalar epsTheta = 1e-7;

    Info<< "rigidBodyEnd Jacobian check at time " << runTime().timeName()
        << ", Newton iteration " << iOuterCorr()
        << " (central differences, " << epsX << " m, " << epsTheta
        << " rad): relative difference between the assembled and the "
        << "finite-difference column, for each group of rows (entries below "
        << "1e-5 of the largest assembled entry in the same rows count as "
        << "zero)" << endl;

    // Largest assembled entries of each group of rows, over all its columns
    const scalar cellForceScale =
        max(mag(c0.beamWRowCoeff), mag(c0.beamWRowRotCoeff));
    const scalar cellMomentScale =
        max(mag(c0.beamThetaRowCoeff), mag(c0.beamThetaRowRotCoeff));
    const scalar bodyForceScale =
        max
        (
            max(mag(c0.bodyCoeff), mag(c0.bodyTransRotCoeff)),
            max(mag(c0.bodyWCoeff), mag(c0.bodyThetaCoeff))
        );
    const scalar bodyMomentScale =
        max
        (
            max(mag(c0.bodyRotTransCoeff), mag(c0.bodyRotCoeff)),
            max(mag(c0.bodyRotWCoeff), mag(c0.bodyRotThetaCoeff))
        );

    scalar maxDiff = 0;

    auto relDiff = [](const vector& a, const vector& b, const scalar scale)
    {
        return
            mag(a - b)
           /max(max(mag(a), mag(b)), max(1e-5*scale, VSMALL));
    };

    // Body columns: translation, then rotation
    const label nBodyColumns = body.rotation() ? 6 : 3;

    for (label col = 0; col < nBodyColumns; ++col)
    {
        const bool rotationColumn = col >= 3;
        const direction i = col % 3;
        const scalar eps = rotationColumn ? epsTheta : epsX;

        vector dx = Zero;
        vector dTheta = Zero;
        (rotationColumn ? dTheta : dx)[i] = eps;

        // Central differences, so that terms quadratic in the perturbation
        // (e.g. at an unloaded state) do not show
        vector cellForceP, cellMomentP, cellForceM, cellMomentM;
        const rigidBodyMonolithicCoupling cP =
            evaluate(x0 + dx, theta0 + dTheta, cellForceP, cellMomentP);
        restore();
        const rigidBodyMonolithicCoupling cM =
            evaluate(x0 - dx, theta0 - dTheta, cellForceM, cellMomentM);
        restore();

        // The rows are A & dU = source = -residual, so a column of A is
        // -d(source)/d(unknown)
        const vector fdCellForce = -(cellForceP - cellForceM)/(2*eps);
        const vector fdCellMoment = -(cellMomentP - cellMomentM)/(2*eps);
        const vector fdBody = -(cP.bodySource - cM.bodySource)/(2*eps);
        const vector fdBodyRot =
            -(cP.bodyRotSource - cM.bodyRotSource)/(2*eps);

        const vector aCellForce
        (
            rotationColumn
          ? c0.beamWRowRotCoeff.col(i)
          : c0.beamWRowCoeff.col(i)
        );
        const vector aCellMoment
        (
            rotationColumn
          ? c0.beamThetaRowRotCoeff.col(i)
          : c0.beamThetaRowCoeff.col(i)
        );
        const vector aBody
        (
            rotationColumn
          ? c0.bodyTransRotCoeff.col(i)
          : c0.bodyCoeff.col(i)
        );
        const vector aBodyRot
        (
            rotationColumn
          ? c0.bodyRotCoeff.col(i)
          : c0.bodyRotTransCoeff.col(i)
        );

        const scalar diffCellForce =
            relDiff(aCellForce, fdCellForce, cellForceScale);
        const scalar diffCellMoment =
            relDiff(aCellMoment, fdCellMoment, cellMomentScale);
        const scalar diffBody = relDiff(aBody, fdBody, bodyForceScale);
        const scalar diffBodyRot =
            body.rotation()
          ? relDiff(aBodyRot, fdBodyRot, bodyMomentScale)
          : 0;

        maxDiff =
            max
            (
                max(maxDiff, max(diffCellForce, diffCellMoment)),
                max(diffBody, diffBodyRot)
            );

        Info<< "    body " << (rotationColumn ? "rotation" : "translation")
            << " column " << i
            << ": cell force rows " << diffCellForce
            << " (|col| " << mag(aCellForce) << ")"
            << ", cell moment rows " << diffCellMoment
            << " (|col| " << mag(aCellMoment) << ")"
            << ", body force rows " << diffBody
            << " (|col| " << mag(aBody) << ")";

        if (body.rotation())
        {
            Info<< ", body moment rows " << diffBodyRot
                << " (|col| " << mag(aBodyRot) << ")";
        }

        Info<< endl;
    }

    // Attachment cell columns of the body rows: displacement, then rotation
    for (direction col = 0; col < 6; ++col)
    {
        const bool rotationColumn = col >= 3;
        const direction i = col % 3;
        const scalar eps = rotationColumn ? epsTheta : epsX;

        vector cellForce, cellMoment;

        moveCell(col, eps);
        const rigidBodyMonolithicCoupling cP =
            evaluate(x0, theta0, cellForce, cellMoment);
        restore();

        moveCell(col, -eps);
        const rigidBodyMonolithicCoupling cM =
            evaluate(x0, theta0, cellForce, cellMoment);
        restore();

        const vector fdBody = -(cP.bodySource - cM.bodySource)/(2*eps);
        const vector fdBodyRot =
            -(cP.bodyRotSource - cM.bodyRotSource)/(2*eps);

        const vector aBody
        (
            rotationColumn
          ? c0.bodyThetaCoeff.col(i)
          : c0.bodyWCoeff.col(i)
        );
        const vector aBodyRot
        (
            rotationColumn
          ? c0.bodyRotThetaCoeff.col(i)
          : c0.bodyRotWCoeff.col(i)
        );

        const scalar diffBody = relDiff(aBody, fdBody, bodyForceScale);
        const scalar diffBodyRot =
            body.rotation()
          ? relDiff(aBodyRot, fdBodyRot, bodyMomentScale)
          : 0;

        maxDiff = max(maxDiff, max(diffBody, diffBodyRot));

        Info<< "    cell " << (rotationColumn ? "rotation" : "displacement")
            << " column " << i
            << ": body force rows " << diffBody
            << " (|col| " << mag(aBody) << ")";

        if (body.rotation())
        {
            Info<< ", body moment rows " << diffBodyRot
                << " (|col| " << mag(aBodyRot) << ")";
        }

        Info<< endl;
    }

    Info<< "rigidBodyEnd Jacobian check: largest relative difference "
        << maxDiff << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace beamModels

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
