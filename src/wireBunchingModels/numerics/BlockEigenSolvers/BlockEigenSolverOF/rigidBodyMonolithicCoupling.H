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

Struct
    Foam::rigidBodyMonolithicCoupling

Description
    Extra block rows and columns of a rigid body solved in the same Newton
    system as the beam (BlockEigenSolverOF::setMonolithicCoupling).

    The body adds one 6x6 block row and column after the beam cells: its
    translation increment, then its rotation increment. It is coupled to the
    beam only through the cell next to the attachment face, so the extra
    blocks are non-zero only in that cell's rows and columns. Without
    rotation the body's rotation rows are identity with a zero right-hand
    side.

    A plain bundle of coefficients, filled by the beam model in each Newton
    iteration and read by the solver.

Author
    Colm Mc Alister, UCD.

\*---------------------------------------------------------------------------*/

#ifndef rigidBodyMonolithicCoupling_H
#define rigidBodyMonolithicCoupling_H

#include "label.H"
#include "tensor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Struct rigidBodyMonolithicCoupling Declaration
\*---------------------------------------------------------------------------*/

struct rigidBodyMonolithicCoupling
{
    //- True when a body is added to the system
    bool active;

    //- True when the body rotation increments are unknowns
    bool rotationActive;

    //- Beam cell next to the attachment face
    label attachmentCell;

    //- Attachment cell force rows, body translation columns
    tensor beamWRowCoeff;

    //- Attachment cell moment rows, body translation columns
    tensor beamThetaRowCoeff;

    //- Body force rows, body translation columns
    tensor bodyCoeff;

    //- Body force rows, attachment cell displacement columns
    tensor bodyWCoeff;

    //- Body force rows, attachment cell rotation columns
    tensor bodyThetaCoeff;

    //- Body force rows right-hand side (minus the body force residual)
    vector bodySource;

    //- Attachment cell force rows, body rotation columns
    tensor beamWRowRotCoeff;

    //- Attachment cell moment rows, body rotation columns
    tensor beamThetaRowRotCoeff;

    //- Body force rows, body rotation columns
    tensor bodyTransRotCoeff;

    //- Body moment rows, body translation columns
    tensor bodyRotTransCoeff;

    //- Body moment rows, body rotation columns
    tensor bodyRotCoeff;

    //- Body moment rows, attachment cell displacement columns
    tensor bodyRotWCoeff;

    //- Body moment rows, attachment cell rotation columns
    tensor bodyRotThetaCoeff;

    //- Body moment rows right-hand side (minus the body moment residual)
    vector bodyRotSource;


    // Constructors

        //- Construct inactive, with zero coefficients
        rigidBodyMonolithicCoupling()
        :
            active(false),
            rotationActive(false),
            attachmentCell(-1),
            beamWRowCoeff(tensor::zero),
            beamThetaRowCoeff(tensor::zero),
            bodyCoeff(tensor::zero),
            bodyWCoeff(tensor::zero),
            bodyThetaCoeff(tensor::zero),
            bodySource(vector::zero),
            beamWRowRotCoeff(tensor::zero),
            beamThetaRowRotCoeff(tensor::zero),
            bodyTransRotCoeff(tensor::zero),
            bodyRotTransCoeff(tensor::zero),
            bodyRotCoeff(tensor::zero),
            bodyRotWCoeff(tensor::zero),
            bodyRotThetaCoeff(tensor::zero),
            bodyRotSource(vector::zero)
        {}
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
