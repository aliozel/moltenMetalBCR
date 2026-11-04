/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2026 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::fv::sizeGroupsPositive

Description
    Keeps the sum of the size-group fractions of a velocityGroup positive.

    velocityGroup::scale() clips every fraction at zero and divides by their
    sum, so a cell in which all the solved fractions are non-positive gives
    0/0 and the NaN propagates through the Sauter diameter. This constraint is
    applied to the last size-group field solved by the population balance
    (populationBalanceModel calls fvConstraints().constrain(fi) after each
    group), i.e. after all the groups of the iteration have been solved and
    before the scaling. In the cells where the clipped sum vanishes, the
    smallest group is set to one, i.e. the (empty) cell is assigned the
    smallest size; all other cells are left untouched. The number of reset
    cells is reported.

Usage
    \verbatim
    carbonSizeGroupsPositive
    {
        type            sizeGroupsPositive;
        field           f30.solid;      // last group solved
        groups          (f0.solid f1.solid ... f30.solid);
    }
    \endverbatim

SourceFiles
    sizeGroupsPositive.C

\*---------------------------------------------------------------------------*/

#ifndef sizeGroupsPositive_H
#define sizeGroupsPositive_H

#include "fvConstraint.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

/*---------------------------------------------------------------------------*\
                     Class sizeGroupsPositive Declaration
\*---------------------------------------------------------------------------*/

class sizeGroupsPositive
:
    public fvConstraint
{
    // Private Data

        //- Name of the last size-group field solved
        word fieldName_;

        //- Names of all the size-group fields; the first is the smallest
        wordList groupNames_;


    // Private Member Functions

        //- Non-virtual read
        void readCoeffs(const dictionary& dict);


public:

    //- Runtime type information
    TypeName("sizeGroupsPositive");


    // Constructors

        //- Construct from components
        sizeGroupsPositive
        (
            const word& name,
            const word& modelType,
            const fvMesh& mesh,
            const dictionary& dict
        );

        //- Disallow default bitwise copy construction
        sizeGroupsPositive(const sizeGroupsPositive&) = delete;


    //- Destructor
    virtual ~sizeGroupsPositive()
    {}


    // Member Functions

        //- Return the list of fields constrained by the fvConstraint
        virtual wordList constrainedFields() const;

        //- Reset the cells in which the clipped sum of the fractions vanishes
        virtual bool constrain(volScalarField& f) const;

        //- Update for mesh motion
        virtual bool movePoints();

        //- Update topology using the given map
        virtual void topoChange(const polyTopoChangeMap&);

        //- Update from another mesh using the given map
        virtual void mapMesh(const polyMeshMap&);

        //- Redistribute or update using the given distribution map
        virtual void distribute(const polyDistributionMap&);

        //- Read dictionary
        virtual bool read(const dictionary& dict);


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const sizeGroupsPositive&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
