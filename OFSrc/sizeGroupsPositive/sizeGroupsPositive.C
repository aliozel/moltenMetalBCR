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

\*---------------------------------------------------------------------------*/

#include "sizeGroupsPositive.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(sizeGroupsPositive, 0);
    addToRunTimeSelectionTable
    (
        fvConstraint,
        sizeGroupsPositive,
        dictionary
    );
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::fv::sizeGroupsPositive::readCoeffs(const dictionary& dict)
{
    fieldName_ = dict.lookup<word>("field");
    groupNames_ = dict.lookup<wordList>("groups");

    if (groupNames_.empty() || findIndex(groupNames_, fieldName_) == -1)
    {
        FatalIOErrorInFunction(dict)
            << "field " << fieldName_ << " is not one of the groups "
            << groupNames_ << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fv::sizeGroupsPositive::sizeGroupsPositive
(
    const word& name,
    const word& modelType,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    fvConstraint(name, modelType, mesh, dict),
    fieldName_(word::null),
    groupNames_()
{
    readCoeffs(coeffs(dict));
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::wordList Foam::fv::sizeGroupsPositive::constrainedFields() const
{
    return wordList(1, fieldName_);
}


bool Foam::fv::sizeGroupsPositive::constrain(volScalarField& f) const
{
    const fvMesh& mesh = f.mesh();

    // Clipped sum of the fractions, as formed by velocityGroup::scale()
    scalarField fSum(mesh.nCells(), 0);
    forAll(groupNames_, i)
    {
        const scalarField& fi =
            groupNames_[i] == f.name()
          ? f.primitiveField()
          : mesh.lookupObject<volScalarField>(groupNames_[i]).primitiveField();

        fSum += max(fi, scalar(0));
    }

    labelList reset;
    forAll(fSum, celli)
    {
        // Also catches NaN fractions, for which the clipped sum is not > 0
        if (!(fSum[celli] > vSmall))
        {
            reset.append(celli);
        }
    }

    const label nReset = returnReduce(reset.size(), sumOp<label>());

    if (nReset)
    {
        forAll(groupNames_, i)
        {
            volScalarField& fi =
                groupNames_[i] == f.name()
              ? f
              : mesh.lookupObjectRef<volScalarField>(groupNames_[i]);

            const scalar value = (i == 0) ? 1 : 0;

            forAll(reset, j)
            {
                fi.primitiveFieldRef()[reset[j]] = value;
            }

            fi.correctBoundaryConditions();
        }

        Info<< type() << ' ' << name() << ": reset " << nReset
            << " cell(s) with a non-positive size-group sum" << endl;
    }

    return nReset > 0;
}


bool Foam::fv::sizeGroupsPositive::movePoints()
{
    return true;
}


void Foam::fv::sizeGroupsPositive::topoChange(const polyTopoChangeMap&)
{}


void Foam::fv::sizeGroupsPositive::mapMesh(const polyMeshMap&)
{}


void Foam::fv::sizeGroupsPositive::distribute(const polyDistributionMap&)
{}


bool Foam::fv::sizeGroupsPositive::read(const dictionary& dict)
{
    if (fvConstraint::read(dict))
    {
        readCoeffs(coeffs(dict));
        return true;
    }
    else
    {
        return false;
    }
}


// ************************************************************************* //
