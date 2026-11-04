/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2023 OpenFOAM Foundation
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

#include "AkitaYoshidaDiameter.H"
#include "uniformDimensionedFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace diameterModels
{
    defineTypeNameAndDebug(AkitaYoshida, 0);
    addToRunTimeSelectionTable(diameterModel, AkitaYoshida, dictionary);
}
}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void Foam::diameterModels::AkitaYoshida::calcD() const
{
    const uniformDimensionedVectorField& g =
        phase().mesh().lookupObject<uniformDimensionedVectorField>("g");

    const dimensionedScalar magG("magG", dimAcceleration, mag(g.value()));

    // Bond and Galilei numbers are dimensionless by construction (all
    // inputs are dimension-checked on read), so evaluate them as scalars
    const scalar Bo =
        magG.value()*sqr(D_.value())*rhol_.value()/sigma_.value();
    const scalar Ga =
        magG.value()*pow3(D_.value())/sqr(nul_.value());

    // Spatially constant part of the correlation
    const dimensionedScalar K
    (
        "K",
        dimLength,
        26*D_.value()*pow(Bo, -0.5)*pow(Ga, -0.12)
    );

    // Local superficial gas velocity and Froude number
    const volScalarField jg(phase()*mag(phase().U()));

    const volScalarField Fr(max(jg, jgMin_)/sqrt(magG*D_));

    d_ = min(max(K*pow(Fr, -0.12), dMin_), dMax_);

    timeIndex_ = phase().mesh().time().timeIndex();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::diameterModels::AkitaYoshida::AkitaYoshida
(
    const dictionary& diameterProperties,
    const phaseModel& phase
)
:
    spherical(diameterProperties, phase),
    D_("D", dimLength, diameterProperties),
    rhol_("rhol", dimDensity, diameterProperties),
    nul_("nul", dimArea/dimTime, diameterProperties),
    sigma_("sigma", dimMass/sqr(dimTime), diameterProperties),
    jgMin_
    (
        "jgMin",
        dimVelocity,
        diameterProperties.lookupOrDefault<scalar>("jgMin", 1e-6)
    ),
    dMin_
    (
        "dMin",
        dimLength,
        diameterProperties.lookupOrDefault<scalar>("dMin", 1e-4)
    ),
    dMax_
    (
        "dMax",
        dimLength,
        diameterProperties.lookupOrDefault<scalar>("dMax", 2e-2)
    ),
    d_
    (
        IOobject
        (
            IOobject::groupName("d", phase.name()),
            phase.mesh().time().name(),
            phase.mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        phase.mesh(),
        dimensionedScalar
        (
            "d0",
            dimLength,
            diameterProperties.lookupOrDefault<scalar>("d0", dMax_.value())
        )
    ),
    timeIndex_(-1)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::diameterModels::AkitaYoshida::~AkitaYoshida()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField> Foam::diameterModels::AkitaYoshida::d() const
{
    // U is not available during construction; evaluate lazily on first use
    // and refresh once per time step thereafter
    if (timeIndex_ != phase().mesh().time().timeIndex())
    {
        calcD();
    }

    return tmp<volScalarField>(d_);
}


void Foam::diameterModels::AkitaYoshida::correct()
{
    calcD();
}


bool Foam::diameterModels::AkitaYoshida::read(const dictionary& phaseProperties)
{
    spherical::read(phaseProperties);

    diameterProperties().lookup("D") >> D_;
    diameterProperties().lookup("rhol") >> rhol_;
    diameterProperties().lookup("nul") >> nul_;
    diameterProperties().lookup("sigma") >> sigma_;

    return true;
}


// ************************************************************************* //
