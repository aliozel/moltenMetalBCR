/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2021-2024 OpenFOAM Foundation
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

#include "phaseSpecificSurfaceArrheniusReactionRate.H"
#include "phaseSystem.H"
#include "diameterModel.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

inline Foam::phaseSpecificSurfaceArrheniusReactionRate::
phaseSpecificSurfaceArrheniusReactionRate
(
    const speciesTable& species,
    const objectRegistry& ob,
    const dimensionSet& dims,
    const dictionary& dict
)
:
    ArrheniusReactionRate(species, dims, dict),
    phaseName_(dict.lookup("phase")),
    continuousPhaseName_
    (
        dict.lookupOrDefault<word>("continuousPhase", word::null)
    ),
    alphaContinuousMin_(dict.lookupOrDefault<scalar>("alphaContinuousMin", 0.3)),
    alphaContinuousMax_(dict.lookupOrDefault<scalar>("alphaContinuousMax", 0.7)),
    ob_(ob),
    tAvByAlpha_(nullptr)
{
    if (alphaContinuousMax_ <= alphaContinuousMin_)
    {
        FatalIOErrorInFunction(dict)
            << "alphaContinuousMax must be larger than alphaContinuousMin"
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

inline void Foam::phaseSpecificSurfaceArrheniusReactionRate::
preEvaluate() const
{
    ArrheniusReactionRate::preEvaluate();

    const phaseModel& phase =
        ob_.lookupObject<phaseModel>(IOobject::groupName("alpha", phaseName_));

    // Av() is the surface area per unit volume of the mixture
    // (6*alpha/d for spheres). The phase species equations multiply the
    // reaction rate by alpha, so the rate must be per unit volume of the
    // phase: divide out the phase fraction to obtain the specific surface
    // area 6/d.
    tAvByAlpha_ =
        phase.diameter().Av()/max(phase, phase.residualAlpha());

    // The specific surface area 6/d describes bubbles surrounded by the
    // continuous phase. Where that phase is absent (the reacting phase is
    // itself continuous, e.g. in the headspace above the free surface) the
    // interface, and with it the reaction, vanishes. Ramp the rate down
    // linearly between alphaContinuousMax and alphaContinuousMin of the
    // continuous-phase fraction.
    if (continuousPhaseName_ != word::null)
    {
        const volScalarField& alphac =
            ob_.lookupObject<volScalarField>
            (
                IOobject::groupName("alpha", continuousPhaseName_)
            );

        tAvByAlpha_.ref() *=
            min
            (
                max
                (
                    (alphac - alphaContinuousMin_)
                   /(alphaContinuousMax_ - alphaContinuousMin_),
                    dimensionedScalar(dimless, 0)
                ),
                dimensionedScalar(dimless, 1)
            );
    }
}


inline void Foam::phaseSpecificSurfaceArrheniusReactionRate::
postEvaluate() const
{
    ArrheniusReactionRate::postEvaluate();

    tAvByAlpha_.clear();
}


inline Foam::scalar Foam::phaseSpecificSurfaceArrheniusReactionRate::operator()
(
    const scalar p,
    const scalar T,
    const scalarField& c,
    const label li
) const
{
    return ArrheniusReactionRate::operator()(p, T, c, li)*tAvByAlpha_()[li];
}


inline Foam::scalar Foam::phaseSpecificSurfaceArrheniusReactionRate::ddT
(
    const scalar p,
    const scalar T,
    const scalarField& c,
    const label li
) const
{
    return ArrheniusReactionRate::ddT(p, T, c, li)*tAvByAlpha_()[li];
}


inline void Foam::phaseSpecificSurfaceArrheniusReactionRate::write
(
    Ostream& os
) const
{
    ArrheniusReactionRate::write(os);
    writeEntry(os, "phase", phaseName_);
    if (continuousPhaseName_ != word::null)
    {
        writeEntry(os, "continuousPhase", continuousPhaseName_);
        writeEntry(os, "alphaContinuousMin", alphaContinuousMin_);
        writeEntry(os, "alphaContinuousMax", alphaContinuousMax_);
    }
}


inline Foam::Ostream& Foam::operator<<
(
    Ostream& os,
    const phaseSpecificSurfaceArrheniusReactionRate& arr
)
{
    arr.write(os);
    return os;
}


// ************************************************************************* //
