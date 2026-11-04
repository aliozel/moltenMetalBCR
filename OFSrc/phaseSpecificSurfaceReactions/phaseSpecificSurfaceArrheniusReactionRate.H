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

Class
    Foam::phaseSpecificSurfaceArrheniusReactionRate

Description
    A modified Arrhenius reaction rate given by:

        k = (A * T^beta * exp(-Ta/T))*a/alpha

    where a is the phase surface area per unit volume of the mixture
    (e.g. 6*alpha/d for spheres) and alpha is the phase fraction, so that
    a/alpha is the specific surface area per unit volume of the phase
    itself (6/d for spheres). The name of the phase is specified by the
    user.

    This differs from phaseSurfaceArrheniusReactionRate, which multiplies
    by a directly. That is correct when the reacting phase is a continuous
    carrier (alpha ~ 1) reacting at the surface of a dilute dispersed
    phase. When the reaction takes place inside the dispersed phase at its
    own surface (e.g. catalytic decomposition of gas at the bubble-melt
    interface), the phase species equation already multiplies the rate by
    alpha, so using a directly counts the phase fraction twice. This rate
    divides it out, giving the correct interfacial source with the local
    (e.g. population-balance) diameter.

SourceFiles
    phaseSpecificSurfaceArrheniusReactionRateI.H

\*---------------------------------------------------------------------------*/

#ifndef phaseSpecificSurfaceArrheniusReactionRate_H
#define phaseSpecificSurfaceArrheniusReactionRate_H

#include "ArrheniusReactionRate.H"
#include "speciesTable.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declaration of friend functions and operators

class phaseSpecificSurfaceArrheniusReactionRate;

Ostream& operator<<(Ostream&, const phaseSpecificSurfaceArrheniusReactionRate&);

/*---------------------------------------------------------------------------*\
            Class phaseSpecificSurfaceArrheniusReactionRate Declaration
\*---------------------------------------------------------------------------*/

class phaseSpecificSurfaceArrheniusReactionRate
:
    public ArrheniusReactionRate
{
    // Private Data

        //- Name of the phase
        const word phaseName_;

        //- Name of the continuous phase at whose interface the reaction
        //  takes place (optional). The rate is multiplied by a factor that
        //  is 1 where this phase is continuous and 0 where it is absent, so
        //  that the reaction stops where the reacting phase itself becomes
        //  continuous (e.g. the headspace above a bubble column)
        const word continuousPhaseName_;

        //- The factor is 0 for alpha of the continuous phase below this value
        const scalar alphaContinuousMin_;

        //- ... and 1 above this value (linear in between)
        const scalar alphaContinuousMax_;

        //- Reference to the object registry
        const objectRegistry& ob_;

        //- Specific surface area (per unit phase volume) field
        mutable tmp<volScalarField> tAvByAlpha_;


public:

    // Constructors

        //- Construct from dictionary
        inline phaseSpecificSurfaceArrheniusReactionRate
        (
            const speciesTable& species,
            const objectRegistry& ob,
            const dimensionSet& dims,
            const dictionary& dict
        );


    // Member Functions

        //- Return the type name
        static word type()
        {
            return "phaseSpecificSurfaceArrhenius";
        }

        //- Pre-evaluation hook
        inline void preEvaluate() const;

        //- Post-evaluation hook
        inline void postEvaluate() const;

        //- Evaluate the rate
        inline scalar operator()
        (
            const scalar p,
            const scalar T,
            const scalarField& c,
            const label li
        ) const;

        //- Evaluate the derivative
        inline scalar ddT
        (
            const scalar p,
            const scalar T,
            const scalarField& c,
            const label li
        ) const;

        //- Write to stream
        inline void write(Ostream& os) const;


    // Ostream Operator

        inline friend Ostream& operator<<
        (
            Ostream&,
            const phaseSpecificSurfaceArrheniusReactionRate&
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "phaseSpecificSurfaceArrheniusReactionRateI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
