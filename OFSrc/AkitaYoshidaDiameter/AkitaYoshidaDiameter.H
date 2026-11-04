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

Class
    Foam::diameterModels::AkitaYoshida

Description
    Volume-surface (Sauter) mean bubble diameter from the empirical
    correlation of Akita and Yoshida (1974), as used by Catalan and Rezaei
    (2022) for liquid metal bubble reactors:

        dvs/D = 26 * Bo^-0.50 * Ga^-0.12 * Fr^-0.12

        Bo = g*D^2*rhol/sigma
        Ga = g*D^3/nul^2
        Fr = jg/sqrt(g*D),   jg = alpha*|U|  (local superficial velocity)

    The correlation represents the equilibrium of bubble coalescence and
    breakup in the bulk of a bubble column. Bo and Ga are constant for
    constant liquid properties; the only locally varying input is the
    Froude number, so dvs ~ jg^-0.12 decreases as the gas expands up the
    column.

    The liquid (continuous phase) properties are specified as constants in
    the coefficients dictionary, consistent with the constant-property
    liquid metal thermophysical models used in the reactor cases.

    References:
    \verbatim
        Akita, K., & Yoshida, F. (1974).
        Bubble size, interfacial area, and liquid-phase mass transfer
        coefficient in bubble columns.
        Industrial & Engineering Chemistry Process Design and Development,
        13(1), 84-91.

        Catalan, L. J. J., & Rezaei, E. (2022).
        Modelling the hydrodynamics and kinetics of methane decomposition
        in catalytic liquid metal bubble reactors for hydrogen production.
        International Journal of Hydrogen Energy, 47(12), 7547-7568.
    \endverbatim

Usage
    \verbatim
    diameterModel   AkitaYoshida;
    AkitaYoshidaCoeffs
    {
        D       0.03;       // column diameter [m]
        rhol    9500;       // liquid density [kg/m^3]
        nul     2.6316e-7;  // liquid kinematic viscosity [m^2/s]
        sigma   0.37;       // surface tension [N/m]

        d0      8.09e-3;    // initial diameter (before first solve) [m]
        dMin    1e-3;       // optional clamp [m]
        dMax    2e-2;       // optional clamp [m]
        jgMin   1e-6;       // optional jg floor (freeboard/degenerate) [m/s]
    }
    \endverbatim

SourceFiles
    AkitaYoshidaDiameter.C

\*---------------------------------------------------------------------------*/

#ifndef AkitaYoshidaDiameter_H
#define AkitaYoshidaDiameter_H

#include "sphericalDiameter.H"
#include "dimensionedScalar.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diameterModels
{

/*---------------------------------------------------------------------------*\
                        Class AkitaYoshida Declaration
\*---------------------------------------------------------------------------*/

class AkitaYoshida
:
    public spherical
{
    // Private Data

        //- Column diameter
        dimensionedScalar D_;

        //- Liquid (continuous phase) density
        dimensionedScalar rhol_;

        //- Liquid kinematic viscosity
        dimensionedScalar nul_;

        //- Gas-liquid surface tension
        dimensionedScalar sigma_;

        //- Minimum superficial gas velocity used in the Froude number
        dimensionedScalar jgMin_;

        //- Minimum diameter clamp
        dimensionedScalar dMin_;

        //- Maximum diameter clamp
        dimensionedScalar dMax_;

        //- The Sauter mean diameter field
        mutable volScalarField d_;

        //- Time index of the last update
        mutable label timeIndex_;


    // Private Member Functions

        //- Evaluate the correlation into d_
        void calcD() const;


public:

    //- Runtime type information
    TypeName("AkitaYoshida");


    // Constructors

        //- Construct from dictionary and phase
        AkitaYoshida
        (
            const dictionary& diameterProperties,
            const phaseModel& phase
        );


    //- Destructor
    virtual ~AkitaYoshida();


    // Member Functions

        //- Return the diameter
        virtual tmp<volScalarField> d() const;

        //- Correct the model
        virtual void correct();

        //- Read phaseProperties dictionary
        virtual bool read(const dictionary& phaseProperties);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace diameterModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
