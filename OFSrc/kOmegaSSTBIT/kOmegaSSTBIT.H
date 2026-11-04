/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Custom library: bubble-induced turbulence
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
    Foam::RASModels::kOmegaSSTBIT

Description
    k-omega-SST turbulence model for the continuous phase of a dispersed
    bubbly flow, extended with the bubble-induced turbulence (BIT) source
    terms of Ma et al. (2017) in the form applied by Liao et al. (2019):

    \verbatim
        Sk     = Ck |F_D| |u_d - u_c| = Ck K |u_d - u_c|^2
        Seps   = Ceps Sk / tauB,   tauB = d / |u_d - u_c|
        Somega = Seps/(betaStar k) - (omega/k) Sk
    \endverbatim

    with the DNS-calibrated pre-factors

    \verbatim
        Ck   = min(Ck0 Rep^nCk, CkMax) = min(0.18 Rep^0.23, 1)
        Ceps = Ceps0 CD               = 0.3 CD
    \endverbatim

    where K is the interphase drag coefficient, Rep the dispersed-phase
    Reynolds number and CD the drag coefficient.

    Supports systems with an arbitrary number of phases: the dispersed
    phases contributing BIT may be specified with the optional
    \c dispersedPhases entry (defaulting to all moving phases other than
    the phase to which the model is applied), following the pattern of
    kOmegaSSTSato. Dispersed phases without a dispersed drag model with
    respect to the continuous phase are skipped.

    References:
    \verbatim
        Ma, T., Santarelli, C., Ziegenhein, T., Lucas, D., Fröhlich, J.
        "Direct numerical simulation-based Reynolds-averaged closure for
        bubble-induced turbulence"
        Physical Review Fluids 2 (2017) 034301.

        Liao, Y., Ma, T., Krepper, E., Lucas, D., Fröhlich, J.
        "Application of a novel model for bubble-induced turbulence to
        bubbly flows in containers and vertical pipes"
        Chemical Engineering Science 202 (2019) 55-69.
    \endverbatim

    The default model coefficients are:
    \verbatim
        kOmegaSSTBITCoeffs
        {
            Ck0         0.18;
            nCk         0.23;
            CkMax       1.0;
            Ceps0       0.3;
            magUrMin    1e-6;   // [m/s] slip-velocity regularisation
            dispersedPhases (gas);  // optional
        }
    \endverbatim

SourceFiles
    kOmegaSSTBIT.C

\*---------------------------------------------------------------------------*/

#ifndef kOmegaSSTBIT_H
#define kOmegaSSTBIT_H

#include "kOmegaSST.H"
#include "phaseSystem.H"
#include "hashedWordList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace RASModels
{

/*---------------------------------------------------------------------------*\
                        Class kOmegaSSTBIT Declaration
\*---------------------------------------------------------------------------*/

template<class BasicMomentumTransportModel>
class kOmegaSSTBIT
:
    public kOmegaSST<BasicMomentumTransportModel>
{
    // Private Data

        //- The continuous phase to which this turbulence model is applied
        const phaseModel& phase_;

        //- True if a list of dispersed phases is specified in the dictionary
        bool hasDispersedPhaseNames_;

        //- Optional list of names of dispersed phases
        hashedWordList dispersedPhaseNames_;


    // Private Member Functions

        //- Return the dispersed phase models
        UPtrList<const phaseModel> getDispersedPhases() const;

        //- Accumulate the volumetric BIT sources for the k equation
        //  [kg/m/s^3] and the epsilon equation [kg/m/s^4]
        void addBITSources(volScalarField& Sk, volScalarField& Seps) const;


protected:

    // Protected data

        // Model coefficients (Ma et al. 2017, Liao et al. 2019)

            //- Pre-factor in Ck, default 0.18
            dimensionedScalar Ck0_;

            //- Reynolds-number exponent in Ck, default 0.23
            dimensionedScalar nCk_;

            //- Upper bound of Ck, default 1.0
            dimensionedScalar CkMax_;

            //- Pre-factor in Ceps = Ceps0*CD, default 0.3
            dimensionedScalar Ceps0_;

            //- Continuous-phase fraction below which the BIT sources are
            //  switched off (phase inversion), default 0.5
            dimensionedScalar alphaInversion_;

            //- Minimum slip velocity magnitude [m/s], default 1e-6
            dimensionedScalar magUrMin_;


    // Protected Member Functions

        //- BIT source for the k equation
        virtual tmp<fvScalarMatrix> kSource() const;

        //- BIT source for the omega equation
        virtual tmp<fvScalarMatrix> omegaSource() const;


public:

    typedef typename BasicMomentumTransportModel::alphaField alphaField;
    typedef typename BasicMomentumTransportModel::rhoField rhoField;


    //- Runtime type information
    TypeName("kOmegaSSTBIT");


    // Constructors

        //- Construct from components
        kOmegaSSTBIT
        (
            const alphaField& alpha,
            const rhoField& rho,
            const volVectorField& U,
            const surfaceScalarField& alphaRhoPhi,
            const surfaceScalarField& phi,
            const viscosity& viscosity,
            const word& type = typeName
        );

        //- Disallow default bitwise copy construction
        kOmegaSSTBIT(const kOmegaSSTBIT&) = delete;


    //- Destructor
    virtual ~kOmegaSSTBIT()
    {}


    // Member Functions

        //- Read model coefficients if they have changed
        virtual bool read();


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const kOmegaSSTBIT&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "kOmegaSSTBIT.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
