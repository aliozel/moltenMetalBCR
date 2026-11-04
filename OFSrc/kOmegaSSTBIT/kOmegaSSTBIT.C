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

\*---------------------------------------------------------------------------*/

#include "kOmegaSSTBIT.H"
#include "fvModels.H"
#include "fvConstraints.H"
#include "phaseSystem.H"
#include "dispersedPhaseInterface.H"
#include "dispersedDragModel.H"
#include "fvmSup.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace RASModels
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicMomentumTransportModel>
kOmegaSSTBIT<BasicMomentumTransportModel>::kOmegaSSTBIT
(
    const alphaField& alpha,
    const rhoField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const viscosity& viscosity,
    const word& type
)
:
    kOmegaSST<BasicMomentumTransportModel>
    (
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        viscosity,
        type
    ),

    phase_(refCast<const phaseModel>(viscosity)),

    hasDispersedPhaseNames_(this->coeffDict().found("dispersedPhases")),

    dispersedPhaseNames_
    (
        this->coeffDict().lookupOrDefault("dispersedPhases", hashedWordList())
    ),

    Ck0_("Ck0", this->coeffDict(), 0.18),
    nCk_("nCk", this->coeffDict(), 0.23),
    CkMax_("CkMax", this->coeffDict(), 1.0),
    Ceps0_("Ceps0", this->coeffDict(), 0.3),
    alphaInversion_("alphaInversion", this->coeffDict(), 0.5),

    magUrMin_
    (
        "magUrMin",
        dimVelocity,
        this->coeffDict().template lookupOrDefault<scalar>("magUrMin", 1e-6)
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicMomentumTransportModel>
bool kOmegaSSTBIT<BasicMomentumTransportModel>::read()
{
    if (kOmegaSST<BasicMomentumTransportModel>::read())
    {
        Ck0_.readIfPresent(this->coeffDict());
        nCk_.readIfPresent(this->coeffDict());
        CkMax_.readIfPresent(this->coeffDict());
        Ceps0_.readIfPresent(this->coeffDict());
        alphaInversion_.readIfPresent(this->coeffDict());
        magUrMin_.readIfPresent(this->coeffDict());

        return true;
    }
    else
    {
        return false;
    }
}


template<class BasicMomentumTransportModel>
UPtrList<const phaseModel>
kOmegaSSTBIT<BasicMomentumTransportModel>::getDispersedPhases() const
{
    UPtrList<const phaseModel> dispersedPhases;

    const phaseSystem& fluid = phase_.fluid();

    if (hasDispersedPhaseNames_)
    {
        dispersedPhases.resize(dispersedPhaseNames_.size());

        forAll(dispersedPhaseNames_, dispersedPhasei)
        {
            dispersedPhases.set
            (
                dispersedPhasei,
                &fluid.phases()[dispersedPhaseNames_[dispersedPhasei]]
            );
        }
    }
    else
    {
        dispersedPhases.resize(fluid.movingPhases().size() - 1);

        label dispersedPhasei = 0;

        forAll(fluid.movingPhases(), movingPhasei)
        {
            const phaseModel& otherPhase = fluid.movingPhases()[movingPhasei];

            if (&otherPhase != &phase_)
            {
                dispersedPhases.set
                (
                    dispersedPhasei ++,
                    &otherPhase
                );
            }
        }
    }

    return dispersedPhases;
}


template<class BasicMomentumTransportModel>
void kOmegaSSTBIT<BasicMomentumTransportModel>::addBITSources
(
    volScalarField& Sk,
    volScalarField& Seps
) const
{
    const phaseSystem& fluid = phase_.fluid();

    // Molecular kinematic viscosity of the continuous phase
    const volScalarField nuc(phase_.fluidThermo().nu());

    UPtrList<const phaseModel> dispersedPhases(getDispersedPhases());

    forAllIter(UPtrList<const phaseModel>, dispersedPhases, phaseIter)
    {
        const phaseModel& dispersed = phaseIter();

        const dispersedPhaseInterface interface(dispersed, phase_);

        if
        (
            !fluid.foundInterfacialModel
            <
                dragModels::dispersedDragModel
            >(interface)
        )
        {
            continue;
        }

        const dragModels::dispersedDragModel& drag =
            fluid.lookupInterfacialModel
            <
                dragModels::dispersedDragModel
            >(interface);

        const volScalarField magUr
        (
            max(mag(this->U_ - dispersed.U()), magUrMin_)
        );

        // Dispersed-phase Reynolds number
        const volScalarField Rep(magUr*dispersed.d()/nuc);

        // DNS-calibrated pre-factor Ck = min(Ck0 Rep^nCk, CkMax)
        const volScalarField Ck
        (
            min(Ck0_*pow(Rep, nCk_.value()), CkMax_)
        );

        // Drag work: Sk = Ck K |ur|^2   [kg/m/s^3]
        // Weighted by the continuous-phase fraction and switched off
        // beyond phase inversion (alpha_c < alphaInversion, e.g. in the
        // freeboard), where the dispersed drag description does not
        // apply; reduces to the original model in the bubbly regime.
        const volScalarField w
        (
            this->alpha_*pos0(this->alpha_ - alphaInversion_)
        );

        const volScalarField SkD(w*Ck*drag.K()*sqr(magUr));

        Sk += SkD;

        // Seps = Ceps0 CD Sk/tauB with tauB = d/|ur| and CD|ur| = CdRe nuc/d,
        // hence Seps = Ceps0 CdRe nuc/d^2 Sk   [kg/m/s^4]
        Seps += Ceps0_*drag.CdRe()*nuc/sqr(dispersed.d())*SkD;
    }
}


template<class BasicMomentumTransportModel>
tmp<fvScalarMatrix>
kOmegaSSTBIT<BasicMomentumTransportModel>::kSource() const
{
    tmp<volScalarField> tSk
    (
        volScalarField::New
        (
            IOobject::groupName("SkBIT", this->alphaRhoPhi_.group()),
            this->mesh_,
            dimensionedScalar(dimDensity*sqr(dimVelocity)/dimTime, 0)
        )
    );

    tmp<volScalarField> tSeps
    (
        volScalarField::New
        (
            IOobject::groupName("SepsBIT", this->alphaRhoPhi_.group()),
            this->mesh_,
            dimensionedScalar(dimDensity*sqr(dimVelocity)/sqr(dimTime), 0)
        )
    );

    addBITSources(tSk.ref(), tSeps.ref());

    return kOmegaSST<BasicMomentumTransportModel>::kSource() + tSk;
}


template<class BasicMomentumTransportModel>
tmp<fvScalarMatrix>
kOmegaSSTBIT<BasicMomentumTransportModel>::omegaSource() const
{
    tmp<volScalarField> tSk
    (
        volScalarField::New
        (
            IOobject::groupName("SkBIT", this->alphaRhoPhi_.group()),
            this->mesh_,
            dimensionedScalar(dimDensity*sqr(dimVelocity)/dimTime, 0)
        )
    );

    tmp<volScalarField> tSeps
    (
        volScalarField::New
        (
            IOobject::groupName("SepsBIT", this->alphaRhoPhi_.group()),
            this->mesh_,
            dimensionedScalar(dimDensity*sqr(dimVelocity)/sqr(dimTime), 0)
        )
    );

    addBITSources(tSk.ref(), tSeps.ref());

    // Bounded turbulent kinetic energy
    const volScalarField kb(max(this->k_, this->kMin_));

    // Somega = Seps/(betaStar k) - (omega/k) Sk   (Liao et al. 2019, Eq. 5)
    return
        kOmegaSST<BasicMomentumTransportModel>::omegaSource()
      + tSeps/(this->betaStar_*kb)
      - fvm::Sp(tSk/kb, this->omega_);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace Foam

// ************************************************************************* //
