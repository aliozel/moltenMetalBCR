/*---------------------------------------------------------------------------*\
    Tomiyama wall lubrication with the wall distance bounded from below.
    See TomiyamaBoundedWallLubrication.H.
\*---------------------------------------------------------------------------*/

#include "TomiyamaBoundedWallLubrication.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace wallLubricationModels
{
    defineTypeNameAndDebug(TomiyamaBoundedWallLubrication, 0);
    addToRunTimeSelectionTable
    (
        wallLubricationModel,
        TomiyamaBoundedWallLubrication,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::wallLubricationModels::TomiyamaBoundedWallLubrication::
TomiyamaBoundedWallLubrication
(
    const dictionary& dict,
    const phaseInterface& interface
)
:
    dispersedWallLubricationModel(dict, interface),
    D_("Cwd", dimLength, dict),
    yMinFactor_(dict.lookupOrDefault<scalar>("yMinFactor", 0.5))
{
    Info<< "    " << typeName << ": wall distance bounded below by "
        << yMinFactor_ << " d" << endl;
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::wallLubricationModels::TomiyamaBoundedWallLubrication::
~TomiyamaBoundedWallLubrication()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volVectorField>
Foam::wallLubricationModels::TomiyamaBoundedWallLubrication::Fi() const
{
    const volVectorField Ur(interface_.Ur());

    const volVectorField& n(nWall());

    // Wall distance, not closer than yMinFactor bubble diameters
    const volScalarField y
    (
        max(yWall(), yMinFactor_*interface_.dispersed().d())
    );

    const volScalarField Eo(interface_.Eo());

    return zeroGradWalls
    (
        (
            pos0(Eo - 1)*neg(Eo - 5)*exp(-0.933*Eo + 0.179)
          + pos0(Eo - 5)*neg(Eo - 33)*(0.00599*Eo - 0.0187)
          + pos0(Eo - 33)*0.179
        )
       *0.5
       *interface_.dispersed().d()
       *(
            1/sqr(y)
          - 1/sqr(max(D_ - y, yMinFactor_*interface_.dispersed().d()))
        )
       *interface_.continuous().rho()
       *magSqr(Ur - (Ur & n)*n)
       *n
    );
}


// ************************************************************************* //
