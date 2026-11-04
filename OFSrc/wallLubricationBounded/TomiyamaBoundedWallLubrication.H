/*---------------------------------------------------------------------------*\
Class
    Foam::wallLubricationModels::TomiyamaBoundedWallLubrication

Description
    Wall lubrication model of Tomiyama (1998) with the wall distance bounded
    from below.

    The Tomiyama coefficient varies as 1/y^2 with the distance y of the cell
    centre from the wall. The correlation describes a bubble whose centre is
    at least one bubble radius away from the wall; evaluated at smaller y, as
    happens on meshes whose wall-adjacent cells are smaller than the bubbles,
    the force grows without bound, becomes mesh dependent and drives the
    dispersed phase to unphysical velocities in cells where it is nearly
    absent. Here y is replaced by max(y, yMinFactor*d), with yMinFactor = 0.5
    by default (the bubble radius), so that the force is bounded and
    independent of the near-wall resolution.

    Reference:
    \verbatim
        Tomiyama, A. (1998).
        Struggle with computational bubble dynamics.
        Multiphase Science and Technology, 10(4), 369-405.
    \endverbatim

Usage
    \verbatim
    wallLubrication
    {
        gas_dispersedIn_metal
        {
            type            TomiyamaBounded;
            Cwd             0.03;   // characteristic channel dimension D
            yMinFactor      0.5;    // optional, default 0.5: y >= 0.5 d
        }
    }
    \endverbatim

SourceFiles
    TomiyamaBoundedWallLubrication.C

\*---------------------------------------------------------------------------*/

#ifndef TomiyamaBoundedWallLubrication_H
#define TomiyamaBoundedWallLubrication_H

#include "dispersedWallLubricationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace wallLubricationModels
{

/*---------------------------------------------------------------------------*\
                Class TomiyamaBoundedWallLubrication Declaration
\*---------------------------------------------------------------------------*/

class TomiyamaBoundedWallLubrication
:
    public dispersedWallLubricationModel
{
    // Private Data

        //- Characteristic channel dimension
        const dimensionedScalar D_;

        //- Lower bound of the wall distance as a fraction of the diameter
        const scalar yMinFactor_;


public:

    //- Runtime type information
    TypeName("TomiyamaBounded");


    // Constructors

        //- Construct from a dictionary and an interface
        TomiyamaBoundedWallLubrication
        (
            const dictionary& dict,
            const phaseInterface& interface
        );


    //- Destructor
    virtual ~TomiyamaBoundedWallLubrication();


    // Member Functions

        //- Return phase-intensive wall lubrication force. Note that this is
        //  signed relative to dispersed-continuous, not phase1-phase2.
        virtual tmp<volVectorField> Fi() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace wallLubricationModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
