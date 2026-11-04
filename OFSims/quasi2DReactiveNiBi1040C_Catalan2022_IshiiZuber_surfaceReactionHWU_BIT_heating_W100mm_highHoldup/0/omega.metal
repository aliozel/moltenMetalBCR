FoamFile
{
    format      ascii;
    class       volScalarField;
    object      omega.metal;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

dimensions      [0 0 -1 0 0 0 0];

internalField   uniform 1;

boundaryField
{
    inlet
    {
        type            fixedValue;
        value           uniform 1;
    }
    outlet
    {
        type            inletOutlet;
        inletValue      uniform 1;
        value           uniform 1;
    }
    leftWall
    {
        type            omegaWallFunction;
        value           uniform 1;
    }
    rightWall
    {
        type            omegaWallFunction;
        value           uniform 1;
    }
    frontAndBack
    {
        type            empty;
    }
}
