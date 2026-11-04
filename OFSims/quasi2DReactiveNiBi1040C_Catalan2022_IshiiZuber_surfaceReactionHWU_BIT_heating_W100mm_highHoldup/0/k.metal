FoamFile
{
    format      ascii;
    class       volScalarField;
    object      k.metal;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

dimensions      [0 2 -2 0 0 0 0];

internalField   uniform 1e-5;

boundaryField
{
    inlet
    {
        type            fixedValue;
        value           uniform 1e-5;
    }
    outlet
    {
        type            inletOutlet;
        inletValue      uniform 1e-5;
        value           uniform 1e-5;
    }
    leftWall
    {
        type            kqRWallFunction;
        value           uniform 1e-5;
    }
    rightWall
    {
        type            kqRWallFunction;
        value           uniform 1e-5;
    }
    frontAndBack
    {
        type            empty;
    }
}
