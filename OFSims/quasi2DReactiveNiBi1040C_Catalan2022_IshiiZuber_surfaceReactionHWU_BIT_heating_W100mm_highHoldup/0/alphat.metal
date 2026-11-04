FoamFile
{
    format      ascii;
    class       volScalarField;
    location    "0";
    object      alphat.metal;
}

dimensions      [1 -1 -1 0 0 0 0];

internalField   uniform 0;

boundaryField
{
    inlet
    {
        type        zeroGradient;
    }
    outlet
    {
        type        zeroGradient;
    }
    leftWall
    {
        type            zeroGradient;
    }
    rightWall
    {
        type            zeroGradient;
    }
    frontAndBack
    {
        type            empty;
    }
}
