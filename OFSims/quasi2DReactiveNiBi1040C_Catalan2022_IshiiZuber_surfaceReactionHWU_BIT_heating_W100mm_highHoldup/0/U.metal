FoamFile
{
    format      ascii;
    class       volVectorField;
    location    "0";
    object      U.metal;
}

dimensions      [0 1 -1 0 0 0 0];

internalField   uniform (0 0 0);

boundaryField
{
    inlet
    {
        type        fixedValue;
        value       uniform (0 0 0);
    }
    outlet
    {
        type        pressureInletOutletVelocity;
        value       $internalField;
    }
    leftWall
    {
        type            noSlip;
    }
    rightWall
    {
        type            noSlip;
    }
    frontAndBack
    {
        type            empty;
    }
}
