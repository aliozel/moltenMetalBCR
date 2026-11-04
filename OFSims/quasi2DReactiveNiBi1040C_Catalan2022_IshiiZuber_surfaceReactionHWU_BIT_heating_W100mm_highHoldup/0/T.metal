/*--------------------------------*- C++ -*----------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Version:  13
     \\/     M anipulation  |
\*---------------------------------------------------------------------------*/
FoamFile
{
    format      ascii;
    class       volScalarField;
    location    "0";
    object      T.metal;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

dimensions      [0 0 0 1 0 0 0];

internalField   uniform 1313.15;

boundaryField
{
    inlet
    {
        type            fixedValue;
        value           uniform 1313.15;
    }
    outlet
    {
        type            inletOutlet;
        inletValue      uniform 1313.15;
        value           uniform 1313.15;
    }
    leftWall
    {
        type            fixedValue;
        value           uniform 1313.15;
    }
    rightWall
    {
        type            fixedValue;
        value           uniform 1313.15;
    }
    frontAndBack
    {
        type            empty;
    }
}


// ************************************************************************* //
