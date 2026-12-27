dimensionedScalar nu
(
    "nu",
    dimKinematicViscosity,
    physicalProperties
);

dimensionedScalar rho
(
    "rho",
    dimDensity,
    physicalProperties
);

dimensionedScalar sigma
(
    "sigma",
    dimless,
    0.66666
);

dimensionedScalar kappa
(
    "kappa",
    dimless,
    0.41
);

dimensionedScalar cb1
(
    "cb1",
    dimless,
    0.1355
);

dimensionedScalar cb2
(
    "cb2",
    dimless,
    0.622
);

dimensionedScalar cs
(
    "cs",
    dimless,
    0.3
);

dimensionedScalar cv1
(
    "cv1",
    dimless,
    7.1
);

dimensionedScalar cw1 = SpalartAllmaras::cw1(cb1, cb2, kappa, sigma);

dimensionedScalar cw2
(
    "cw2",
    dimless,
    0.3
);

dimensionedScalar cw3
(
    "cw3",
    dimless,
    2.0
);

// With the transition BCM gamma changes with the flow. These derivatives are missing, so stop here
if
(
    mesh.foundObject<volScalarField>("gamma")
 && turbulence->subOrEmptyDict("RAS").lookupOrDefault<word>("transition", "off") == "BCM"
)
{
    FatalErrorInFunction
        << "The adjoint has no derivatives for transition BCM, choose off or fixed" << exit(FatalError);
}

// The production T2 has the factor cb1*gamma. The turbulence model SpalartAllmarasBCM has the field gamma:
// 0 = laminar, 1 = turbulent. With the model SpalartAllmaras of OpenFOAM gamma is 1 everywhere.
// gamma belongs to the cells and does not change with the flow or with the shape.
const volScalarField cb1Gamma
(
    "cb1Gamma",
    mesh.foundObject<volScalarField>("gamma")
  ? cb1*mesh.lookupObject<volScalarField>("gamma")
  : cb1*volScalarField::New("one", mesh, dimensionedScalar(dimless, 1))
);
