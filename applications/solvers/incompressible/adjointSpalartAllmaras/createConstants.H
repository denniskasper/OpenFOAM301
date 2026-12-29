// Copyright (C) 2016-2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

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

// The switch between laminar and turbulent flow in the production T2
const Transition transition(mesh, turbulence->subOrEmptyDict("RAS"), cb1, nu, cv1);
