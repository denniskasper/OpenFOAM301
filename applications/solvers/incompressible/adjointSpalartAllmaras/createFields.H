// Copyright (C) 2016-2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

Info<< "Reading field p\n" << endl;
volScalarField p
(
    IOobject
    (
        "p",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

// Flux of the flow solver. It comes from the pressure equation and is not the same as the
// interpolated velocity. Like the velocity, it is held when the mesh is moved.
Info<< "Reading field phi\n" << endl;
surfaceScalarField phi
(
    IOobject
    (
        "phi",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info << "Reading field nut\n" << endl;

volScalarField nut
(
    IOobject
    (
        "nut",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info << "Reading field nuTilda\n" << endl;

volScalarField nuTilda
(
    IOobject
    (
        "nuTilda",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info << "Reading field adjnuTilda\n" << endl;

volScalarField adjnuTilda
(
    IOobject
    (
        "adjnuTilda",
        runTime.name(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading optimizationProperties\n" << endl;

IOdictionary optimizationProperties
(
    IOobject
    (
        "optimizationProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

Info<< "Reading physicalProperties\n" << endl;
 
IOdictionary physicalProperties
(
    IOobject
    (
        "physicalProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

Info << "Create field adjSource\n" << endl;

volScalarField adjSource
(
    IOobject
    (
        "adjSource",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("adjSource", dimless, scalar(0.0))
);

// Right-hand sides for the adjoint equation of the flow, see flowDerivative.H
Info << "Create fields adjSourceU and adjSourcePhi\n" << endl;

volVectorField adjSourceU
(
    IOobject
    (
        "adjSourceU",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("adjSourceU", dimless, vector::zero)
);

surfaceScalarField adjSourcePhi
(
    IOobject
    (
        "adjSourcePhi",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("adjSourcePhi", dimless, scalar(0.0))
);

// Adjoint variables of the flow, see fullAdjoint.H. They have the boundary conditions of U and p with the value 0
Info << "Create fields adjU, adjp and adjPhi\n" << endl;

volVectorField adjU
(
    IOobject
    (
        "adjU",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    U
);
adjU == dimensionedVector(U.dimensions(), Zero);

volScalarField adjp
(
    IOobject
    (
        "adjp",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    p
);
adjp == dimensionedScalar(p.dimensions(), 0.0);

surfaceScalarField adjPhi
(
    IOobject
    (
        "adjPhi",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("adjPhi", dimless, scalar(0.0))
);

// create field for adjoint sensitivities
Info << "Create field adjSensField\n" << endl;

// pointVectorField adjSensitivities
// (
//     IOobject
//     (
//         "adjSensitivities",
//         runTime.name(),
//         mesh,
//         IOobject::NO_READ,
//         IOobject::AUTO_WRITE
//     ),
//     pointMesh::New(mesh),
//     dimensionedVector("vector", dimless, vector::zero)
// );

pointScalarField adjSensField
(
    IOobject
    (
        "adjSensField",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    pointMesh::New(mesh),
    dimensionedScalar("adjSensField", dimless, scalar(0.0)),
    valuePointPatchField<scalar>::typeName
);

// create field for finite difference sensitivities
Info << "Create field fdSensField\n" << endl;

// pointVectorField FDSensitivities
// (
//     IOobject
//     (
//         "FDSensitivities",
//         runTime.name(),
//         mesh,
//         IOobject::NO_READ,
//         IOobject::AUTO_WRITE
//     ),
//     pointMesh::New(mesh),
//     dimensionedVector("vector", dimless, vector::zero)
// );

pointScalarField fdSensField
(
    IOobject
    (
        "fdSensField",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    pointMesh::New(mesh),
    dimensionedScalar("fdSensField", dimless, scalar(0.0)),
    valuePointPatchField<scalar>::typeName
);

// Needed to call nut.correctBoundaryConditions() in the primal problem? not sure why its needed?
autoPtr<viscosityModel> viscosity(viscosityModel::New(mesh));

autoPtr<incompressible::momentumTransportModel> turbulence
(
    incompressible::momentumTransportModel::New(U, phi, viscosity())
);

volVectorField dStar
(
    IOobject
    (
        "dStar",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    vector(1, 1, 0)
);

// Computing field d
const volScalarField d = SpalartAllmaras::d(mesh);







// fields for checking
volVectorField checkRNS
(
    IOobject
    (
        "checkRNS",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("checkRNS", dimAcceleration, vector(10, 10, 10))
);

volVectorField pRNSpNut
(
    IOobject
    (
        "pRNSpNut",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("pRNSpNut", dimensionSet(0, -1, -1, 0, 0, 0, 0), vector(10, 10, 10))
//     dimensionedVector("pRNSpNut", dimAcceleration, vector(10, 10, 10))    
);

volVectorField pRNSpNutFD
(
    IOobject
    (
        "pRNSpNutFD",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("pRNSpNutFD", dimAcceleration, vector(10, 10, 10))
);

volScalarField pNutpNuTilda
(
    IOobject
    (
        "pNutpNuTilda",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("pNutpNuTilda", dimless, scalar(10.0))
);

volScalarField pNutpNuTildaFD
(
    IOobject
    (
        "pNutpNuTildaFD",
        runTime.name(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("pNutpNuTildaFD", dimKinematicViscosity, scalar(10.0))
);