// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

if (cellTest)
{
    Info << "\n// * * * * * * * * * *             Cell test             * * * * * * * * * * //\n" << endl;

    // The adjoint equation is A^T*adjnuTilda = adjSource with A = dRSA/dnuTilda.
    // So if nuTilda changes in only one cell, the change of adjnuTilda*RSA must be
    // equal to adjSource in this cell. This tests every column of the matrix A.

    // Create file stream object to write out the data
    std::ofstream ofsCell("cellTest.dat", std::ofstream::out);

    // Write header
    ofsCell
        << "cellID \t xCoord \t yCoord \t zCoord \t adjSource \t FD \n";
    ofsCell.precision(12);

    // Save the solution
    const scalarField initNuTilda = nuTilda.primitiveField();

    // Change of nuTilda
    const scalar cellStep = 1e-6*gMax(initNuTilda);

    // Relative error in percent of the largest source, to look at in ParaView
    volScalarField cellTestError
    (
        IOobject
        (
            "cellTestError",
            runTime.name(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("0", dimless, 0.0)
    );
    const scalar maxSource = gMax(mag(adjSource.primitiveField())());

    forAll(initNuTilda, cI)  // Loop over all cells
    {
        // Forward perturbation
        nuTilda[cI] = initNuTilda[cI] + cellStep;
        nuTilda.correctBoundaryConditions();
        const scalar cellForw = SensitivityAnalysis::calcAdjointDotResidual(mesh, runTime, nuTilda, nut, adjnuTilda, U, phi, p, dStar, rho, transition, cb2, kappa, sigma, cs, nu, cw1, cw2, cw3, cv1, objectiveFunction, vectorForce, optimizationPatchIDs);

        // Backward perturbation
        nuTilda[cI] = initNuTilda[cI] - cellStep;
        nuTilda.correctBoundaryConditions();
        const scalar cellBack = SensitivityAnalysis::calcAdjointDotResidual(mesh, runTime, nuTilda, nut, adjnuTilda, U, phi, p, dStar, rho, transition, cb2, kappa, sigma, cs, nu, cw1, cw2, cw3, cv1, objectiveFunction, vectorForce, optimizationPatchIDs);

        // Set nuTilda to the initial state
        nuTilda[cI] = initNuTilda[cI];
        nuTilda.correctBoundaryConditions();

        const scalar cellFD = (cellForw - cellBack)/(2.0*cellStep);
        cellTestError[cI] = 100.0*mag(cellFD - adjSource[cI])/maxSource;

        // Write to file
        ofsCell
            << cI << "\t" << mesh.C()[cI].x() << "\t" << mesh.C()[cI].y() << "\t" << mesh.C()[cI].z() << "\t"
            << adjSource[cI] << "\t" << cellFD << "\n";
    }

    // Close the ofstream object
    ofsCell.close();

    // Write to disk
    cellTestError.write();

    Info<< "Largest error = " << gMax(cellTestError.primitiveField()) << " % in cell " << findMax(cellTestError.primitiveField()) << endl;

    Info << "\n// * * * * * * * * * *           End cell test           * * * * * * * * * * //\n" << endl;

} // Close cell test
