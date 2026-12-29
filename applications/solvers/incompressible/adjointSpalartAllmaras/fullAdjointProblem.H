// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

if (fullAdjoint)
{
    Info << "\n// * * * * * * * * * *    Full adjoint, flow and turbulence   * * * * * * * * //\n" << endl;

    // Until here, adjnuTilda is the solution for a velocity and a flux that are held. Now they may change
    FullAdjoint equations
    (
        phi, U, p, nuTilda, nut, d, nu, sigma, kappa, transition, cs, cv1, cw1, cw2, cw3,
        adjU, adjp, adjnuTilda, adjnuTildaEqn, fullAdjointFill
    );

    // Minus the derivatives of the objective function
    vectorField sourceU(mesh.nCells(), Zero);
    scalarField sourcep(mesh.nCells(), 0.0);
    if (objectiveFunction.match("force"))
    {
        sourceU = - Force::calcDJdU(optimizationPatchIDs, vectorForce, U, nut, nu);
        sourcep = - Force::calcDJdp(optimizationPatchIDs, vectorForce, p);
        Info<< "Force on the optimization patches, direction " << vectorForce << ": "
            << Force::calc(optimizationPatchIDs, vectorForce, U, p, nut, nu) << endl;
    }
    equations.solve
    (
        sourceU, sourcep, adjSource.primitiveField(), adjPhi,
        fullAdjointSteps, fullAdjointVectors, fullAdjointTolerance
    );

    // Write to disk
    runTime.writeNow();

    Info << "\n// * * * * * * * * * *          End full adjoint          * * * * * * * * * * //\n" << endl;

} // Close full adjoint
