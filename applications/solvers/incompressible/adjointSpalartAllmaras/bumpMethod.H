// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

if (adjAnalysis.match("bumps") || fdAnalysis.match("bumps"))
{
    Info << "\n// * * * * * * * * * *       Bumps as shape parameters     * * * * * * * * * * //\n" << endl;

    // Get the bumps
    const List<dictionary> bumps(optimizationProperties.lookup("bumps"));
    const scalar bumpDistance = readScalar(optimizationProperties.lookup("bumpDistance"));

    // Save the initial mesh point positions
    const pointField initMeshPoints = mesh.points();

    // Movement of all mesh points if the height of a bump changes by 1
    List<vectorField> V(bumps.size());
    forAll(bumps, bumpI)
    {
        V[bumpI] = Bumps::calcDisplacement(mesh, optimizationPatchIDs, bumps[bumpI], bumpDistance);

        // Write it to disk, to look at it in ParaView
        pointVectorField bumpField
        (
            IOobject("bump" + Foam::name(bumpI), runTime.name(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
            pointMesh::New(mesh),
            dimensionedVector("0", dimless, Zero)
        );
        bumpField.primitiveFieldRef() = V[bumpI];
        bumpField.write();
    }

    // Adjoint method for all bumps. It comes first, because the finite differences change nuTilda
    if (adjAnalysis.match("bumps"))
    {
        // Create file stream object to write out the sensitivity data
        std::ofstream ofsBumpsAdj("sensitivityDataBumpsAdj.dat", std::ofstream::out);
        ofsBumpsAdj.precision(12);
        ofsBumpsAdj << "bumpID \t stepSize \t adjSens \n";

        forAll(bumps, bumpI)  // Loop over all bumps
        {
            for(scalar FDStep = FDStepStart; FDStep <= FDStepStop; FDStep *= FDStepSize)    // loop over the step sizes
            {
                Info<< "Adjoint, bump " << bumpI << ", FDStep = " << FDStep << endl;

                // Forward perturbation
                mesh.setPoints(initMeshPoints + FDStep*V[bumpI]);
                scalar lambdaDotResForw = SensitivityAnalysis::calcAdjointDotResidual(mesh, runTime, nuTilda, nut, adjnuTilda, U, phi, p, dStar, rho, transition, cb2, kappa, sigma, cs, nu, cw1, cw2, cw3, cv1, objectiveFunction, vectorForce, optimizationPatchIDs);
                if (fullAdjoint)
                {
                    lambdaDotResForw += FullAdjoint::calcAdjointDotFlow(adjU, adjp, adjPhi, phi, U, p, nut, nu);
                }

                // Backward perturbation
                mesh.setPoints(initMeshPoints - FDStep*V[bumpI]);
                scalar lambdaDotResBack = SensitivityAnalysis::calcAdjointDotResidual(mesh, runTime, nuTilda, nut, adjnuTilda, U, phi, p, dStar, rho, transition, cb2, kappa, sigma, cs, nu, cw1, cw2, cw3, cv1, objectiveFunction, vectorForce, optimizationPatchIDs);
                if (fullAdjoint)
                {
                    lambdaDotResBack += FullAdjoint::calcAdjointDotFlow(adjU, adjp, adjPhi, phi, U, p, nut, nu);
                }

                // Write to file
                ofsBumpsAdj << bumpI << "\t" << FDStep << "\t" << (lambdaDotResForw - lambdaDotResBack)/(2.0*FDStep) << "\n";

                // Set mesh to initial state
                mesh.setPoints(initMeshPoints);
            }
        }
    }

    // Finite differences for all bumps
    if (fdAnalysis.match("bumps"))
    {
        // Create file stream object to write out the sensitivity data
        std::ofstream ofsBumpsFD("sensitivityDataBumpsFD.dat", std::ofstream::out);
        ofsBumpsFD.precision(12);
        ofsBumpsFD << "bumpID \t stepSize \t fdSens \n";

        forAll(bumps, bumpI)  // Loop over all bumps
        {
            for(scalar FDStep = FDStepStart; FDStep <= FDStepStop; FDStep *= FDStepSize)    // loop over the step sizes
            {
                Info<< "Finite differences, bump " << bumpI << ", FDStep = " << FDStep << endl;

                // Forward perturbation
                mesh.setPoints(initMeshPoints + FDStep*V[bumpI]);
                const scalar nuTildaForw = SensitivityAnalysis::calcnuTildaFD(mesh, runTime, U, phi, p, dStar, nut, nuTilda, rho, transition, cb2, kappa, sigma, cs, nu, cw1, cw2, cw3, cv1, objectiveFunction, maxItr, eps, relaxFac, caseExample, vectorForce, optimizationPatchIDs);

                // Backward perturbation
                mesh.setPoints(initMeshPoints - FDStep*V[bumpI]);
                const scalar nuTildaBack = SensitivityAnalysis::calcnuTildaFD(mesh, runTime, U, phi, p, dStar, nut, nuTilda, rho, transition, cb2, kappa, sigma, cs, nu, cw1, cw2, cw3, cv1, objectiveFunction, maxItr, eps, relaxFac, caseExample, vectorForce, optimizationPatchIDs);

                // Write to file
                ofsBumpsFD << bumpI << "\t" << FDStep << "\t" << (nuTildaForw - nuTildaBack)/(2.0*FDStep) << "\n";

                // Set mesh to initial state
                mesh.setPoints(initMeshPoints);
            }
        }
    }

    Info << "\n// * * * * * * * *      End bumps as shape parameters      * * * * * * * * * //\n" << endl;

} // Close bumps
