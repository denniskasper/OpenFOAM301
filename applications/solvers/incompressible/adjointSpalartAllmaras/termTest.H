// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

if (termTest)
{
    Info << "\n// * * * * * * * * * *             Term test             * * * * * * * * * * //\n" << endl;

    // The cell test shows if the sum of all terms is correct. Here every term is tested by itself,
    // so two mistakes cannot hide each other. For a term T with the derivative A and any vector v,
    // A^T*v must be equal to the change of v*T if nuTilda changes in only one cell.

    // Create file stream object to write out the data
    std::ofstream ofsTerm("termTest.dat", std::ofstream::out);

    // Write header
    ofsTerm
        << "cellID";
    for (label term = 1; term <= 5; term++)
    {
        ofsTerm << " \t T" << term << " \t adjoint" << term << " \t FD" << term;
    }
    ofsTerm << "\n";
    ofsTerm.precision(15);

    // Save the solution
    const scalarField initNuTilda = nuTilda.primitiveField();
    const scalarField initAdjnuTilda = adjnuTilda.primitiveField();

    // Any vector v will do, each cell has a different value
    forAll(adjnuTilda, cI)
    {
        adjnuTilda[cI] = Foam::cos(2.1*cI);
    }
    const scalarField v = adjnuTilda.primitiveField();

    // Change of nuTilda. It must be small, because nuTilda is tiny close to a wall
    const scalar termStep = 1e-7*gMax(initNuTilda);

    // Value of the term T, A^T*v and the finite differences, multiplied with the volume
    List<scalarField> termValue(6), termAdj(6), termFD(6);

    for (label term = 1; term <= 5; term++)  // Loop over all terms
    {
        auto calcTerm = [&]()
        {
            const volScalarField T(Terms::value(term, phi, nuTilda, U, d, nu, sigma, kappa, transition, cb2, cs, cv1, cw1, cw2, cw3));
            return scalarField(T.primitiveField()*mesh.V());
        };

        termValue[term] = calcTerm();

        // Transposed matrix times v: lower and upper change their places
        fvScalarMatrix A(Terms::derivative(term, adjnuTilda, phi, nuTilda, U, d, nu, sigma, kappa, transition, cb2, cs, cv1, cw1, cw2, cw3));
        termAdj[term] = A.D()*v;
        if (A.hasUpper() || A.hasLower())
        {
            const scalarField& upper = A.upper();
            const scalarField& lower = A.lower();
            forAll(upper, fI)
            {
                termAdj[term][mesh.owner()[fI]] += lower[fI]*v[mesh.neighbour()[fI]];
                termAdj[term][mesh.neighbour()[fI]] += upper[fI]*v[mesh.owner()[fI]];
            }
        }
        if (term == 3)
        {
            termAdj[term] -= NonOrthogonalPart::calcTransposed(mesh, nuTilda, adjnuTilda, sigma, nu);
        }

        termFD[term].setSize(mesh.nCells());
        forAll(initNuTilda, cI)  // Loop over all cells
        {
            // Forward perturbation
            nuTilda[cI] = initNuTilda[cI] + termStep;
            nuTilda.correctBoundaryConditions();
            const scalar termForw = sum(v*calcTerm());

            // Backward perturbation
            nuTilda[cI] = initNuTilda[cI] - termStep;
            nuTilda.correctBoundaryConditions();
            const scalar termBack = sum(v*calcTerm());

            // Set nuTilda to the initial state
            nuTilda[cI] = initNuTilda[cI];
            nuTilda.correctBoundaryConditions();

            termFD[term][cI] = (termForw - termBack)/(2.0*termStep);
        }

        Info<< "T" << term << ": largest error = "
            << 100.0*max(mag(termAdj[term] - termFD[term])())/max(mag(termFD[term])()) << " %" << endl;
    }

    // Write to file
    forAll(initNuTilda, cI)
    {
        ofsTerm << cI;
        for (label term = 1; term <= 5; term++)
        {
            ofsTerm << "\t" << termValue[term][cI] << "\t" << termAdj[term][cI] << "\t" << termFD[term][cI];
        }
        ofsTerm << "\n";
    }

    // Close the ofstream object
    ofsTerm.close();


    // The same test for the velocity, one component in one cell at a time. Only T2 and T5 use it
    std::ofstream ofsTermU("termTestU.dat", std::ofstream::out);
    ofsTermU << "cellID \t component \t adjoint2 \t FD2 \t adjoint5 \t FD5\n";
    ofsTermU.precision(15);

    const vectorField initU = U.primitiveField();
    const scalar termStepU = 1e-7*gMax(mag(initU)());

    // Sum of v*T, multiplied with the volume
    auto sumTerm = [&](const label term)
    {
        const volScalarField T(Terms::value(term, phi, nuTilda, U, d, nu, sigma, kappa, transition, cb2, cs, cv1, cw1, cw2, cw3));
        return sum(v*T.primitiveField()*mesh.V());
    };

    const labelList termsU({2, 5});
    List<vectorField> termAdjU(2), termFDU(2);

    forAll(termsU, i)
    {
        termAdjU[i] = FlowDerivative::calcTransposedU(termsU[i], adjnuTilda, nuTilda, U, d, nu, kappa, transition, cs, cv1, cw1, cw2, cw3);
        termFDU[i] = vectorField(mesh.nCells(), Zero);

        forAll(initU, cI)  // Loop over all cells
        {
            for (direction cmpt = 0; cmpt < vector::nComponents; cmpt++)
            {
                if (mesh.solutionD()[cmpt] == -1) continue;  // direction that is not solved in 2D

                // Forward and backward, with one and with two steps. Together their error is much smaller.
                // T2 needs it with the transition BCM: gamma has a very strong curvature close above the limit
                auto difference = [&](const scalar step)
                {
                    U[cI][cmpt] = initU[cI][cmpt] + step;
                    U.correctBoundaryConditions();
                    const scalar termForw = sumTerm(termsU[i]);

                    U[cI][cmpt] = initU[cI][cmpt] - step;
                    U.correctBoundaryConditions();
                    return termForw - sumTerm(termsU[i]);
                };
                termFDU[i][cI][cmpt] = (8.0*difference(termStepU) - difference(2.0*termStepU))/(12.0*termStepU);

                // Set U to the initial state
                U[cI] = initU[cI];
                U.correctBoundaryConditions();
            }
        }

        Info<< "T" << termsU[i] << ", velocity: largest error = "
            << 100.0*max(cmptMax(cmptMag(termAdjU[i] - termFDU[i])))/max(cmptMax(cmptMag(termFDU[i]))) << " %" << endl;
    }

    forAll(initU, cI)
    {
        for (direction cmpt = 0; cmpt < vector::nComponents; cmpt++)
        {
            if (mesh.solutionD()[cmpt] == -1) continue;

            ofsTermU << cI << "\t" << label(cmpt);
            forAll(termsU, i)
            {
                ofsTermU << "\t" << termAdjU[i][cI][cmpt] << "\t" << termFDU[i][cI][cmpt];
            }
            ofsTermU << "\n";
        }
    }
    ofsTermU.close();


    // The same test for the flux, one face at a time, also at the boundary. Only T1 uses it
    std::ofstream ofsTermPhi("termTestPhi.dat", std::ofstream::out);
    ofsTermPhi << "faceID \t adjoint1 \t FD1\n";
    ofsTermPhi.precision(15);

    const surfaceScalarField termAdjPhi(FlowDerivative::calcTransposedPhi(adjnuTilda.primitiveField(), phi, nuTilda));
    const scalar termStepPhi = 1e-7*gMax(mag(phi.primitiveField())());
    scalar maxErrorPhi = 0.0, maxFDPhi = 0.0;

    auto testFace = [&](const label faceID, scalar& phiFace, const scalar adj)
    {
        const scalar initPhi = phiFace;
        phiFace = initPhi + termStepPhi;
        const scalar termForw = sumTerm(1);
        phiFace = initPhi - termStepPhi;
        const scalar termBack = sumTerm(1);
        phiFace = initPhi;

        const scalar termFDPhi = (termForw - termBack)/(2.0*termStepPhi);
        maxErrorPhi = max(maxErrorPhi, mag(adj - termFDPhi));
        maxFDPhi = max(maxFDPhi, mag(termFDPhi));
        ofsTermPhi << faceID << "\t" << adj << "\t" << termFDPhi << "\n";
    };

    forAll(phi, fI)  // Loop over the internal faces
    {
        testFace(fI, phi[fI], termAdjPhi[fI]);
    }
    forAll(phi.boundaryField(), patchI)
    {
        forAll(phi.boundaryField()[patchI], fI)
        {
            testFace(mesh.boundary()[patchI].start() + fI, phi.boundaryFieldRef()[patchI][fI], termAdjPhi.boundaryField()[patchI][fI]);
        }
    }
    ofsTermPhi.close();

    Info<< "T1, flux: largest error = " << 100.0*maxErrorPhi/maxFDPhi << " %" << endl;

    // Set adjnuTilda to the initial state
    adjnuTilda.primitiveFieldRef() = initAdjnuTilda;

    Info << "\n// * * * * * * * * * *           End term test           * * * * * * * * * * //\n" << endl;

} // Close term test
