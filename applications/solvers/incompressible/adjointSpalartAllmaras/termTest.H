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
            const volScalarField T(Terms::value(term, phi, nuTilda, U, d, nu, sigma, kappa, cb1, cb2, cs, cv1, cw1, cw2, cw3));
            return scalarField(T.primitiveField()*mesh.V());
        };

        termValue[term] = calcTerm();

        // Transposed matrix times v: lower and upper change their places
        fvScalarMatrix A(Terms::derivative(term, adjnuTilda, phi, nuTilda, U, d, nu, sigma, kappa, cb1, cb2, cs, cv1, cw1, cw2, cw3));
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

    // Set adjnuTilda to the initial state
    adjnuTilda.primitiveFieldRef() = initAdjnuTilda;

    Info << "\n// * * * * * * * * * *           End term test           * * * * * * * * * * //\n" << endl;

} // Close term test
