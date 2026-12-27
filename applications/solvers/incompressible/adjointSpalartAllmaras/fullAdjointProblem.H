if (fullAdjoint)
{
    Info << "\n// * * * * * * * * * *    Full adjoint, flow and turbulence   * * * * * * * * //\n" << endl;

    // Until here, adjnuTilda is the solution for a velocity and a flux that are held. Now they may change
    FullAdjoint equations
    (
        phi, U, p, nuTilda, nut, d, nu, sigma, kappa, cb1, cs, cv1, cw1, cw2, cw3,
        adjU, adjp, adjnuTilda, adjnuTildaEqn, fullAdjointFill
    );
    equations.solve(adjSource.primitiveField(), adjPhi, fullAdjointSteps, fullAdjointVectors, fullAdjointTolerance);

    // Write to disk
    runTime.writeNow();

    Info << "\n// * * * * * * * * * *          End full adjoint          * * * * * * * * * * //\n" << endl;

} // Close full adjoint
