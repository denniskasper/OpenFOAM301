if (termTest)
{
    Info << "\n// * * * * * * * * * *             Flow test             * * * * * * * * * * //\n" << endl;

    // The same test as in termTest.H for the equations of the flow, see flowEquations.H
    const volScalarField rAU(FlowEquations::calcRAU(phi, U, nut, nu));

    // 1/A must be the same as in foamRun. Both sides use nut of foamRun here, because this solver
    // computes nuTilda again and more strictly
    const volScalarField nutFoam(turbulence->nut());
    const scalarField rAUTest(FlowEquations::calcRAU(phi, U, nutFoam, nu)().primitiveField());
    fvVectorMatrix UEqn(fvm::div(phi, U) + turbulence->divDevSigma(U));
    UEqn.relax(mesh.solution().equationRelaxationFactor(U.name()));
    const scalarField rAUFoam(1.0/UEqn.A()().primitiveField());

    Info<< "1/A: largest difference to the matrix of OpenFOAM = "
        << 100.0*max(mag(rAUTest - rAUFoam)())/max(rAUFoam) << " %" << endl;

    // The converged solution of foamRun must fulfil the equations
    const surfaceScalarField phiEqn(FlowEquations::calcFlux(U, p, rAU));
    const scalar maxPhi = gMax(mag(phi.primitiveField())());

    Info<< "Mass balance: largest rest = "
        << 100.0*max(mag(FlowEquations::calcMassBalance(phi))())/maxPhi << " % of the largest flux" << endl;
    Info<< "Flux: largest rest = "
        << 100.0*max(mag(phi - phiEqn)).value()/maxPhi << " % of the largest flux" << endl;

    // Any vectors v will do, one for each equation
    vectorField vU(mesh.nCells());
    scalarField vp(mesh.nCells());
    surfaceScalarField vPhi(surfaceScalarField::New("vPhi", mesh, dimensionedScalar(dimless, 0.0)));
    forAll(vU, cI)
    {
        vU[cI] = vector(Foam::cos(2.1*cI), Foam::cos(1.3*cI + 1.0), Foam::cos(1.7*cI + 2.0));
        vp[cI] = Foam::sin(2.3*cI);
    }
    forAll(vPhi, fI)
    {
        vPhi[fI] = Foam::cos(1.9*fI);
    }
    forAll(vPhi.boundaryField(), patchI)
    {
        forAll(vPhi.boundaryField()[patchI], fI)
        {
            vPhi.boundaryFieldRef()[patchI][fI] = Foam::cos(1.9*(mesh.boundary()[patchI].start() + fI));
        }
    }

    // Sum of v*T for the pressure force in the momentum equation and for the flux equation
    auto sumForce = [&]()
    {
        return sum(vU & FlowEquations::calcPressureForce(p));
    };
    auto sumFlux = [&]()
    {
        const surfaceScalarField product(-vPhi*FlowEquations::calcFlux(U, p, rAU));
        scalar result = sum(product.primitiveField());
        forAll(product.boundaryField(), patchI)
        {
            result += sum(product.boundaryField()[patchI]);
        }
        return result;
    };


    // Pressure, one cell at a time. Both terms are linear in p, so the step can be large
    std::ofstream ofsFlowP("flowTestP.dat", std::ofstream::out);
    ofsFlowP << "cellID \t adjointMomentum \t FDMomentum \t adjointFlux \t FDFlux \t 1/A \t 1/A(OpenFOAM)\n";
    ofsFlowP.precision(15);

    const scalarField initP = p.primitiveField();
    const scalar stepP = gMax(mag(initP)());
    const scalarField adjForce(FlowEquations::calcTransposedPressureForce(vU, p));
    const scalarField adjFlux(FlowEquations::calcTransposedFlux(vPhi, U, p, rAU));
    scalarField FDForce(mesh.nCells()), FDFlux(mesh.nCells());

    forAll(initP, cI)  // Loop over all cells
    {
        p[cI] = initP[cI] + stepP;
        p.correctBoundaryConditions();
        FDForce[cI] = sumForce();
        FDFlux[cI] = sumFlux();

        p[cI] = initP[cI] - stepP;
        p.correctBoundaryConditions();
        FDForce[cI] = (FDForce[cI] - sumForce())/(2.0*stepP);
        FDFlux[cI] = (FDFlux[cI] - sumFlux())/(2.0*stepP);

        // Set p to the initial state
        p[cI] = initP[cI];
        p.correctBoundaryConditions();

        ofsFlowP
            << cI << "\t" << adjForce[cI] << "\t" << FDForce[cI] << "\t" << adjFlux[cI] << "\t" << FDFlux[cI]
            << "\t" << rAUTest[cI] << "\t" << rAUFoam[cI] << "\n";
    }
    ofsFlowP.close();

    Info<< "Momentum, pressure: largest error = " << 100.0*max(mag(adjForce - FDForce)())/max(mag(FDForce)()) << " %" << endl;
    Info<< "Flux, pressure: largest error = " << 100.0*max(mag(adjFlux - FDFlux)())/max(mag(FDFlux)()) << " %" << endl;


    // Mass balance, one face at a time
    std::ofstream ofsFlowPhi("flowTestPhi.dat", std::ofstream::out);
    ofsFlowPhi << "faceID \t adjointMass \t FDMass \t phi(equation) \t phi(foamRun)\n";
    ofsFlowPhi.precision(15);

    const surfaceScalarField adjMass(FlowEquations::calcTransposedMassBalance(vp, phi));
    const scalar stepPhi = gMax(mag(phi.primitiveField())());
    scalar maxErrorMass = 0.0, maxFDMass = 0.0;

    auto testMass = [&](const label faceID, scalar& phiFace, const scalar adj, const scalar eqn)
    {
        const scalar initPhi = phiFace;
        phiFace = initPhi + stepPhi;
        const scalar forw = sum(vp*FlowEquations::calcMassBalance(phi));
        phiFace = initPhi - stepPhi;
        const scalar back = sum(vp*FlowEquations::calcMassBalance(phi));
        phiFace = initPhi;

        const scalar FD = (forw - back)/(2.0*stepPhi);
        maxErrorMass = max(maxErrorMass, mag(adj - FD));
        maxFDMass = max(maxFDMass, mag(FD));
        ofsFlowPhi << faceID << "\t" << adj << "\t" << FD << "\t" << eqn << "\t" << initPhi << "\n";
    };

    forAll(phi, fI)  // Loop over the internal faces
    {
        testMass(fI, phi[fI], adjMass[fI], phiEqn[fI]);
    }
    forAll(phi.boundaryField(), patchI)
    {
        forAll(phi.boundaryField()[patchI], fI)
        {
            testMass
            (
                mesh.boundary()[patchI].start() + fI,
                phi.boundaryFieldRef()[patchI][fI],
                adjMass.boundaryField()[patchI][fI],
                phiEqn.boundaryField()[patchI][fI]
            );
        }
    }
    ofsFlowPhi.close();

    Info<< "Mass balance, flux: largest error = " << 100.0*maxErrorMass/maxFDMass << " %" << endl;

    Info << "\n// * * * * * * * * * *           End flow test           * * * * * * * * * * //\n" << endl;

} // Close flow test
