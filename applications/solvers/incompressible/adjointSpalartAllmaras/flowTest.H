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
        // 1/A is computed again, because it depends on phi and nuTilda
        const surfaceScalarField product
        (
            vPhi*(phi - FlowEquations::calcFlux(U, p, FlowEquations::calcRAU(phi, U, nut, nu)))
        );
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


    // Velocity in the flux equation, one component in one cell at a time. It is linear in U
    std::ofstream ofsFlowU("flowTestU.dat", std::ofstream::out);
    ofsFlowU << "cellID \t component \t adjointFlux \t FDFlux\n";
    ofsFlowU.precision(15);

    const vectorField flowInitU = U.primitiveField();
    const scalar stepU = gMax(mag(flowInitU)());
    const vectorField adjFluxU(FlowEquations::calcTransposedFluxU(vPhi, U));
    scalar maxErrorU = 0.0, maxFDU = 0.0;

    forAll(flowInitU, cI)  // Loop over all cells
    {
        for (direction cmpt = 0; cmpt < vector::nComponents; cmpt++)
        {
            if (mesh.solutionD()[cmpt] == -1) continue;  // direction that is not solved in 2D

            U[cI][cmpt] = flowInitU[cI][cmpt] + stepU;
            U.correctBoundaryConditions();
            const scalar forw = sumFlux();

            U[cI][cmpt] = flowInitU[cI][cmpt] - stepU;
            U.correctBoundaryConditions();
            const scalar back = sumFlux();

            // Set U to the initial state
            U[cI] = flowInitU[cI];
            U.correctBoundaryConditions();

            const scalar FD = (forw - back)/(2.0*stepU);
            maxErrorU = max(maxErrorU, mag(adjFluxU[cI][cmpt] - FD));
            maxFDU = max(maxFDU, mag(FD));
            ofsFlowU << cI << "\t" << label(cmpt) << "\t" << adjFluxU[cI][cmpt] << "\t" << FD << "\n";
        }
    }
    ofsFlowU.close();

    Info<< "Flux, velocity: largest error = " << 100.0*maxErrorU/maxFDU << " %" << endl;


    // nuTilda in the flux equation, one cell at a time. It changes nut and then 1/A
    std::ofstream ofsFlowNu("flowTestNuTilda.dat", std::ofstream::out);
    ofsFlowNu << "cellID \t adjointFlux \t FDFlux\n";
    ofsFlowNu.precision(15);

    const scalarField flowInitNuTilda = nuTilda.primitiveField();
    const scalarField initNut = nut.primitiveField();
    const scalar stepNu = 5e-4*gMax(flowInitNuTilda);
    const scalarField adjFluxNu(FlowEquations::calcTransposedFluxNuTilda(vPhi, U, p, rAU, nuTilda, nut, nu, cv1));
    scalarField FDFluxNu(mesh.nCells());

    auto changeNuTilda = [&](const label cI, const scalar value)
    {
        const scalar chi = value/nu.value();
        nut[cI] = value*pow3(chi)/(pow3(chi) + pow3(cv1.value()));
        nut.correctBoundaryConditions();
    };

    forAll(flowInitNuTilda, cI)  // Loop over all cells
    {
        // The effect is small, so the step must be large. Four points instead of two make up for it
        scalar FD = 0.0;
        for (label i = 1; i <= 2; i++)
        {
            changeNuTilda(cI, flowInitNuTilda[cI] + i*stepNu);
            const scalar forw = sumFlux();
            changeNuTilda(cI, flowInitNuTilda[cI] - i*stepNu);
            const scalar back = sumFlux();

            FD += (i == 1 ? 8.0 : -1.0)*(forw - back)/(12.0*stepNu);
        }

        // Set nut to the initial state
        nut[cI] = initNut[cI];
        nut.correctBoundaryConditions();

        FDFluxNu[cI] = FD;
        ofsFlowNu << cI << "\t" << adjFluxNu[cI] << "\t" << FDFluxNu[cI] << "\n";
    }
    ofsFlowNu.close();

    Info<< "Flux, nuTilda: largest error = " << 100.0*max(mag(adjFluxNu - FDFluxNu)())/max(mag(FDFluxNu)()) << " %" << endl;


    // Flux in the mass balance and in the flux equation, one face at a time
    std::ofstream ofsFlowPhi("flowTestPhi.dat", std::ofstream::out);
    ofsFlowPhi << "faceID \t adjointMass \t FDMass \t phi(equation) \t phi(foamRun) \t adjointFlux \t FDFlux\n";
    ofsFlowPhi.precision(15);

    const surfaceScalarField adjMass(FlowEquations::calcTransposedMassBalance(vp, phi));
    const scalar stepPhi = gMax(mag(phi.primitiveField())());
    scalar maxErrorMass = 0.0, maxFDMass = 0.0;
    const surfaceScalarField adjFluxPhi(FlowEquations::calcTransposedFluxPhi(vPhi, phi, U, p, rAU));
    scalar maxErrorFlux = 0.0, maxFDFlux = 0.0;

    auto testMass = [&](const label faceID, scalar& phiFace, const scalar adj, const scalar eqn, const scalar adjFluxFace)
    {
        const scalar initPhi = phiFace;
        phiFace = initPhi + stepPhi;
        const scalar forw = sum(vp*FlowEquations::calcMassBalance(phi));
        phiFace = initPhi - stepPhi;
        const scalar back = sum(vp*FlowEquations::calcMassBalance(phi));

        // 1/A is not linear in phi, so the step must be small. It contains only the flux into the cell,
        // which has a kink at phi = 0. Close to it, stay on the side that upwind uses.
        const scalar h = 1e-6*stepPhi;
        auto fluxAt = [&](const scalar change)
        {
            phiFace = initPhi + change;
            return sumFlux();
        };
        scalar FDFluxFace;
        if (mag(initPhi) > h)
        {
            FDFluxFace = (fluxAt(h) - fluxAt(-h))/(2.0*h);
        }
        else
        {
            const scalar side = initPhi >= 0 ? h : -h;
            FDFluxFace = (4.0*fluxAt(side) - 3.0*fluxAt(0.0) - fluxAt(2.0*side))/(2.0*side);
        }
        phiFace = initPhi;

        maxErrorFlux = max(maxErrorFlux, mag(adjFluxFace - FDFluxFace));
        maxFDFlux = max(maxFDFlux, mag(FDFluxFace));

        const scalar FD = (forw - back)/(2.0*stepPhi);
        maxErrorMass = max(maxErrorMass, mag(adj - FD));
        maxFDMass = max(maxFDMass, mag(FD));
        ofsFlowPhi << faceID << "\t" << adj << "\t" << FD << "\t" << eqn << "\t" << initPhi
            << "\t" << adjFluxFace << "\t" << FDFluxFace << "\n";
    };

    forAll(phi, fI)  // Loop over the internal faces
    {
        testMass(fI, phi[fI], adjMass[fI], phiEqn[fI], adjFluxPhi[fI]);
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
                phiEqn.boundaryField()[patchI][fI],
                adjFluxPhi.boundaryField()[patchI][fI]
            );
        }
    }
    ofsFlowPhi.close();

    Info<< "Mass balance, flux: largest error = " << 100.0*maxErrorMass/maxFDMass << " %" << endl;
    Info<< "Flux, flux: largest error = " << 100.0*maxErrorFlux/maxFDFlux << " %" << endl;

    Info << "\n// * * * * * * * * * *           End flow test           * * * * * * * * * * //\n" << endl;

} // Close flow test
