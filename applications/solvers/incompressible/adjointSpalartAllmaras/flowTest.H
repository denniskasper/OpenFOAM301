// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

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

    Info<< "Momentum: largest rest = "
        << 100.0*max(mag(FlowEquations::calcMomentum(phi, U, p, nut, nu))())
          /max(mag(FlowEquations::calcPressureForce(p))()) << " % of the largest pressure force" << endl;

    // The momentum equation must be the same as in foamRun, also if U is not the solution
    const vectorField flowInitU = U.primitiveField();
    forAll(flowInitU, cI)
    {
        U[cI] *= 1.0 + 0.1*Foam::cos(1.1*cI);
    }
    U.correctBoundaryConditions();
    const vectorField momentumTest(FlowEquations::calcMomentum(phi, U, p, nutFoam, nu));
    const vectorField momentumFoam
    (
        ((fvm::div(phi, U) + turbulence->divDevSigma(U)) & U)().primitiveField()*mesh.V()
      + FlowEquations::calcPressureForce(p)
    );
    U.primitiveFieldRef() = flowInitU;
    U.correctBoundaryConditions();

    Info<< "Momentum: largest difference to the matrix of OpenFOAM = "
        << 100.0*max(mag(momentumTest - momentumFoam)())/max(mag(momentumFoam)()) << " %" << endl;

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
    auto sumMomentum = [&]()
    {
        return sum(vU & FlowEquations::calcMomentum(phi, U, p, nut, nu));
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


    // Velocity, one component in one cell at a time. The flux equation is linear in U
    std::ofstream ofsFlowU("flowTestU.dat", std::ofstream::out);
    ofsFlowU << "cellID \t component \t adjointFlux \t FDFlux \t adjointMomentum \t FDMomentum"
        << " \t momentum \t momentum(OpenFOAM)\n";
    ofsFlowU.precision(15);

    const scalar stepU = gMax(mag(flowInitU)());
    const vectorField adjFluxU(FlowEquations::calcTransposedFluxU(vPhi, U));
    const vectorField adjMomentumU(FlowEquations::calcTransposedMomentumU(vU, phi, U, nut, nu));
    scalar maxErrorU = 0.0, maxFDU = 0.0, maxErrorMomentumU = 0.0, maxFDMomentumU = 0.0;
    const scalar maxAdjMomentumU = max(mag(adjMomentumU)());
    label kinks = 0;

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

            // Momentum: linearUpwindV has a limiter, so the step must be small
            const scalar h = 1e-7*stepU;
            auto momentumAt = [&](const scalar change)
            {
                U[cI][cmpt] = flowInitU[cI][cmpt] + change;
                U.correctBoundaryConditions();
                return sumMomentum();
            };
            const scalar mid = momentumAt(0.0);
            const scalar forw1 = momentumAt(h), forw2 = momentumAt(2.0*h);
            const scalar back1 = momentumAt(-h), back2 = momentumAt(-2.0*h);

            // Slopes on the two sides. They are different where the limiter just switches, and then the
            // adjoint must be equal to one of them
            const scalar right = (4.0*forw1 - 3.0*mid - forw2)/(2.0*h);
            const scalar left = (3.0*mid - 4.0*back1 + back2)/(2.0*h);
            scalar FDMomentum = (forw1 - back1)/(2.0*h);
            if (mag(right - left) > 1e-6*maxAdjMomentumU)
            {
                kinks++;
                FDMomentum = mag(right - adjMomentumU[cI][cmpt]) < mag(left - adjMomentumU[cI][cmpt]) ? right : left;
            }

            // Set U to the initial state
            U[cI] = flowInitU[cI];
            U.correctBoundaryConditions();

            const scalar FD = (forw - back)/(2.0*stepU);
            maxErrorU = max(maxErrorU, mag(adjFluxU[cI][cmpt] - FD));
            maxFDU = max(maxFDU, mag(FD));

            maxErrorMomentumU = max(maxErrorMomentumU, mag(adjMomentumU[cI][cmpt] - FDMomentum));
            maxFDMomentumU = max(maxFDMomentumU, mag(FDMomentum));

            ofsFlowU
                << cI << "\t" << label(cmpt) << "\t" << adjFluxU[cI][cmpt] << "\t" << FD
                << "\t" << adjMomentumU[cI][cmpt] << "\t" << FDMomentum
                << "\t" << momentumTest[cI][cmpt] << "\t" << momentumFoam[cI][cmpt] << "\n";
        }
    }
    ofsFlowU.close();

    Info<< "Flux, velocity: largest error = " << 100.0*maxErrorU/maxFDU << " %" << endl;
    Info<< "Momentum, velocity: largest error = " << 100.0*maxErrorMomentumU/maxFDMomentumU << " %, "
        << kinks << " values where the limiter switches" << endl;


    // nuTilda in the flux and in the momentum equation, one cell at a time. It changes nut, and then
    // 1/A and the friction
    std::ofstream ofsFlowNu("flowTestNuTilda.dat", std::ofstream::out);
    ofsFlowNu << "cellID \t adjointFlux \t FDFlux \t adjointMomentum \t FDMomentum\n";
    ofsFlowNu.precision(15);

    const scalarField flowInitNuTilda = nuTilda.primitiveField();
    const scalarField initNut = nut.primitiveField();
    const scalar stepNu = 5e-4*gMax(flowInitNuTilda);
    const scalarField adjFluxNu(FlowEquations::calcTransposedFluxNuTilda(vPhi, U, p, rAU, nuTilda, nut, nu, cv1));
    const scalarField adjMomentumNu(FlowEquations::calcTransposedMomentumNuTilda(vU, U, nuTilda, nut, nu, cv1));
    scalarField FDFluxNu(mesh.nCells()), FDMomentumNu(mesh.nCells());

    auto changeNuTilda = [&](const label cI, const scalar value)
    {
        const scalar chi = value/nu.value();
        nut[cI] = value*pow3(chi)/(pow3(chi) + pow3(cv1.value()));
        nut.correctBoundaryConditions();
    };

    forAll(flowInitNuTilda, cI)  // Loop over all cells
    {
        // The effect is small, so the step must be large. Four points instead of two make up for it
        scalar FD = 0.0, FDMomentum = 0.0;
        for (label i = 1; i <= 2; i++)
        {
            changeNuTilda(cI, flowInitNuTilda[cI] + i*stepNu);
            const scalar forw = sumFlux(), forwMomentum = sumMomentum();
            changeNuTilda(cI, flowInitNuTilda[cI] - i*stepNu);
            const scalar back = sumFlux(), backMomentum = sumMomentum();

            const scalar factor = (i == 1 ? 8.0 : -1.0)/(12.0*stepNu);
            FD += factor*(forw - back);
            FDMomentum += factor*(forwMomentum - backMomentum);
        }

        // Set nut to the initial state
        nut[cI] = initNut[cI];
        nut.correctBoundaryConditions();

        FDFluxNu[cI] = FD;
        FDMomentumNu[cI] = FDMomentum;
        ofsFlowNu
            << cI << "\t" << adjFluxNu[cI] << "\t" << FDFluxNu[cI]
            << "\t" << adjMomentumNu[cI] << "\t" << FDMomentumNu[cI] << "\n";
    }
    ofsFlowNu.close();

    Info<< "Flux, nuTilda: largest error = " << 100.0*max(mag(adjFluxNu - FDFluxNu)())/max(mag(FDFluxNu)()) << " %" << endl;
    Info<< "Momentum, nuTilda: largest error = "
        << 100.0*max(mag(adjMomentumNu - FDMomentumNu)())/max(mag(FDMomentumNu)()) << " %" << endl;


    // Flux in the mass balance and in the flux equation, one face at a time
    std::ofstream ofsFlowPhi("flowTestPhi.dat", std::ofstream::out);
    ofsFlowPhi << "faceID \t adjointMass \t FDMass \t phi(equation) \t phi(foamRun) \t adjointFlux \t FDFlux"
        << " \t adjointMomentum \t FDMomentum\n";
    ofsFlowPhi.precision(15);

    const surfaceScalarField adjMass(FlowEquations::calcTransposedMassBalance(vp, phi));
    const scalar stepPhi = gMax(mag(phi.primitiveField())());
    scalar maxErrorMass = 0.0, maxFDMass = 0.0;
    const surfaceScalarField adjFluxPhi(FlowEquations::calcTransposedFluxPhi(vPhi, phi, U, p, rAU));
    const surfaceScalarField adjMomentumPhi(FlowEquations::calcTransposedMomentumPhi(vU, phi, U));
    scalar maxErrorFlux = 0.0, maxFDFlux = 0.0, maxErrorMomentum = 0.0, maxFDMomentum = 0.0;

    auto testMass = [&]
    (
        const label faceID,
        scalar& phiFace,
        const scalar adj,
        const scalar eqn,
        const scalar adjFluxFace,
        const scalar adjMomentumFace
    )
    {
        const scalar initPhi = phiFace;
        phiFace = initPhi + stepPhi;
        const scalar forw = sum(vp*FlowEquations::calcMassBalance(phi));
        phiFace = initPhi - stepPhi;
        const scalar back = sum(vp*FlowEquations::calcMassBalance(phi));

        // 1/A and upwind have a kink at phi = 0. Close to it, stay on the side that the solver uses
        const scalar h = 1e-6*stepPhi;
        auto derivative = [&](const std::function<scalar()>& sumEqn)
        {
            auto at = [&](const scalar change)
            {
                phiFace = initPhi + change;
                return sumEqn();
            };
            scalar result;
            if (mag(initPhi) > h)
            {
                result = (at(h) - at(-h))/(2.0*h);
            }
            else
            {
                const scalar side = initPhi >= 0 ? h : -h;
                result = (4.0*at(side) - 3.0*at(0.0) - at(2.0*side))/(2.0*side);
            }
            phiFace = initPhi;
            return result;
        };
        const scalar FDFluxFace = derivative(sumFlux);
        const scalar FDMomentumFace = derivative(sumMomentum);
        maxErrorMomentum = max(maxErrorMomentum, mag(adjMomentumFace - FDMomentumFace));
        maxFDMomentum = max(maxFDMomentum, mag(FDMomentumFace));

        maxErrorFlux = max(maxErrorFlux, mag(adjFluxFace - FDFluxFace));
        maxFDFlux = max(maxFDFlux, mag(FDFluxFace));

        const scalar FD = (forw - back)/(2.0*stepPhi);
        maxErrorMass = max(maxErrorMass, mag(adj - FD));
        maxFDMass = max(maxFDMass, mag(FD));
        ofsFlowPhi << faceID << "\t" << adj << "\t" << FD << "\t" << eqn << "\t" << initPhi
            << "\t" << adjFluxFace << "\t" << FDFluxFace
            << "\t" << adjMomentumFace << "\t" << FDMomentumFace << "\n";
    };

    forAll(phi, fI)  // Loop over the internal faces
    {
        testMass(fI, phi[fI], adjMass[fI], phiEqn[fI], adjFluxPhi[fI], adjMomentumPhi[fI]);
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
                adjFluxPhi.boundaryField()[patchI][fI],
                adjMomentumPhi.boundaryField()[patchI][fI]
            );
        }
    }
    ofsFlowPhi.close();

    Info<< "Mass balance, flux: largest error = " << 100.0*maxErrorMass/maxFDMass << " %" << endl;
    Info<< "Flux, flux: largest error = " << 100.0*maxErrorFlux/maxFDFlux << " %" << endl;
    Info<< "Momentum, flux: largest error = " << 100.0*maxErrorMomentum/maxFDMomentum << " %" << endl;


    // The force, see force.H, one value in one cell at a time. All patches are used here, not only the walls,
    // and nut follows nuTilda. So all boundary conditions are tested. The force is linear in U and p
    std::ofstream ofsForce("flowTestForce.dat", std::ofstream::out);
    ofsForce << "cellID \t variable(0-2: U, 3: p, 4: nuTilda) \t adjoint \t FD\n";
    ofsForce.precision(15);

    labelList allPatchIDs(mesh.boundary().size());
    forAll(allPatchIDs, patchI)
    {
        allPatchIDs[patchI] = patchI;
    }
    const vector e(0.6, 0.8, 0.0);
    const vectorField forceU(Force::calcDJdU(allPatchIDs, e, U, nut, nu));
    const scalarField forcep(Force::calcDJdp(allPatchIDs, e, p));
    const scalarField forceNu(Force::calcDJdNuTilda(allPatchIDs, e, U, nuTilda, nut, nu, cv1));
    scalarField maxErrorForce(5, 0.0), maxFDForce(5, 0.0);

    auto writeForce = [&](const label cI, const label variable, const scalar adj, const scalar FD)
    {
        maxErrorForce[variable] = max(maxErrorForce[variable], mag(adj - FD));
        maxFDForce[variable] = max(maxFDForce[variable], mag(FD));
        ofsForce << cI << "\t" << variable << "\t" << adj << "\t" << FD << "\n";
    };
    auto force = [&]()
    {
        return Force::calc(allPatchIDs, e, U, p, nut, nu);
    };

    forAll(flowInitU, cI)  // Loop over all cells
    {
        for (direction cmpt = 0; cmpt < vector::nComponents; cmpt++)
        {
            if (mesh.solutionD()[cmpt] == -1) continue;  // direction that is not solved in 2D

            U[cI][cmpt] = flowInitU[cI][cmpt] + stepU;
            U.correctBoundaryConditions();
            const scalar forw = force();
            U[cI][cmpt] = flowInitU[cI][cmpt] - stepU;
            U.correctBoundaryConditions();
            writeForce(cI, cmpt, forceU[cI][cmpt], (forw - force())/(2.0*stepU));
            U[cI] = flowInitU[cI];
            U.correctBoundaryConditions();
        }

        p[cI] = initP[cI] + stepP;
        p.correctBoundaryConditions();
        const scalar forw = force();
        p[cI] = initP[cI] - stepP;
        p.correctBoundaryConditions();
        writeForce(cI, 3, forcep[cI], (forw - force())/(2.0*stepP));
        p[cI] = initP[cI];
        p.correctBoundaryConditions();

        scalar FD = 0.0;
        for (label i = 1; i <= 2; i++)
        {
            changeNuTilda(cI, flowInitNuTilda[cI] + i*stepNu);
            const scalar forwNu = force();
            changeNuTilda(cI, flowInitNuTilda[cI] - i*stepNu);
            FD += (i == 1 ? 8.0 : -1.0)/(12.0*stepNu)*(forwNu - force());
        }
        writeForce(cI, 4, forceNu[cI], FD);
        nut[cI] = initNut[cI];
        nut.correctBoundaryConditions();
    }
    ofsForce.close();

    Info<< "Force: largest error for Ux, Uy, Uz, p, nuTilda =";
    forAll(maxErrorForce, i)
    {
        Info<< " " << 100.0*maxErrorForce[i]/max(maxFDForce[i], vSmall);
    }
    Info<< " %" << endl;

    Info << "\n// * * * * * * * * * *           End flow test           * * * * * * * * * * //\n" << endl;

} // Close flow test
