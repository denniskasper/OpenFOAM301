// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

// The full adjoint: flow and turbulence together, Eq. (3.11) of the thesis with all unknowns of foamRun
//
//      (dR_U/dU)^T*adjU       +                       (dR_phi/dU)^T*adjPhi       + (dR_nuTilda/dU)^T*adjnuTilda       = -dJ/dU
//      (dR_U/dp)^T*adjU       +                       (dR_phi/dp)^T*adjPhi                                            = -dJ/dp
//      (dR_U/dphi)^T*adjU     + (dR_p/dphi)^T*adjp  + (dR_phi/dphi)^T*adjPhi     + (dR_nuTilda/dphi)^T*adjnuTilda     = 0
//      (dR_U/dnuTilda)^T*adjU +                       (dR_phi/dnuTilda)^T*adjPhi + (dR_nuTilda/dnuTilda)^T*adjnuTilda = -dJ/dnuTilda
//
// The left side is computed exactly, without storing the matrix (calcProduct). A simplified matrix, where a
// cell only knows its direct neighbours, gives an approximate solution (calcApproximateSolution). This alone
// is not exact. GMRES combines many of them to the solution of the exact equations.
//
// All unknowns are stored in one long list: adjU, adjp, adjPhi (internal, then boundary faces), adjnuTilda.

class FullAdjoint
{
    const fvMesh& mesh_;
    const surfaceScalarField& phi_;
    volVectorField& U_;
    const volScalarField& p_;
    const volScalarField& nuTilda_;
    const volScalarField& nut_;
    const volScalarField& d_;
    const Transition& transition_;
    const dimensionedScalar nu_, sigma_, kappa_, cs_, cv1_, cw1_, cw2_, cw3_;

    const volScalarField rAU_;

    volVectorField& adjU_;
    volScalarField& adjp_;
    volScalarField& adjnuTilda_;

    // Transposed matrix of nuTilda, exact on orthogonal meshes
    fvScalarMatrix& nuTildaEqn_;

    // Simplified matrix of adjU, adjp and adjnuTilda, transposed
    CoupledMatrix matrix_;

    // Start of adjp, adjPhi and adjnuTilda in the list
    const label startp_, startPhi_, startNuTilda_;

    // Typical size of U, p, phi and nuTilda, one number for each entry of the list
    scalarField size_;


    // Number of values of a face field. Empty patches have faces, but no values
    static label countValues(const surfaceScalarField& phi)
    {
        label n = phi.primitiveField().size();
        forAll(phi.boundaryField(), patchI)
        {
            n += phi.boundaryField()[patchI].size();
        }
        return n;
    }

    // Copy between the list and the fields

        vectorField getU(const scalarField& x) const
        {
            vectorField result(mesh_.nCells());
            forAll(result, cI)
            {
                result[cI] = vector(x[3*cI], x[3*cI + 1], x[3*cI + 2]);
            }
            return result;
        }

        scalarField getCells(const scalarField& x, const label start) const
        {
            return scalarField(SubField<scalar>(x, mesh_.nCells(), start));
        }

        tmp<surfaceScalarField> getPhi(const scalarField& x) const
        {
            tmp<surfaceScalarField> tResult(surfaceScalarField::New("adjPhi", mesh_, dimensionedScalar(dimless, 0.0)));
            surfaceScalarField& result = tResult.ref();
            label i = startPhi_;
            forAll(result, fI)
            {
                result[fI] = x[i++];
            }
            forAll(result.boundaryField(), patchI)
            {
                forAll(result.boundaryField()[patchI], fI)
                {
                    result.boundaryFieldRef()[patchI][fI] = x[i++];
                }
            }
            return tResult;
        }

        void addU(scalarField& x, const vectorField& add, const scalar factor = 1.0) const
        {
            forAll(add, cI)
            {
                for (direction cmpt = 0; cmpt < vector::nComponents; cmpt++)
                {
                    x[3*cI + cmpt] += factor*add[cI][cmpt];
                }
            }
        }

        void addCells(scalarField& x, const label start, const scalarField& add, const scalar factor = 1.0) const
        {
            forAll(add, cI)
            {
                x[start + cI] += factor*add[cI];
            }
        }

        void addPhi(scalarField& x, const surfaceScalarField& add, const scalar factor = 1.0) const
        {
            label i = startPhi_;
            forAll(add, fI)
            {
                x[i++] += factor*add[fI];
            }
            forAll(add.boundaryField(), patchI)
            {
                forAll(add.boundaryField()[patchI], fI)
                {
                    x[i++] += factor*add.boundaryField()[patchI][fI];
                }
            }
        }


    // The simplified matrix
    //
    //  - the flux is eliminated:   dphi = Sf & (dU)_f - rAU_f*|Sf|*delta_f*(dp_N - dp_P)
    //  - div(phi,U) is halfway between upwind and linear. With upwind alone GMRES needs more steps
    //  - without the corrections for tilted cells, dev2(T(grad(U))) and the change of rAU

        typedef CoupledMatrix::Block Block;
        typedef CoupledMatrix::Values Values;

        // Names of the places in a block
        static const label P_ = 3, NUTILDA_ = 4;

        static Values collect(const vector& U, const scalar p, const scalar nuTilda)
        {
            Values result;
            result[0] = U.x();
            result[1] = U.y();
            result[2] = U.z();
            result[P_] = p;
            result[NUTILDA_] = nuTilda;
            return result;
        }

        // Add a derivative dR_equation/dunknown. The matrix is transposed: the row is the unknown
        static void add(Block& block, const label equation, const label unknown, const scalar derivative)
        {
            block[CoupledMatrix::size*unknown + equation] += derivative;
        }

        // The same for all equations and unknowns: dR/dphi*dphi/dx
        static void addThroughFlux(Block& block, const Values& dRdphi, const Values& dphidx)
        {
            for (label i = 0; i < CoupledMatrix::size; i++)
            {
                for (label j = 0; j < CoupledMatrix::size; j++)
                {
                    add(block, i, j, dRdphi[i]*dphidx[j]);
                }
            }
        }

        // How much of div(phi,x) is bounded: 1 or 0
        template<class Type>
        scalar bounded(const VolField<Type>& x) const
        {
            const word name("div(" + phi_.name() + ',' + x.name() + ')');
            const tmp<fv::convectionScheme<Type>> scheme
            (
                fv::convectionScheme<Type>::New(mesh_, phi_, mesh_.schemes().div(name))
            );
            return isA<fv::boundedConvectionScheme<Type>>(scheme()) ? 1.0 : 0.0;
        }

        void calcMatrix()
        {
            const surfaceScalarField& weights = mesh_.weights();
            const surfaceVectorField& Sf = mesh_.Sf();
            const surfaceScalarField areaDelta(mesh_.magSf()*mesh_.nonOrthDeltaCoeffs());
            const surfaceScalarField nuEfff(fvc::interpolate(nu_ + nut_));
            const surfaceScalarField rAUf(fvc::interpolate(rAU_));
            const surfaceVectorField friction
            (
                fvc::snGrad(U_)*mesh_.magSf() + fvc::dotInterpolate(Sf, dev2(T(fvc::grad(U_))))
            );
            const scalarField dnut(NavierStokes::calcDNuTdNuTilda(nuTilda_, nu_, cv1_)().primitiveField());
            const tensorField dRdgradU
            (
                FlowDerivative::calcDTdGradU(2, nuTilda_, U_, d_, nu_, kappa_, transition_, cs_, cv1_, cw1_, cw2_, cw3_)
              + FlowDerivative::calcDTdGradU(5, nuTilda_, U_, d_, nu_, kappa_, transition_, cs_, cv1_, cw1_, cw2_, cw3_)
            );
            const scalar boundedU = bounded(U_), boundedNuTilda = bounded(nuTilda_);
            const scalar linearPart = 0.5;

            forAll(mesh_.owner(), fI)  // Loop over the internal faces
            {
                const label P = mesh_.owner()[fI];
                const label N = mesh_.neighbour()[fI];
                const scalar w = weights[fI];

                // PN: what the cell N changes in the equations of the cell P. Transposed, this is row N
                Block& PP = matrix_(P, P);
                Block& PN = matrix_(N, P);
                Block& NP = matrix_(P, N);
                Block& NN = matrix_(N, N);

                // Transport and friction. U_f = wf*U_P + (1 - wf)*U_N
                const scalar wf = linearPart*w + (1.0 - linearPart)*pos0(phi_[fI]);
                const scalar g = nuEfff[fI]*areaDelta[fI];
                const vector sP = Sf[fI] & dRdgradU[P];
                const vector sN = Sf[fI] & dRdgradU[N];

                for (direction i = 0; i < vector::nComponents; i++)
                {
                    add(PP, i, i, phi_[fI]*(wf - boundedU) + g);
                    add(PN, i, i, phi_[fI]*(1.0 - wf) - g);
                    add(NP, i, i, -phi_[fI]*wf - g);
                    add(NN, i, i, -phi_[fI]*(1.0 - wf - boundedU) + g);

                    // Pressure force
                    add(PP, i, P_, w*Sf[fI][i]);
                    add(PN, i, P_, (1.0 - w)*Sf[fI][i]);
                    add(NP, i, P_, -w*Sf[fI][i]);
                    add(NN, i, P_, -(1.0 - w)*Sf[fI][i]);

                    // nuTilda in the friction
                    add(PP, i, NUTILDA_, -friction[fI][i]*w*dnut[P]);
                    add(PN, i, NUTILDA_, -friction[fI][i]*(1.0 - w)*dnut[N]);
                    add(NP, i, NUTILDA_, friction[fI][i]*w*dnut[P]);
                    add(NN, i, NUTILDA_, friction[fI][i]*(1.0 - w)*dnut[N]);

                    // Omega in the equation of nuTilda
                    add(PP, NUTILDA_, i, w*sP[i]);
                    add(PN, NUTILDA_, i, (1.0 - w)*sP[i]);
                    add(NP, NUTILDA_, i, -w*sN[i]);
                    add(NN, NUTILDA_, i, -(1.0 - w)*sN[i]);
                }

                // The flux in the momentum equation, the mass balance and the equation of nuTilda
                const label C = phi_[fI] >= 0 ? P : N;
                const Values dRPdphi(collect(U_[C] - boundedU*U_[P], 1.0, nuTilda_[C] - boundedNuTilda*nuTilda_[P]));
                const Values dRNdphi(collect(boundedU*U_[N] - U_[C], -1.0, boundedNuTilda*nuTilda_[N] - nuTilda_[C]));
                const Values dphidP(collect(w*Sf[fI], rAUf[fI]*areaDelta[fI], 0.0));
                const Values dphidN(collect((1.0 - w)*Sf[fI], -rAUf[fI]*areaDelta[fI], 0.0));

                addThroughFlux(PP, dRPdphi, dphidP);
                addThroughFlux(PN, dRPdphi, dphidN);
                addThroughFlux(NP, dRNdphi, dphidP);
                addThroughFlux(NN, dRNdphi, dphidN);

                // nuTilda. This matrix is transposed already: upper is the place (P, N)
                add(NP, NUTILDA_, NUTILDA_, nuTildaEqn_.upper()[fI]);
                add(PN, NUTILDA_, NUTILDA_, nuTildaEqn_.lower()[fI]);
            }

            forAll(mesh_.boundary(), patchI)
            {
                const labelUList& faceCells = mesh_.boundary()[patchI].faceCells();
                const fvPatchVectorField& Ub = U_.boundaryField()[patchI];
                const fvPatchScalarField& pb = p_.boundaryField()[patchI];
                const fvPatchScalarField& nuTildab = nuTilda_.boundaryField()[patchI];
                const scalarField& wb = weights.boundaryField()[patchI];
                const vectorField coeffsU(Ub.valueInternalCoeffs(wb));
                const vectorField coeffsGradU(Ub.gradientInternalCoeffs());
                const scalarField coeffsp(pb.valueInternalCoeffs(wb));
                const scalarField coeffsGradp(pb.gradientInternalCoeffs());
                const scalarField coeffsNut(nut_.boundaryField()[patchI].valueInternalCoeffs(wb));

                forAll(faceCells, fI)
                {
                    const label P = faceCells[fI];
                    const vector& S = Sf.boundaryField()[patchI][fI];
                    const scalar magS = mesh_.magSf().boundaryField()[patchI][fI];
                    const scalar phib = phi_.boundaryField()[patchI][fI];
                    const vector sP = S & dRdgradU[P];
                    Block& PP = matrix_(P, P);

                    for (direction i = 0; i < vector::nComponents; i++)
                    {
                        add(PP, i, i, phib*(coeffsU[fI][i] - boundedU));
                        add(PP, i, i, -nuEfff.boundaryField()[patchI][fI]*magS*coeffsGradU[fI][i]);
                        add(PP, i, P_, coeffsp[fI]*S[i]);
                        add(PP, i, NUTILDA_, -coeffsNut[fI]*friction.boundaryField()[patchI][fI][i]*dnut[P]);
                        add(PP, NUTILDA_, i, coeffsU[fI][i]*sP[i]);
                    }
                    addThroughFlux
                    (
                        PP,
                        collect(Ub[fI] - boundedU*U_[P], 1.0, nuTildab[fI] - boundedNuTilda*nuTilda_[P]),
                        collect
                        (
                            Ub.assignable() ? S : vector(Zero),
                            -rAUf.boundaryField()[patchI][fI]*magS*coeffsGradp[fI],
                            0.0
                        )
                    );
                    add(PP, NUTILDA_, NUTILDA_, nuTildaEqn_.internalCoeffs()[patchI][fI]);
                }
            }

            forAll(nuTildaEqn_.diag(), cI)
            {
                add(matrix_(cI, cI), NUTILDA_, NUTILDA_, nuTildaEqn_.diag()[cI]);
            }
        }

    // (dR_nuTilda/dnuTilda)^T*x
    scalarField calcProductNuTilda(const scalarField& x)
    {
        fvScalarMatrix& matrix = nuTildaEqn_;
        scalarField result(matrix.diag()*x);

        forAll(mesh_.owner(), fI)
        {
            const label P = mesh_.owner()[fI];
            const label N = mesh_.neighbour()[fI];
            result[P] += matrix.upper()[fI]*x[N];
            result[N] += matrix.lower()[fI]*x[P];
        }
        forAll(matrix.internalCoeffs(), patchI)
        {
            const labelUList& faceCells = mesh_.boundary()[patchI].faceCells();
            forAll(faceCells, fI)
            {
                result[faceCells[fI]] += matrix.internalCoeffs()[patchI][fI]*x[faceCells[fI]];
            }
        }

        adjnuTilda_.primitiveFieldRef() = x;
        return result - NonOrthogonalPart::calcTransposed(mesh_, nuTilda_, adjnuTilda_, sigma_, nu_);
    }

    // (dR_nuTilda/dU)^T*x
    vectorField calcNuTildaU(const scalarField& x)
    {
        adjnuTilda_.primitiveFieldRef() = x;
        return
            FlowDerivative::calcTransposedU(2, adjnuTilda_, nuTilda_, U_, d_, nu_, kappa_, transition_, cs_, cv1_, cw1_, cw2_, cw3_)
          + FlowDerivative::calcTransposedU(5, adjnuTilda_, nuTilda_, U_, d_, nu_, kappa_, transition_, cs_, cv1_, cw1_, cw2_, cw3_);
    }


public:

    FullAdjoint
    (
        const surfaceScalarField& phi, volVectorField& U, const volScalarField& p,
        const volScalarField& nuTilda, const volScalarField& nut, const volScalarField& d,
        const dimensionedScalar nu, const dimensionedScalar sigma, const dimensionedScalar kappa,
        const Transition& transition, const dimensionedScalar cs, const dimensionedScalar cv1,
        const dimensionedScalar cw1, const dimensionedScalar cw2, const dimensionedScalar cw3,
        volVectorField& adjU, volScalarField& adjp, volScalarField& adjnuTilda,
        fvScalarMatrix& nuTildaEqn, const label fill
    )
    :
        mesh_(U.mesh()), phi_(phi), U_(U), p_(p), nuTilda_(nuTilda), nut_(nut), d_(d), transition_(transition),
        nu_(nu), sigma_(sigma), kappa_(kappa), cs_(cs), cv1_(cv1), cw1_(cw1), cw2_(cw2), cw3_(cw3),
        rAU_(FlowEquations::calcRAU(phi, U, nut, nu)),
        adjU_(adjU), adjp_(adjp), adjnuTilda_(adjnuTilda),
        nuTildaEqn_(nuTildaEqn),
        matrix_(mesh_, fill),
        startp_(3*mesh_.nCells()),
        startPhi_(startp_ + mesh_.nCells()),
        startNuTilda_(startPhi_ + countValues(phi))
    {
        calcMatrix();
        matrix_.split();
        Info<< "Full adjoint, simplified matrix: " << matrix_.blocksPerCell() << " blocks per cell" << endl;

        // Typical sizes
        size_.setSize(startNuTilda_ + mesh_.nCells());
        const scalar sizeU = gMax(mag(U.primitiveField())()), sizep = gMax(mag(p.primitiveField())());
        const scalar sizePhi = gMax(mag(phi.primitiveField())()), sizeNuTilda = gMax(nuTilda.primitiveField());
        forAll(size_, i)
        {
            size_[i] = i < startp_ ? sizeU : i < startPhi_ ? sizep : i < startNuTilda_ ? sizePhi : sizeNuTilda;
        }
    }


    // Left side of the four equations, exact
    scalarField calcProduct(const scalarField& x)
    {
        const vectorField xU(getU(x));
        const scalarField xp(getCells(x, startp_)), xNuTilda(getCells(x, startNuTilda_));
        const surfaceScalarField xPhi(getPhi(x));

        scalarField result(x.size(), 0.0);

        // Equation for the velocity
        addU(result, FlowEquations::calcTransposedMomentumU(xU, phi_, U_, nut_, nu_));
        addU(result, FlowEquations::calcTransposedFluxU(xPhi, U_));
        addU(result, calcNuTildaU(xNuTilda));

        // Equation for the pressure
        addCells(result, startp_, FlowEquations::calcTransposedPressureForce(xU, p_));
        addCells(result, startp_, FlowEquations::calcTransposedFlux(xPhi, U_, p_, rAU_));

        // Equation for the flux
        addPhi(result, FlowEquations::calcTransposedMomentumPhi(xU, phi_, U_));
        addPhi(result, FlowEquations::calcTransposedMassBalance(xp, phi_));
        addPhi(result, FlowEquations::calcTransposedFluxPhi(xPhi, phi_, U_, p_, rAU_));
        addPhi(result, FlowDerivative::calcTransposedPhi(xNuTilda, phi_, nuTilda_));

        // Equation for nuTilda
        addCells(result, startNuTilda_, FlowEquations::calcTransposedMomentumNuTilda(xU, U_, nuTilda_, nut_, nu_, cv1_));
        addCells(result, startNuTilda_, FlowEquations::calcTransposedFluxNuTilda(xPhi, U_, p_, rAU_, nuTilda_, nut_, nu_, cv1_));
        addCells(result, startNuTilda_, calcProductNuTilda(xNuTilda));

        return result;
    }


    // Solve the simplified equations. b is the right side
    scalarField calcApproximateSolution(const scalarField& b) const
    {
        // The equation for the flux gives adjPhi = bPhi - ..., so bPhi goes to the other equations
        const surfaceScalarField bPhi(getPhi(b));
        const vectorField bU(getU(b) - FlowEquations::calcTransposedFluxU(bPhi, U_));
        const scalarField bp(getCells(b, startp_) - FlowEquations::calcTransposedFlux(bPhi, U_, p_, rAU_));
        const scalarField bNuTilda
        (
            getCells(b, startNuTilda_)
          - FlowEquations::calcTransposedFluxNuTilda(bPhi, U_, p_, rAU_, nuTilda_, nut_, nu_, cv1_)
        );

        List<Values> x(mesh_.nCells());
        forAll(x, cI)
        {
            x[cI] = collect(bU[cI], bp[cI], bNuTilda[cI]);
        }
        matrix_.solve(x);

        vectorField xU(x.size());
        scalarField xp(x.size()), xNuTilda(x.size());
        forAll(x, cI)
        {
            xU[cI] = vector(x[cI][0], x[cI][1], x[cI][2]);
            xp[cI] = x[cI][P_];
            xNuTilda[cI] = x[cI][NUTILDA_];
        }

        scalarField result(b.size(), 0.0);
        addU(result, xU);
        addCells(result, startp_, xp);
        addPhi(result, bPhi);
        addPhi(result, FlowEquations::calcTransposedMassBalance(xp, phi_), -1.0);
        addPhi(result, FlowEquations::calcTransposedMomentumPhi(xU, phi_, U_), -1.0);
        addPhi(result, FlowDerivative::calcTransposedPhi(xNuTilda, phi_, nuTilda_), -1.0);
        addCells(result, startNuTilda_, xNuTilda);

        return result;
    }


    // Solve the exact equations with GMRES. The sources are -dJ/dU, -dJ/dp and -dJ/dnuTilda
    //
    // Every step adds one approximate solution. GMRES chooses the best sum of all of them.
    // After maxVectors steps it starts again from the best solution, to limit the memory.
    void solve
    (
        const vectorField& sourceU,
        const scalarField& sourcep,
        const scalarField& sourceNuTilda,
        surfaceScalarField& adjPhi,
        const label maxSteps,
        const label maxVectors,
        const scalar tolerance
    )
    {
        scalarField b(size_.size(), 0.0);
        addU(b, sourceU);
        addCells(b, startp_, sourcep);
        addCells(b, startNuTilda_, sourceNuTilda);
        b *= size_;     // now all equations have the unit of J
        const scalar sizeb = Foam::sqrt(gSumSqr(b));

        scalarField x(b.size(), 0.0);
        scalarField r(b);
        scalar rest = 1.0;
        label step = 0;

        while (rest > tolerance && step < maxSteps)
        {
            PtrList<scalarField> v(maxVectors + 1), z(maxVectors);
            scalarRectangularMatrix h(maxVectors + 1, maxVectors, 0.0);
            scalarField g(maxVectors + 1, 0.0), c(maxVectors), s(maxVectors);

            g[0] = Foam::sqrt(gSumSqr(r));
            v.set(0, new scalarField(r/g[0]));

            label n = 0;
            while (n < maxVectors && step < maxSteps && mag(g[n])/sizeb > 0.5*tolerance)
            {
                z.set(n, new scalarField(calcApproximateSolution(v[n]/size_)));
                scalarField w(size_*calcProduct(z[n]));

                // Remove the parts that are already there. Twice, because of rounding
                for (label repeat = 0; repeat < 2; repeat++)
                {
                    for (label i = 0; i <= n; i++)
                    {
                        const scalar part = gSumProd(w, v[i]);
                        h(i, n) += part;
                        w -= part*v[i];
                    }
                }
                h(n + 1, n) = Foam::sqrt(gSumSqr(w));
                v.set(n + 1, new scalarField(w/h(n + 1, n)));

                // Rotations, so that h becomes a triangle
                for (label i = 0; i < n; i++)
                {
                    const scalar first = c[i]*h(i, n) + s[i]*h(i + 1, n);
                    h(i + 1, n) = -s[i]*h(i, n) + c[i]*h(i + 1, n);
                    h(i, n) = first;
                }
                const scalar length = Foam::hypot(h(n, n), h(n + 1, n));
                c[n] = h(n, n)/length;
                s[n] = h(n + 1, n)/length;
                h(n, n) = length;
                h(n + 1, n) = 0.0;
                g[n + 1] = -s[n]*g[n];
                g[n] *= c[n];

                n++;
                step++;
                if (step % 10 == 0)
                {
                    Info<< "Full adjoint, step " << step << ": rest = " << mag(g[n])/sizeb << endl;
                }
            }

            // Best sum of the approximate solutions
            scalarField y(n);
            for (label i = n - 1; i >= 0; i--)
            {
                y[i] = g[i];
                for (label j = i + 1; j < n; j++)
                {
                    y[i] -= h(i, j)*y[j];
                }
                y[i] /= h(i, i);
            }
            for (label i = 0; i < n; i++)
            {
                x += y[i]*z[i];
            }

            // What is really left over in the exact equations
            r = b - size_*calcProduct(x);
            const scalar before = rest;
            rest = Foam::sqrt(gSumSqr(r))/sizeb;
            Info<< "Full adjoint, " << step << " steps: rest in the exact equations = " << rest << endl;

            if (rest > 0.5*before)
            {
                break;
            }
        }

        if (rest > tolerance)
        {
            WarningInFunction << "The full adjoint is not converged, rest = " << rest << endl;
        }

        adjU_.primitiveFieldRef() = getU(x);
        adjU_.correctBoundaryConditions();
        adjp_.primitiveFieldRef() = getCells(x, startp_);
        adjp_.correctBoundaryConditions();
        adjPhi = getPhi(x);
        adjnuTilda_.primitiveFieldRef() = getCells(x, startNuTilda_);
        adjnuTilda_.correctBoundaryConditions();
    }


    // Sum of the adjoint variables times the equations of the flow. For the derivative with respect to
    // the mesh points, see sensitivityAnalysis.H for the part of the turbulence equation.
    static scalar calcAdjointDotFlow
    (
        const volVectorField& adjU, const volScalarField& adjp, const surfaceScalarField& adjPhi,
        const surfaceScalarField& phi, volVectorField& U, const volScalarField& p,
        const volScalarField& nut, const dimensionedScalar nu
    )
    {
        const surfaceScalarField product
        (
            adjPhi*(phi - FlowEquations::calcFlux(U, p, FlowEquations::calcRAU(phi, U, nut, nu)))
        );
        scalar result = sum(product.primitiveField())
          + sum(adjU.primitiveField() & FlowEquations::calcMomentum(phi, U, p, nut, nu))
          + sum(adjp.primitiveField()*FlowEquations::calcMassBalance(phi));
        forAll(product.boundaryField(), patchI)
        {
            result += sum(product.boundaryField()[patchI]);
        }
        return result;
    }
};
