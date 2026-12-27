// The full adjoint: flow and turbulence together, Eq. (3.11) of the thesis with all unknowns of foamRun
//
//      (dR_U/dU)^T*adjU       +                       (dR_phi/dU)^T*adjPhi       + (dR_nuTilda/dU)^T*adjnuTilda       = 0
//      (dR_U/dp)^T*adjU       +                       (dR_phi/dp)^T*adjPhi                                            = 0
//      (dR_U/dphi)^T*adjU     + (dR_p/dphi)^T*adjp  + (dR_phi/dphi)^T*adjPhi     + (dR_nuTilda/dphi)^T*adjnuTilda     = 0
//      (dR_U/dnuTilda)^T*adjU +                       (dR_phi/dnuTilda)^T*adjPhi + (dR_nuTilda/dnuTilda)^T*adjnuTilda = -dJ/dnuTilda
//
// The left side is computed exactly, without storing the matrix (calcProduct). The equations are solved
// one after the other with simplified matrices, as in SIMPLE (calcApproximateSolution). This alone is not
// exact. GMRES combines the steps to the solution of the exact equations.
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
    const dimensionedScalar nu_, sigma_, kappa_, cb1_, cs_, cv1_, cw1_, cw2_, cw3_;

    const volScalarField rAU_;

    // Work fields, only their boundary conditions are used
    volVectorField& adjU_;
    volScalarField& adjp_;
    volScalarField& adjnuTilda_;

    // Transposed matrices for the approximate solution. The one of nuTilda is exact on orthogonal meshes
    autoPtr<fvVectorMatrix> UEqn_;
    autoPtr<fvScalarMatrix> pEqn_;
    fvScalarMatrix& nuTildaEqn_;
    scalarField rAUV_;                  // 1/A of UEqn_, without the volume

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


    // Transpose a matrix. Its source and the part of the boundary values are not used
    template<class Type>
    static void transpose(fvMatrix<Type>& matrix)
    {
        if (matrix.asymmetric())
        {
            const scalarField upper(matrix.upper());
            matrix.upper() = matrix.lower();
            matrix.lower() = upper;
        }
        forAll(matrix.boundaryCoeffs(), patchI)
        {
            matrix.boundaryCoeffs()[patchI] = pTraits<Type>::zero;
        }
    }

    // Solve matrix*x = source, roughly. x is the field of the matrix
    template<class Type>
    void solveRoughly(fvMatrix<Type>& matrix, VolField<Type>& x, const Field<Type>& source) const
    {
        dictionary controls(mesh_.solution().solverDict(x.name()));
        controls.set("tolerance", 0.0);
        controls.set("relTol", 0.01);

        x.primitiveFieldRef() = pTraits<Type>::zero;
        matrix.source() = source;
        matrix.solve(controls);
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
            FlowDerivative::calcTransposedU(2, adjnuTilda_, nuTilda_, U_, d_, nu_, kappa_, cb1_, cs_, cv1_, cw1_, cw2_, cw3_)
          + FlowDerivative::calcTransposedU(5, adjnuTilda_, nuTilda_, U_, d_, nu_, kappa_, cb1_, cs_, cv1_, cw1_, cw2_, cw3_);
    }


public:

    FullAdjoint
    (
        const surfaceScalarField& phi, volVectorField& U, const volScalarField& p,
        const volScalarField& nuTilda, const volScalarField& nut, const volScalarField& d,
        const dimensionedScalar nu, const dimensionedScalar sigma, const dimensionedScalar kappa,
        const dimensionedScalar cb1, const dimensionedScalar cs, const dimensionedScalar cv1,
        const dimensionedScalar cw1, const dimensionedScalar cw2, const dimensionedScalar cw3,
        volVectorField& adjU, volScalarField& adjp, volScalarField& adjnuTilda,
        fvScalarMatrix& nuTildaEqn
    )
    :
        mesh_(U.mesh()), phi_(phi), U_(U), p_(p), nuTilda_(nuTilda), nut_(nut), d_(d),
        nu_(nu), sigma_(sigma), kappa_(kappa), cb1_(cb1), cs_(cs), cv1_(cv1), cw1_(cw1), cw2_(cw2), cw3_(cw3),
        rAU_(FlowEquations::calcRAU(phi, U, nut, nu)),
        adjU_(adjU), adjp_(adjp), adjnuTilda_(adjnuTilda),
        nuTildaEqn_(nuTildaEqn),
        startp_(3*mesh_.nCells()),
        startPhi_(startp_ + mesh_.nCells()),
        startNuTilda_(startPhi_ + countValues(phi))
    {
        // Momentum: transport with upwind and friction between neighbours, a bit more diagonal
        const scalar relaxation = 0.9;
        UEqn_.reset
        (
            new fvVectorMatrix
            (
                fv::gaussConvectionScheme<vector>
                (
                    mesh_, phi, tmp<surfaceInterpolationScheme<vector>>(new upwind<vector>(mesh_, phi))
                ).fvmDiv(phi, adjU)
              - fvm::Sp(fvc::surfaceIntegrate(phi), adjU)
              - fvm::laplacian(nu + nut, adjU)
            )
        );
        transpose(UEqn_());
        const volScalarField A(UEqn_().A());
        UEqn_().diag() += (1.0/relaxation - 1.0)*A.primitiveField()*mesh_.V();
        const volScalarField rA("rAadj", relaxation/A);
        rAUV_ = rA.primitiveField()/mesh_.V();

        // Pressure: the same matrix as in the pressure equation of SIMPLE
        pEqn_.reset(new fvScalarMatrix(fvm::laplacian(rA, adjp)));
        transpose(pEqn_());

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


    // Solve the four equations one after the other, only roughly. b is the right side
    scalarField calcApproximateSolution(const scalarField& b)
    {
        scalarField result(b.size(), 0.0);
        scalarField rest(b);

        // 1. Turbulence. Its effect on the flow goes to the right side
        solveRoughly(nuTildaEqn_, adjnuTilda_, getCells(b, startNuTilda_));
        scalarField xNuTilda(adjnuTilda_.primitiveField());
        addU(rest, calcNuTildaU(xNuTilda), -1.0);
        addPhi(rest, FlowDerivative::calcTransposedPhi(xNuTilda, phi_, nuTilda_), -1.0);

        // 2. Velocity, without the pressure. The flux is eliminated: adjPhi = rest - ...
        const surfaceScalarField restPhi(getPhi(rest));
        solveRoughly(UEqn_(), adjU_, (getU(rest) - FlowEquations::calcTransposedFluxU(restPhi, U_))());
        vectorField xU(adjU_.primitiveField());

        // 3. Pressure
        solveRoughly
        (
            pEqn_(),
            adjp_,
            (
              - getCells(rest, startp_)
              + FlowEquations::calcTransposedFlux(restPhi, U_, p_, rAU_)
              + FlowEquations::calcTransposedPressureForce(xU, p_)
            )()
        );
        const scalarField xp(adjp_.primitiveField());

        // 4. Correct the velocity with the pressure
        const surfaceScalarField differencep(FlowEquations::calcTransposedMassBalance(xp, phi_));
        xU += rAUV_*FlowEquations::calcTransposedFluxU(differencep, U_);

        // 5. Flux, explicit
        const surfaceScalarField xPhi(restPhi - differencep - FlowEquations::calcTransposedMomentumPhi(xU, phi_, U_));

        // 6. Turbulence again, now with the flow: this is Eq. (3.15) of the thesis
        solveRoughly
        (
            nuTildaEqn_,
            adjnuTilda_,
            (
                FlowEquations::calcTransposedMomentumNuTilda(xU, U_, nuTilda_, nut_, nu_, cv1_)
              + FlowEquations::calcTransposedFluxNuTilda(xPhi, U_, p_, rAU_, nuTilda_, nut_, nu_, cv1_)
            )()
        );
        xNuTilda -= adjnuTilda_.primitiveField();

        addU(result, xU);
        addCells(result, startp_, xp);
        addPhi(result, xPhi);
        addCells(result, startNuTilda_, xNuTilda);

        return result;
    }


    // Solve the exact equations with GMRES. source is -dJ/dnuTilda
    //
    // Every step adds one approximate solution. GMRES chooses the best sum of all of them.
    // After maxVectors steps it starts again from the best solution, to limit the memory.
    void solve
    (
        const scalarField& source,
        surfaceScalarField& adjPhi,
        const label maxSteps,
        const label maxVectors,
        const scalar tolerance
    )
    {
        // Do not print the rough solutions
        const int debugScalar = SolverPerformance<scalar>::debug, debugVector = SolverPerformance<vector>::debug;
        SolverPerformance<scalar>::debug = 0;
        SolverPerformance<vector>::debug = 0;

        scalarField b(size_.size(), 0.0);
        addCells(b, startNuTilda_, source);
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

        SolverPerformance<scalar>::debug = debugScalar;
        SolverPerformance<vector>::debug = debugVector;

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
