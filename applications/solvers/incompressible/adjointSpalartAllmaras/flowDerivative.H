// Derivatives of the Spalart-Allmaras equation with respect to the flow, transposed, times adjnuTilda
//
// The adjoint equation of the flow needs them on its right-hand side:
//
//      adjSourceU   = -(dR/dU)^T*adjnuTilda       one vector per cell
//      adjSourcePhi = -(dR/dphi)^T*adjnuTilda     one value per face
//
// The velocity is only in T2 and T5, because both use Omega = sqrt(2)*|skew(grad(U))|.
// The flux is only in T1.
//
// Only correct for: gradSchemes      Gauss linear;
// and for schemes div(phi,nuTilda) without a limiter, e.g. linear or upwind

namespace FlowDerivative
{

// Derivative of the term T2 or T5 with respect to Omega, in each cell
tmp<volScalarField> calcDTdOmega
(
    const label term,
    const volScalarField& nuTilda,
    const volVectorField& U,
    const volScalarField& d,
    const dimensionedScalar nu,
    const dimensionedScalar kappa,
    const dimensionedScalar cb1,
    const dimensionedScalar cs,
    const dimensionedScalar cv1,
    const dimensionedScalar cw1,
    const dimensionedScalar cw2,
    const dimensionedScalar cw3
)
{
    const volScalarField chi = SpalartAllmaras::chi(nuTilda, nu);
    const volScalarField fv1 = SpalartAllmaras::fv1(chi, cv1);
    const volScalarField fv2 = SpalartAllmaras::fv2(chi, fv1);
    const volScalarField StildaFree = SpalartAllmaras::isStildaFree(fv2, nuTilda, U, d, kappa, cs);

    // Stilda = Omega + fv2*nuTilda/sqr(kappa*d), or cs*Omega where it is limited
    const volScalarField pStildapOmega = StildaFree + (1.0 - StildaFree)*cs;

    if (term == 2)
    {
        return - cb1*nuTilda*pStildapOmega;
    }

    // T5: Omega -> Stilda -> r -> g -> fw
    const volScalarField Stilda = SpalartAllmaras::Stilda(chi, fv1, nuTilda, U, d, kappa, cs);

    const volScalarField r
    (
        min
        (
            nuTilda
           /(
               max
               (
                   Stilda,
                   dimensionedScalar("SMALL", Stilda.dimensions(), small)
               )
              *sqr(kappa*d)
            ),
            scalar(10.0)
        )
    );
    const volScalarField g = r + cw2*(pow6(r) - r);

    return cw1*sqr(nuTilda/d)*SpalartAllmaras::pFwpG(g, cw3)*SpalartAllmaras::pGpR(r, cw2)
          *SpalartAllmaras::isRFree(r)*SpalartAllmaras::pRpStilda(nuTilda, d, Stilda, kappa)*pStildapOmega;
}


// (dT/dU)^T*adjnuTilda for the term T2 or T5
//
// Forward:    dU -> values at the faces -> gradient -> Omega -> T
// Transposed: the same steps in the opposite order
tmp<vectorField> calcTransposedU
(
    const label term,
    const volScalarField& adjnuTilda,
    const volScalarField& nuTilda,
    const volVectorField& U,
    const volScalarField& d,
    const dimensionedScalar nu,
    const dimensionedScalar kappa,
    const dimensionedScalar cb1,
    const dimensionedScalar cs,
    const dimensionedScalar cv1,
    const dimensionedScalar cw1,
    const dimensionedScalar cw2,
    const dimensionedScalar cw3
)
{
    const fvMesh& mesh = U.mesh();
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const surfaceScalarField& weights = mesh.weights();
    const surfaceVectorField& Sf = mesh.Sf();

    const volScalarField DTdOmega(calcDTdOmega(term, nuTilda, U, d, nu, kappa, cb1, cs, cv1, cw1, cw2, cw3));
    const volTensorField W(skew(fvc::grad(U)));

    // Omega: from adjnuTilda to one tensor B per cell, dOmega = sqrt(2)*W/|W| && grad(dU)
    // The volume of the cell cancels: the term is multiplied with it, the gradient is divided by it
    tensorField B(mesh.nCells(), Zero);
    forAll(B, cI)
    {
        const scalar magW = mag(W[cI]);
        if (magW > vSmall)  // Omega = 0 has no derivative
        {
            B[cI] = Foam::sqrt(2.0)*adjnuTilda[cI]*DTdOmega[cI]*W[cI]/magW;
        }
    }

    // Gradient and values at the faces: from the tensors B back to the cells
    tmp<vectorField> tResult(new vectorField(mesh.nCells(), Zero));
    vectorField& result = tResult.ref();
    forAll(owner, fI)  // Loop over the internal faces
    {
        const label P = owner[fI];
        const label N = neighbour[fI];

        const vector s = Sf[fI] & (B[P] - B[N]);

        result[P] += weights[fI]*s;
        result[N] += (1.0 - weights[fI])*s;
    }

    // Boundary faces: only where the boundary value of U depends on the cell (e.g. zeroGradient)
    forAll(U.boundaryField(), patchI)
    {
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();
        const vectorField coeffs(U.boundaryField()[patchI].valueInternalCoeffs(weights.boundaryField()[patchI]));

        forAll(faceCells, fI)
        {
            const label P = faceCells[fI];
            result[P] += cmptMultiply(coeffs[fI], Sf.boundaryField()[patchI][fI] & B[P]);
        }
    }

    return tResult;
}


// (dT1/dphi)^T*adjnuTilda
//
// The flux through a face takes nuTilda_f out of the owner P and brings it to the neighbour N.
// With a bounded scheme nuTilda*div(phi) is subtracted:
//
//      dT1_P/dphi = nuTilda_f - nuTilda_P      dT1_N/dphi = -(nuTilda_f - nuTilda_N)
tmp<surfaceScalarField> calcTransposedPhi
(
    const volScalarField& adjnuTilda,
    const surfaceScalarField& phi,
    const volScalarField& nuTilda
)
{
    const fvMesh& mesh = nuTilda.mesh();
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();

    // The same scheme as in T1
    const tmp<fv::convectionScheme<scalar>> scheme
    (
        fv::convectionScheme<scalar>::New
        (
            mesh,
            phi,
            mesh.schemes().div("div(" + phi.name() + ',' + nuTilda.name() + ')')
        )
    );
    const surfaceScalarField nuTildaf(scheme().interpolate(phi, nuTilda));
    const scalar bounded = isA<fv::boundedConvectionScheme<scalar>>(scheme()) ? 1.0 : 0.0;

    tmp<surfaceScalarField> tResult
    (
        surfaceScalarField::New("adjPhi", mesh, dimensionedScalar(dimless, 0.0))
    );
    surfaceScalarField& result = tResult.ref();

    forAll(owner, fI)  // Loop over the internal faces
    {
        const label P = owner[fI];
        const label N = neighbour[fI];

        result[fI] = adjnuTilda[P]*(nuTildaf[fI] - bounded*nuTilda[P])
                   - adjnuTilda[N]*(nuTildaf[fI] - bounded*nuTilda[N]);
    }
    forAll(result.boundaryField(), patchI)  // The boundary faces only have an owner
    {
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();

        forAll(faceCells, fI)
        {
            const label P = faceCells[fI];
            result.boundaryFieldRef()[patchI][fI] =
                adjnuTilda[P]*(nuTildaf.boundaryField()[patchI][fI] - bounded*nuTilda[P]);
        }
    }

    return tResult;
}

} // End namespace FlowDerivative
