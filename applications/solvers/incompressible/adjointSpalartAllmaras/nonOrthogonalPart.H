// Transposed non-orthogonal part of the laplacians in T3a and T4a
//
// On a non-orthogonal mesh the Jacobi matrix is A = M - N. fvm::laplacian only stores M, the
// coefficients of the direct neighbours. It adds the non-orthogonal part N*nuTilda to the source:
//
//      (N*nuTilda)_P = sum_f |S_f|*((1 + cb2)*nuEff_f - cb2*nuEff_P)*k_f & (grad nuTilda)_f
//
// with k_f = mesh.nonOrthCorrectionVectors() and (grad nuTilda)_f interpolated from the cells.
// The adjoint equation is (M^T - N^T)*adjnuTilda = adjSource. This function returns N^T*adjnuTilda.
// It does the steps of N*nuTilda (cell to face, gradient, flux, balance) in the opposite order.
//
// Only correct for: gradSchemes      Gauss linear;
//                   laplacianSchemes Gauss linear corrected;

namespace NonOrthogonalPart
{

tmp<scalarField> calcTransposed
(
    const fvMesh& mesh,
    const volScalarField& nuTilda,
    const volScalarField& adjnuTilda,
    const dimensionedScalar sigma,
    const dimensionedScalar nu,
    const dimensionedScalar cb2
)
{
    const volScalarField nuEff = SpalartAllmaras::nuTildaEff(nuTilda, sigma, nu);
    const surfaceScalarField nuEfff = linearInterpolate(nuEff);

    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const surfaceScalarField& weights = mesh.weights();
    const surfaceVectorField& Sf = mesh.Sf();
    const surfaceVectorField& corrVecs = mesh.nonOrthCorrectionVectors();
    const scalar cb2Value = cb2.value();

    // Balance and flux: from adjnuTilda to one vector q per cell
    vectorField q(mesh.nCells(), Zero);
    forAll(owner, fI)  // Loop over the internal faces, corrVecs is zero at the boundary
    {
        const label P = owner[fI];
        const label N = neighbour[fI];

        const scalar t =
            (1.0 + cb2Value)*nuEfff[fI]*(adjnuTilda[P] - adjnuTilda[N])     // T3a
          - cb2Value*(nuEff[P]*adjnuTilda[P] - nuEff[N]*adjnuTilda[N]);     // T4a

        const vector v = mag(Sf[fI])*t*corrVecs[fI];

        q[P] += weights[fI]*v;
        q[N] += (1.0 - weights[fI])*v;
    }
    forAll(q, cI)
    {
        q[cI] /= mesh.V()[cI];
    }

    // Gradient: from the vectors q back to the cells
    tmp<scalarField> tResult(new scalarField(mesh.nCells(), 0.0));
    scalarField& result = tResult.ref();
    forAll(owner, fI)
    {
        const label P = owner[fI];
        const label N = neighbour[fI];

        const scalar s = Sf[fI] & (q[P] - q[N]);

        result[P] += weights[fI]*s;
        result[N] += (1.0 - weights[fI])*s;
    }

    // Boundary faces: only where the boundary value of nuTilda depends on the cell (e.g. zeroGradient)
    forAll(nuTilda.boundaryField(), patchI)
    {
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();
        const scalarField coeffs(nuTilda.boundaryField()[patchI].valueInternalCoeffs(weights.boundaryField()[patchI]));

        forAll(faceCells, fI)
        {
            const label P = faceCells[fI];
            result[P] += coeffs[fI]*(Sf.boundaryField()[patchI][fI] & q[P]);
        }
    }

    return tResult;
}

} // End namespace NonOrthogonalPart
