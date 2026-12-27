// Transposed non-orthogonal part of the laplacian in T3a
//
// On a non-orthogonal mesh the Jacobi matrix is A = M - N. fvm::laplacian only stores M, the
// coefficients of the direct neighbours. It adds the non-orthogonal part N*nuTilda to the source:
//
//      (N*nuTilda)_P = sum_f |S_f|*nuEff_f*k_f & (grad nuTilda)_f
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
    const dimensionedScalar nu
)
{
    const surfaceScalarField nuEfff = linearInterpolate(SpalartAllmaras::nuTildaEff(nuTilda, sigma, nu));

    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const surfaceScalarField& weights = mesh.weights();
    const surfaceVectorField& Sf = mesh.Sf();
    const surfaceVectorField& corrVecs = mesh.nonOrthCorrectionVectors();

    // Balance and flux: from adjnuTilda to one vector q per cell
    vectorField q(mesh.nCells(), Zero);
    forAll(owner, fI)  // Loop over the internal faces, corrVecs is zero at the boundary
    {
        const label P = owner[fI];
        const label N = neighbour[fI];

        const vector v = mag(Sf[fI])*nuEfff[fI]*(adjnuTilda[P] - adjnuTilda[N])*corrVecs[fI];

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
