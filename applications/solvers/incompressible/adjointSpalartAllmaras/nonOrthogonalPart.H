// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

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
    return TransposedGrad::calc(nuTilda, q);
}

} // End namespace NonOrthogonalPart
