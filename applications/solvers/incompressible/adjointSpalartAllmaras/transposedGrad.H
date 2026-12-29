// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

// Transposed gradient
//
// Forward:    (grad x)_P = 1/V_P*sum_f Sf*x_f        with x_f linear between the two cells
// Transposed: from one vector q per cell back to one number per cell
//             (if x is a vector: from one tensor q per cell back to one vector per cell)
//
//      result_P = sum_f w_P*Sf & (q_P - q_N)
//
// The volume is not included: divide q by it before, if the forward step does.
//
// Only correct for: gradSchemes      Gauss linear;

namespace TransposedGrad
{

template<class Type>
tmp<Field<Type>> calc
(
    const VolField<Type>& x,    // only its boundary conditions are used
    const Field<typename outerProduct<vector, Type>::type>& q
)
{
    const fvMesh& mesh = x.mesh();
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const surfaceScalarField& weights = mesh.weights();
    const surfaceVectorField& Sf = mesh.Sf();

    tmp<Field<Type>> tResult(new Field<Type>(mesh.nCells(), Zero));
    Field<Type>& result = tResult.ref();
    forAll(owner, fI)  // Loop over the internal faces
    {
        const label P = owner[fI];
        const label N = neighbour[fI];

        const Type s = Sf[fI] & (q[P] - q[N]);

        result[P] += weights[fI]*s;
        result[N] += (1.0 - weights[fI])*s;
    }

    // Boundary faces: only where the boundary value of x depends on the cell (e.g. zeroGradient)
    forAll(x.boundaryField(), patchI)
    {
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();
        const Field<Type> coeffs(x.boundaryField()[patchI].valueInternalCoeffs(weights.boundaryField()[patchI]));

        forAll(faceCells, fI)
        {
            const label P = faceCells[fI];
            result[P] += cmptMultiply(coeffs[fI], Sf.boundaryField()[patchI][fI] & q[P]);
        }
    }

    return tResult;
}

} // End namespace TransposedGrad
