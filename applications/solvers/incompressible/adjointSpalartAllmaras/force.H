// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

// The force of the air on the optimization patches, in one direction e (the entry "vector")
//
//      J = e & sum_f (Sf*p_f - friction_f)
//      friction_f = nuEff_f*(|Sf|*snGrad(U) + (Sf & dev2(T(grad(U))))_f)
//
// The sum goes over the faces of the patches, Sf points out of the air into the wing. As everywhere in this
// solver, the force is divided by the density. It is the same force as in forceCoeffs of OpenFOAM:
// coefficient = J/(0.5*sqr(magUInf)*Aref).
//
// With e across the wind J is the lift, with e along the wind it is the drag.
//
// The derivatives are for the adjoint equations. The friction at a wall is also in the momentum equation, so
// they are the boundary part of (dR_U/dU)^T, (dR_U/dp)^T and (dR_U/dnuTilda)^T with e instead of adjU.

namespace Force
{

scalar calc
(
    const labelList& patchIDs,
    const vector& e,
    const volVectorField& U,
    const volScalarField& p,
    const volScalarField& nut,
    const dimensionedScalar nu
)
{
    const surfaceVectorField& Sf = U.mesh().Sf();
    const surfaceVectorField friction
    (
        fvc::interpolate(nu + nut)
       *(fvc::snGrad(U)*U.mesh().magSf() + fvc::dotInterpolate(Sf, dev2(T(fvc::grad(U)))))
    );

    scalar result = 0.0;
    forAll(patchIDs, i)
    {
        const label patchI = patchIDs[i];
        result += e & gSum(Sf.boundaryField()[patchI]*p.boundaryField()[patchI] - friction.boundaryField()[patchI]);
    }
    return result;
}


// dJ/dU, one vector per cell. Through grad(U) also the second layer of cells has a part
tmp<vectorField> calcDJdU
(
    const labelList& patchIDs,
    const vector& e,
    const volVectorField& U,
    const volScalarField& nut,
    const dimensionedScalar nu
)
{
    const fvMesh& mesh = U.mesh();
    const surfaceScalarField nuEfff(fvc::interpolate(nu + nut));

    tmp<vectorField> tResult(new vectorField(mesh.nCells(), Zero));
    tensorField B(mesh.nCells(), Zero);
    forAll(patchIDs, i)
    {
        const vectorField adj(mesh.boundary()[patchIDs[i]].size(), e);
        FlowEquations::addTransposedBoundaryFriction(tResult.ref(), B, patchIDs[i], adj, U, nuEfff);
    }
    forAll(B, cI)
    {
        B[cI] /= mesh.V()[cI];
    }
    return tResult + TransposedGrad::calc(U, B);
}


// dJ/dp, one number per cell
tmp<scalarField> calcDJdp
(
    const labelList& patchIDs,
    const vector& e,
    const volScalarField& p
)
{
    const fvMesh& mesh = p.mesh();

    tmp<scalarField> tResult(new scalarField(mesh.nCells(), 0.0));
    forAll(patchIDs, i)
    {
        const label patchI = patchIDs[i];
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();
        const scalarField coeffs(p.boundaryField()[patchI].valueInternalCoeffs(mesh.weights().boundaryField()[patchI]));

        forAll(faceCells, fI)
        {
            tResult.ref()[faceCells[fI]] += coeffs[fI]*(mesh.Sf().boundaryField()[patchI][fI] & e);
        }
    }
    return tResult;
}


// dJ/dnuTilda, one number per cell: nuTilda -> nut at the wall -> friction. Zero, if nut is fixed at the wall
tmp<scalarField> calcDJdNuTilda
(
    const labelList& patchIDs,
    const vector& e,
    const volVectorField& U,
    const volScalarField& nuTilda,
    const volScalarField& nut,      // only its boundary conditions are used
    const dimensionedScalar nu,
    const dimensionedScalar cv1
)
{
    const fvMesh& mesh = U.mesh();
    const surfaceVectorField friction
    (
        fvc::snGrad(U)*mesh.magSf() + fvc::dotInterpolate(mesh.Sf(), dev2(T(fvc::grad(U))))
    );

    tmp<scalarField> tResult(new scalarField(mesh.nCells(), 0.0));
    scalarField& result = tResult.ref();
    forAll(patchIDs, i)
    {
        const label patchI = patchIDs[i];
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();
        const scalarField coeffs(nut.boundaryField()[patchI].valueInternalCoeffs(mesh.weights().boundaryField()[patchI]));

        forAll(faceCells, fI)
        {
            result[faceCells[fI]] -= coeffs[fI]*(friction.boundaryField()[patchI][fI] & e);
        }
    }
    result *= NavierStokes::calcDNuTdNuTilda(nuTilda, nu, cv1)().primitiveField();

    return tResult;
}

} // End namespace Force
