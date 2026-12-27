// The equations of the flow, in the form that foamRun solves when it is converged
//
//      momentum        R_U   = ... + V*grad(p)                 (the other parts are not here yet)
//      mass balance    R_p   = sum_f phi_f
//      flux            R_phi = phi - calcFlux(U, p, rAU)
//
// and their derivatives, transposed, times the adjoint variables adjU, adjp and adjPhi.
// Done so far: everything with respect to the pressure, and the mass balance.
//
// Only correct for: gradSchemes      Gauss linear;
//                   snGradSchemes, laplacianSchemes      corrected (or orthogonal meshes)

namespace FlowEquations
{

// 1/A of the momentum equation. The relaxation factor of U stays in it, also in the converged solution
tmp<volScalarField> calcRAU
(
    const surfaceScalarField& phi,
    volVectorField& U,
    const volScalarField& nut,
    const dimensionedScalar nu
)
{
    const fvVectorMatrix UEqn(fvm::div(phi, U) - fvm::laplacian(nu + nut, U));

    return U.mesh().solution().equationRelaxationFactor(U.name())/UEqn.A();
}


// Force of the pressure in the momentum equation
tmp<vectorField> calcPressureForce
(
    const volScalarField& p
)
{
    return fvc::grad(p)().primitiveField()*p.mesh().V();
}


// Mass balance of each cell
tmp<scalarField> calcMassBalance
(
    const surfaceScalarField& phi
)
{
    return fvc::surfaceIntegrate(phi)().primitiveField()*phi.mesh()().V();
}


// Flux of the pressure equation: interpolated velocity, corrected with the pressure
tmp<surfaceScalarField> calcFlux
(
    const volVectorField& U,
    const volScalarField& p,
    const volScalarField& rAU
)
{
    // The boundary values are taken from the cells, or from U where it is fixed
    volVectorField HbyA
    (
        volVectorField::New
        (
            "HbyA",
            U.mesh(),
            U.dimensions(),
            extrapolatedCalculatedFvPatchVectorField::typeName
        )
    );
    HbyA.primitiveFieldRef() = U.primitiveField() + rAU.primitiveField()*fvc::grad(p)().primitiveField();
    HbyA.correctBoundaryConditions();
    constrainHbyA(HbyA, U, p);

    return fvc::flux(HbyA) - fvc::interpolate(rAU)*fvc::snGrad(p)*U.mesh().magSf();
}


// (dR_U/dp)^T*adjU
tmp<scalarField> calcTransposedPressureForce
(
    const vectorField& adjU,
    const volScalarField& p
)
{
    // The volume cancels
    return TransposedGrad::calc(p, adjU);
}


// (dR_p/dphi)^T*adjp: difference of adjp between the two cells of a face
tmp<surfaceScalarField> calcTransposedMassBalance
(
    const scalarField& adjp,
    const surfaceScalarField& phi
)
{
    const fvMesh& mesh = phi.mesh()();

    tmp<surfaceScalarField> tResult
    (
        surfaceScalarField::New("adjMassBalance", mesh, dimensionedScalar(dimless, 0.0))
    );
    surfaceScalarField& result = tResult.ref();

    forAll(mesh.owner(), fI)  // Loop over the internal faces
    {
        result[fI] = adjp[mesh.owner()[fI]] - adjp[mesh.neighbour()[fI]];
    }
    forAll(result.boundaryField(), patchI)  // The boundary faces only have an owner
    {
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();

        forAll(faceCells, fI)
        {
            result.boundaryFieldRef()[patchI][fI] = adjp[faceCells[fI]];
        }
    }

    return tResult;
}


// (dR_phi/dp)^T*adjPhi
//
// R_phi = phi - (U + rAU*grad(p))_f & Sf + rAU_f*|Sf|*snGrad(p)
// snGrad(p) = delta_f*(p_N - p_P) + k_f & (grad(p))_f      k_f = mesh.nonOrthCorrectionVectors()
tmp<scalarField> calcTransposedFlux
(
    const surfaceScalarField& adjPhi,
    const volVectorField& U,
    const volScalarField& p,
    const volScalarField& rAU
)
{
    const fvMesh& mesh = p.mesh();
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const surfaceScalarField& weights = mesh.weights();
    const surfaceVectorField& Sf = mesh.Sf();
    const surfaceVectorField& corrVecs = mesh.nonOrthCorrectionVectors();
    const surfaceScalarField rAUf(fvc::interpolate(rAU)*mesh.magSf());

    scalarField direct(mesh.nCells(), 0.0);     // through p_N - p_P
    vectorField q(mesh.nCells(), Zero);         // through grad(p)

    forAll(owner, fI)  // Loop over the internal faces
    {
        const label P = owner[fI];
        const label N = neighbour[fI];

        const scalar s = adjPhi[fI]*rAUf[fI]*mesh.nonOrthDeltaCoeffs()[fI];
        direct[P] -= s;
        direct[N] += s;

        const vector tilted = rAUf[fI]*corrVecs[fI];
        q[P] += weights[fI]*adjPhi[fI]*(tilted - rAU[P]*Sf[fI]);
        q[N] += (1.0 - weights[fI])*adjPhi[fI]*(tilted - rAU[N]*Sf[fI]);
    }
    forAll(p.boundaryField(), patchI)
    {
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();
        const scalarField coeffs(p.boundaryField()[patchI].gradientInternalCoeffs());

        forAll(faceCells, fI)
        {
            const label P = faceCells[fI];
            const scalar adj = adjPhi.boundaryField()[patchI][fI];

            // Where the pressure is fixed, e.g. at the outlet
            direct[P] += adj*rAUf.boundaryField()[patchI][fI]*coeffs[fI];

            // Where the velocity is not fixed
            if (U.boundaryField()[patchI].assignable())
            {
                q[P] -= adj*rAU[P]*Sf.boundaryField()[patchI][fI];
            }
        }
    }
    forAll(q, cI)
    {
        q[cI] /= mesh.V()[cI];
    }

    return direct + TransposedGrad::calc(p, q);
}

} // End namespace FlowEquations
