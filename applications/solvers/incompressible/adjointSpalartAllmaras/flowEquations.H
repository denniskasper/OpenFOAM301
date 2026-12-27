// The equations of the flow, in the form that foamRun solves when it is converged
//
//      momentum        R_U   = ... + V*grad(p)                 (the other parts are not here yet)
//      mass balance    R_p   = sum_f phi_f
//      flux            R_phi = phi - calcFlux(U, p, rAU)
//
// and their derivatives, transposed, times the adjoint variables adjU, adjp and adjPhi.
// Done so far: the flux equation, the mass balance and the pressure in the momentum equation.
//
// Only correct for: gradSchemes      Gauss linear;
//                   snGradSchemes, laplacianSchemes      corrected (or orthogonal meshes)
//                   div(phi,U)       Gauss upwind, linearUpwind or linearUpwindV, bounded or not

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


// (dR_phi/dU)^T*adjPhi, only through the interpolated velocity: 1/A does not contain U
tmp<vectorField> calcTransposedFluxU
(
    const surfaceScalarField& adjPhi,
    const volVectorField& U
)
{
    const fvMesh& mesh = U.mesh();
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const surfaceScalarField& weights = mesh.weights();
    const surfaceVectorField& Sf = mesh.Sf();

    tmp<vectorField> tResult(new vectorField(mesh.nCells(), Zero));
    vectorField& result = tResult.ref();

    forAll(owner, fI)  // Loop over the internal faces
    {
        result[owner[fI]] -= weights[fI]*adjPhi[fI]*Sf[fI];
        result[neighbour[fI]] -= (1.0 - weights[fI])*adjPhi[fI]*Sf[fI];
    }
    forAll(U.boundaryField(), patchI)
    {
        // Only where the velocity is not fixed, e.g. at the outlet
        if (U.boundaryField()[patchI].assignable())
        {
            const labelUList& faceCells = mesh.boundary()[patchI].faceCells();

            forAll(faceCells, fI)
            {
                result[faceCells[fI]] -= adjPhi.boundaryField()[patchI][fI]*Sf.boundaryField()[patchI][fI];
            }
        }
    }

    return tResult;
}


// (dR_phi/dA)^T*adjPhi, one number per cell. A is the coefficient of the momentum equation,
// here multiplied with the volume and before the relaxation: rAU = alpha*V/A
//
// The flux and nuTilda change A, A changes rAU, and rAU changes the pressure correction of the flux
tmp<scalarField> calcTransposedFluxA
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
    const volVectorField gradP(fvc::grad(p));
    const surfaceScalarField snGradP(fvc::snGrad(p)*mesh.magSf());

    // Derivative with respect to rAU
    tmp<scalarField> tResult(new scalarField(mesh.nCells(), 0.0));
    scalarField& result = tResult.ref();

    forAll(owner, fI)  // Loop over the internal faces
    {
        const label P = owner[fI];
        const label N = neighbour[fI];

        result[P] += weights[fI]*adjPhi[fI]*(snGradP[fI] - (gradP[P] & Sf[fI]));
        result[N] += (1.0 - weights[fI])*adjPhi[fI]*(snGradP[fI] - (gradP[N] & Sf[fI]));
    }
    forAll(U.boundaryField(), patchI)
    {
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();

        forAll(faceCells, fI)
        {
            const label P = faceCells[fI];
            const scalar adj = adjPhi.boundaryField()[patchI][fI];

            result[P] += adj*snGradP.boundaryField()[patchI][fI];
            if (U.boundaryField()[patchI].assignable())
            {
                result[P] -= adj*(gradP[P] & Sf.boundaryField()[patchI][fI]);
            }
        }
    }

    // rAU = alpha*V/A, so drAU/dA = -rAU^2/(alpha*V)
    const scalar alpha = mesh.solution().equationRelaxationFactor(U.name());
    result *= -sqr(rAU.primitiveField())/(alpha*mesh.V());

    return tResult;
}


// (dR_phi/dphi)^T*adjPhi: the flux itself, and the flux in A
//
// A contains the flux that comes into the cell (bounded), or that leaves it (not bounded)
tmp<surfaceScalarField> calcTransposedFluxPhi
(
    const surfaceScalarField& adjPhi,
    const surfaceScalarField& phi,
    const volVectorField& U,
    const volScalarField& p,
    const volScalarField& rAU
)
{
    const fvMesh& mesh = p.mesh();
    const scalarField adjA(calcTransposedFluxA(adjPhi, U, p, rAU));

    const tmp<fv::convectionScheme<vector>> scheme
    (
        fv::convectionScheme<vector>::New
        (
            mesh,
            phi,
            mesh.schemes().div("div(" + phi.name() + ',' + U.name() + ')')
        )
    );
    const scalar bounded = isA<fv::boundedConvectionScheme<vector>>(scheme()) ? 1.0 : 0.0;

    tmp<surfaceScalarField> tResult(surfaceScalarField::New("adjFluxPhi", 1.0*adjPhi));
    surfaceScalarField& result = tResult.ref();

    forAll(mesh.owner(), fI)  // Loop over the internal faces
    {
        const scalar w = pos0(phi[fI]);  // upwind: 1 if the air comes from the owner

        result[fI] += (w - bounded)*adjA[mesh.owner()[fI]] - (1.0 - w - bounded)*adjA[mesh.neighbour()[fI]];
    }
    forAll(result.boundaryField(), patchI)
    {
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();
        const scalarField coeffs
        (
            cmptAv(U.boundaryField()[patchI].valueInternalCoeffs(mesh.weights().boundaryField()[patchI])())
        );

        forAll(faceCells, fI)
        {
            result.boundaryFieldRef()[patchI][fI] += (coeffs[fI] - bounded)*adjA[faceCells[fI]];
        }
    }

    return tResult;
}


// (dR_phi/dnuTilda)^T*adjPhi: nuTilda -> nut -> friction at the faces -> A
tmp<scalarField> calcTransposedFluxNuTilda
(
    const surfaceScalarField& adjPhi,
    const volVectorField& U,
    const volScalarField& p,
    const volScalarField& rAU,
    const volScalarField& nuTilda,
    const volScalarField& nut,      // only its boundary conditions are used
    const dimensionedScalar nu,
    const dimensionedScalar cv1
)
{
    const fvMesh& mesh = p.mesh();
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const surfaceScalarField& weights = mesh.weights();
    const scalarField adjA(calcTransposedFluxA(adjPhi, U, p, rAU));

    tmp<scalarField> tResult(new scalarField(mesh.nCells(), 0.0));
    scalarField& result = tResult.ref();

    forAll(owner, fI)  // Loop over the internal faces
    {
        const label P = owner[fI];
        const label N = neighbour[fI];

        // The friction at a face is in A of both cells
        const scalar s = mesh.magSf()[fI]*mesh.nonOrthDeltaCoeffs()[fI]*(adjA[P] + adjA[N]);

        result[P] += weights[fI]*s;
        result[N] += (1.0 - weights[fI])*s;
    }
    forAll(nut.boundaryField(), patchI)
    {
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();
        const scalarField coeffsNut(nut.boundaryField()[patchI].valueInternalCoeffs(weights.boundaryField()[patchI]));
        const scalarField coeffsU(cmptAv(U.boundaryField()[patchI].gradientInternalCoeffs()()));

        forAll(faceCells, fI)
        {
            const label P = faceCells[fI];
            result[P] -= coeffsNut[fI]*coeffsU[fI]*mesh.magSf().boundaryField()[patchI][fI]*adjA[P];
        }
    }

    result *= NavierStokes::calcDNuTdNuTilda(nuTilda, nu, cv1)().primitiveField();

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
