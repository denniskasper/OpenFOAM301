// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

// The five terms of the Spalart-Allmaras equation T1 + T2 + T3 + T4 + T5 = 0, each one by itself
//
//      T1  transport       div(phi, nuTilda)
//      T2  production      -cb1*gamma*Stilda*nuTilda
//      T3  diffusion       -laplacian(nuEff, nuTilda)
//      T4  gradient        -cb2/sigma*|grad(nuTilda)|^2
//      T5  destruction     cw1*fw*sqr(nuTilda/d)
//
// gamma is 0 where the flow is laminar, see transition.H.
// This is the form of OpenFOAM. The adjoint problem, the sensitivity analysis and termTest.H all use
// these two functions.

namespace Terms
{

// Value of one term
tmp<volScalarField> value
(
    const label term,
    const surfaceScalarField& phi,
    const volScalarField& nuTilda,
    const volVectorField& U,
    const volScalarField& d,
    const dimensionedScalar nu,
    const dimensionedScalar sigma,
    const dimensionedScalar kappa,
    const Transition& transition,
    const dimensionedScalar cb2,
    const dimensionedScalar cs,
    const dimensionedScalar cv1,
    const dimensionedScalar cw1,
    const dimensionedScalar cw2,
    const dimensionedScalar cw3
)
{
    if (term == 1)
    {
        return fvc::div(phi, nuTilda);
    }
    else if (term == 3)
    {
        return - fvc::laplacian(SpalartAllmaras::nuTildaEff(nuTilda, sigma, nu), nuTilda);
    }
    else if (term == 4)
    {
        return - cb2/sigma*magSqr(fvc::grad(nuTilda));
    }

    // T2 and T5
    const volScalarField chi = SpalartAllmaras::chi(nuTilda, nu);
    const volScalarField fv1 = SpalartAllmaras::fv1(chi, cv1);
    const volScalarField Stilda = SpalartAllmaras::Stilda(chi, fv1, nuTilda, U, d, kappa, cs);

    if (term == 2)
    {
        return - transition.cb1Gamma(nuTilda, U, d)*Stilda*nuTilda;
    }
    return cw1*SpalartAllmaras::fw(Stilda, nuTilda, d, kappa, cw2, cw3)*sqr(nuTilda/d);
}


// Derivative of one term with respect to nuTilda, as a matrix for adjnuTilda. It is not transposed yet.
// On a non-orthogonal mesh a part of T3 is missing here, see nonOrthogonalPart.H
tmp<fvScalarMatrix> derivative
(
    const label term,
    const volScalarField& adjnuTilda,
    const surfaceScalarField& phi,
    const volScalarField& nuTilda,
    const volVectorField& U,
    const volScalarField& d,
    const dimensionedScalar nu,
    const dimensionedScalar sigma,
    const dimensionedScalar kappa,
    const Transition& transition,
    const dimensionedScalar cb2,
    const dimensionedScalar cs,
    const dimensionedScalar cv1,
    const dimensionedScalar cw1,
    const dimensionedScalar cw2,
    const dimensionedScalar cw3
)
{
    if (term == 1)
    {
        return fvm::div(phi, adjnuTilda);
    }
    else if (term == 2)
    {
        return - fvm::Sp(SpalartAllmaras::calcDT2dNuTilda(d, nuTilda, U, nu, kappa, transition, cv1, cs), adjnuTilda);
    }
    else if (term == 3)
    {
        return
            // T3a, nuEff is held
            - fvm::laplacian(SpalartAllmaras::nuTildaEff(nuTilda, sigma, nu), adjnuTilda)

            // T3b, nuEff changes
            - fvm::div(fvc::snGrad(nuTilda)*adjnuTilda.mesh().magSf()/sigma, adjnuTilda);
    }
    else if (term == 4)
    {
        // d(cb2/sigma*|grad(nuTilda)|^2) = 2*cb2/sigma*grad(nuTilda) & grad(dnuTilda)
        // grad(dnuTilda) is the sum of Sf*dnuTilda over the faces, one component after the other
        const volVectorField factor = 2.0*cb2/sigma*fvc::grad(nuTilda);
        const surfaceVectorField& Sf = adjnuTilda.mesh().Sf();

        return
            - factor.component(vector::X)*fvm::div(Sf.component(vector::X), adjnuTilda, "div(Sf,adjnuTilda)")
            - factor.component(vector::Y)*fvm::div(Sf.component(vector::Y), adjnuTilda, "div(Sf,adjnuTilda)")
            - factor.component(vector::Z)*fvm::div(Sf.component(vector::Z), adjnuTilda, "div(Sf,adjnuTilda)");
    }
    return fvm::Sp(SpalartAllmaras::calcDT5dNuTilda(d, nuTilda, U, nu, cv1, kappa, cw1, cw2, cw3, cs), adjnuTilda);
}

} // End namespace Terms
