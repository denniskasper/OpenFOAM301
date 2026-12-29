// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

// The switch gamma of the production T2 = -cb1*gamma*Stilda*nuTilda and its derivatives
//
// 0 = laminar, 1 = turbulent. The turbulence model SpalartAllmarasBCM has the field gamma:
//
//      off, fixed      gamma belongs to the cells. It does not change with the flow or with the shape
//      BCM             gamma = 1 - exp(-sqrt(T1) - sqrt(T2))
//                      T1 = max(ReTheta - ReThetac, 0)/(chi1*ReThetac)     starts the turbulence
//                      T2 = nut/(chi2*nu)                                  keeps it on
//                      ReTheta = sqr(d)*Omega/(2.193*nu)
//
// With the model SpalartAllmaras of OpenFOAM gamma is 1 everywhere.

class Transition
{
    const dimensionedScalar cb1_, nu_, cv1_;

    // gamma from the flow, or cb1*gamma for the whole run
    Switch BCM_;
    volScalarField fixed_;

    dimensionedScalar ReThetac_;
    scalar chi1_, chi2_;

    tmp<volScalarField> calcOmega(const volVectorField& U) const
    {
        return Foam::sqrt(2.0)*mag(skew(fvc::grad(U)));
    }

    // sqrt(T1), 0 below the limit
    tmp<volScalarField> calcStart(const volVectorField& U, const volScalarField& d) const
    {
        return sqrt(max(sqr(d)*calcOmega(U)/(2.193*nu_) - ReThetac_, dimensionedScalar(dimless, 0))/(chi1_*ReThetac_));
    }

    // sqrt(T2). With chi = nuTilda/nu and nut = nuTilda*fv1 it is sqr(chi)/sqrt(chi2*(pow3(chi) + pow3(cv1)))
    tmp<volScalarField> calcKeep(const volScalarField& nuTilda) const
    {
        const volScalarField chi(nuTilda/nu_);
        return sqr(chi)/sqrt(chi2_*(pow3(chi) + pow3(cv1_)));
    }

    // 1 - gamma
    tmp<volScalarField> calcRest(const volScalarField& nuTilda, const volVectorField& U, const volScalarField& d) const
    {
        return exp(- calcStart(U, d) - calcKeep(nuTilda));
    }


public:

    Transition
    (
        const fvMesh& mesh,
        const dictionary& RASDict,
        const dimensionedScalar cb1,
        const dimensionedScalar nu,
        const dimensionedScalar cv1
    )
    :
        cb1_(cb1), nu_(nu), cv1_(cv1),
        BCM_(false),
        fixed_
        (
            "cb1Gamma",
            mesh.foundObject<volScalarField>("gamma")
          ? cb1*mesh.lookupObject<volScalarField>("gamma")
          : cb1*volScalarField::New("one", mesh, dimensionedScalar(dimless, 1))
        ),
        ReThetac_("ReThetac", dimless, 0), chi1_(0), chi2_(0)
    {
        if (mesh.foundObject<volScalarField>("gamma"))
        {
            // The same entries as in the turbulence model
            const dictionary& dict = RASDict.optionalTypeDict("SpalartAllmarasBCM");
            BCM_ = dict.lookup<word>("transition") == "BCM";
            if (BCM_)
            {
                ReThetac_.value() = 803.73*Foam::pow(dict.lookup<scalar>("Tu") + 0.6067, -1.027);
                chi1_ = dict.lookupOrDefault<scalar>("chi1", 0.002);
                chi2_ = dict.lookupOrDefault<scalar>("chi2", 0.02);
            }
        }
    }

    // cb1*gamma
    tmp<volScalarField> cb1Gamma(const volScalarField& nuTilda, const volVectorField& U, const volScalarField& d) const
    {
        if (!BCM_)
        {
            return fixed_;
        }
        return cb1_*(1.0 - calcRest(nuTilda, U, d));
    }

    // Derivative of cb1*gamma with respect to nuTilda, in each cell: only sqrt(T2) depends on it
    tmp<volScalarField> pCb1GammapNuTilda(const volScalarField& nuTilda, const volVectorField& U, const volScalarField& d) const
    {
        if (!BCM_)
        {
            return 0.0*fixed_/nu_;
        }
        const volScalarField chi(nuTilda/nu_);
        const volScalarField a(pow3(chi) + pow3(cv1_));
        return cb1_*calcRest(nuTilda, U, d)*(2.0*chi - 1.5*pow4(chi)/a)/sqrt(chi2_*a)/nu_;
    }

    // Derivative of cb1*gamma with respect to Omega, in each cell: only sqrt(T1) depends on it.
    // Close above the limit it is very large, below the limit it is zero
    tmp<volScalarField> pCb1GammapOmega(const volScalarField& nuTilda, const volVectorField& U, const volScalarField& d) const
    {
        const volScalarField pReThetapOmega(sqr(d)/(2.193*nu_));
        if (!BCM_)
        {
            return 0.0*fixed_*pReThetapOmega;
        }
        const volScalarField start(calcStart(U, d));
        return cb1_*calcRest(nuTilda, U, d)*pos(start)/(2.0*max(start, dimensionedScalar(dimless, small)))
              *pReThetapOmega/(chi1_*ReThetac_);
    }
};
