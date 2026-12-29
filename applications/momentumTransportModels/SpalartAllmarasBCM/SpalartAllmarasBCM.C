/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2026 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Modified
    2026-12-27 by Dennis Kasper: copy of SpalartAllmaras of OpenFOAM 14 with
    a new name and the factor gamma of the production (laminar part of the
    flow). Copyright (C) 2026 Dennis Kasper for the changes.

\*---------------------------------------------------------------------------*/

#include "SpalartAllmarasBCM.H"
#include "fvModels.H"
#include "fvConstraints.H"
#include "bound.H"
#include "wallDist.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace RASModels
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class BasicMomentumTransportModel>
tmp<volScalarField> SpalartAllmarasBCM<BasicMomentumTransportModel>::chi() const
{
    return volScalarField::New(typedName("chi"), nuTilda_/this->nu());
}


template<class BasicMomentumTransportModel>
tmp<volScalarField> SpalartAllmarasBCM<BasicMomentumTransportModel>::fv1
(
    const volScalarField& chi
) const
{
    const volScalarField chi3(typedName("chi3"), pow3(chi));
    return volScalarField::New(typedName("fv1"), chi3/(chi3 + pow3(Cv1_)));
}


template<class BasicMomentumTransportModel>
tmp<volScalarField::Internal> SpalartAllmarasBCM<BasicMomentumTransportModel>::fv2
(
    const volScalarField::Internal& chi,
    const volScalarField::Internal& fv1
) const
{
    return volScalarField::Internal::New
    (
        typedName("fv2"),
        1.0 - chi/(1.0 + chi*fv1)
    );
}


template<class BasicMomentumTransportModel>
tmp<volScalarField::Internal>
SpalartAllmarasBCM<BasicMomentumTransportModel>::Stilda
(
    const volScalarField::Internal& chi,
    const volScalarField::Internal& fv1
) const
{
    const volScalarField::Internal Omega
    (
        typedName("Omega"),
        ::sqrt(2.0)*mag(skew(fvc::grad(this->U_)().v()))
    );

    return volScalarField::Internal::New
    (
        typedName("Stilda"),
        (
            max
            (
                Omega
              + fv2(chi, fv1)*nuTilda_/sqr(kappa_*this->y()()),
                Cs_*Omega
            )
        )
    );
}


template<class BasicMomentumTransportModel>
tmp<volScalarField::Internal> SpalartAllmarasBCM<BasicMomentumTransportModel>::fw
(
    const volScalarField::Internal& Stilda
) const
{
    const volScalarField::Internal r
    (
        typedName("r"),
        min
        (
            nuTilda_()
           /(
               max
               (
                   Stilda,
                   dimensionedScalar(Stilda.dimensions(), small)
               )
              *sqr(kappa_*this->y()())
            ),
            scalar(10.0)
        )
    );

    const volScalarField::Internal g(typedName("g"), r + Cw2_*(pow6(r) - r));

    return volScalarField::Internal::New
    (
        typedName("fw"),
        g*pow((1.0 + pow6(Cw3_))/(pow6(g) + pow6(Cw3_)), 1.0/6.0)
    );
}


template<class BasicMomentumTransportModel>
void SpalartAllmarasBCM<BasicMomentumTransportModel>::correctGamma()
{
    if (transition_ == "fixed")
    {
        gamma_.primitiveFieldRef() =
            pos0(this->mesh_.C().primitiveField().component(vector::X) - xTransition_);
    }
    else if (transition_ == "BCM")
    {
        const scalarField nu(this->nu()().primitiveField());
        const scalarField Omega
        (
            ::sqrt(2.0)*mag(skew(fvc::grad(this->U_)().primitiveField()))
        );
        const scalarField ReTheta
        (
            sqr(this->y()().primitiveField())*Omega/(2.193*nu)
        );
        const scalar ReThetac = 803.73*::pow(Tu_ + 0.6067, -1.027);

        // 1. starts the turbulence, 2. keeps it on where there is turbulence
        gamma_.primitiveFieldRef() =
            1
          - exp
            (
              - sqrt(max(ReTheta - ReThetac, scalar(0))/(chi1_*ReThetac))
              - sqrt(max(this->nut_.primitiveField(), scalar(0))/(chi2_*nu))
            );
    }
}


template<class BasicMomentumTransportModel>
void SpalartAllmarasBCM<BasicMomentumTransportModel>::correctNut
(
    const volScalarField& fv1
)
{
    this->nut_ = nuTilda_*fv1;
    this->nut_.correctBoundaryConditions();
    fvConstraints::New(this->mesh_).constrain(this->nut_);
}


template<class BasicMomentumTransportModel>
void SpalartAllmarasBCM<BasicMomentumTransportModel>::correctNut()
{
    correctNut(fv1(this->chi()));
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicMomentumTransportModel>
SpalartAllmarasBCM<BasicMomentumTransportModel>::SpalartAllmarasBCM
(
    const alphaField& alpha,
    const rhoField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const viscosity& viscosity,
    const word& type
)
:
    eddyViscosity<RASModel<BasicMomentumTransportModel>>
    (
        type,
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        viscosity
    ),

    sigmaNut_("sigmaNut", this->typeDict(type), 0.66666),
    kappa_("kappa", this->typeDict(type), 0.41),
    Cb1_("Cb1", this->typeDict(type), 0.1355),
    Cb2_("Cb2", this->typeDict(type), 0.622),
    Cw1_(Cb1_/sqr(kappa_) + (1.0 + Cb2_)/sigmaNut_),
    Cw2_("Cw2", this->typeDict(type), 0.3),
    Cw3_("Cw3", this->typeDict(type), 2.0),
    Cv1_("Cv1", this->typeDict(type), 7.1),
    Cs_("Cs", this->typeDict(type), 0.3),

    nuTilda_
    (
        IOobject
        (
            "nuTilda",
            this->runTime_.name(),
            this->mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_,
        dimensions::turbulentViscosity
    ),

    gamma_
    (
        IOobject
        (
            "gamma",
            this->runTime_.name(),
            this->mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_,
        dimensionedScalar(dimless, 1)
    ),

    transition_(this->typeDict(type).lookup("transition")),
    xTransition_(this->typeDict(type).template lookupOrDefault<scalar>("xTransition", 0)),
    Tu_
    (
        transition_ == "BCM"
      ? this->typeDict(type).template lookup<scalar>("Tu")
      : scalar(0)
    ),
    chi1_(this->typeDict(type).template lookupOrDefault<scalar>("chi1", 0.002)),
    chi2_(this->typeDict(type).template lookupOrDefault<scalar>("chi2", 0.02))
{
    if (transition_ != "off" && transition_ != "fixed" && transition_ != "BCM")
    {
        FatalIOErrorInFunction(this->typeDict(type))
            << "transition is " << transition_ << ", choose off, fixed or BCM"
            << exit(FatalIOError);
    }

    correctGamma();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicMomentumTransportModel>
bool SpalartAllmarasBCM<BasicMomentumTransportModel>::read()
{
    if (eddyViscosity<RASModel<BasicMomentumTransportModel>>::read())
    {
        sigmaNut_.readIfPresent(this->typeDict());
        kappa_.readIfPresent(this->typeDict());

        Cb1_.readIfPresent(this->typeDict());
        Cb2_.readIfPresent(this->typeDict());
        Cw1_ = Cb1_/sqr(kappa_) + (1.0 + Cb2_)/sigmaNut_;
        Cw2_.readIfPresent(this->typeDict());
        Cw3_.readIfPresent(this->typeDict());
        Cv1_.readIfPresent(this->typeDict());
        Cs_.readIfPresent(this->typeDict());

        this->typeDict().readIfPresent("xTransition", xTransition_);
        this->typeDict().readIfPresent("Tu", Tu_);
        this->typeDict().readIfPresent("chi1", chi1_);
        this->typeDict().readIfPresent("chi2", chi2_);

        return true;
    }
    else
    {
        return false;
    }
}


template<class BasicMomentumTransportModel>
tmp<volScalarField>
SpalartAllmarasBCM<BasicMomentumTransportModel>::DnuTildaEff() const
{
    return volScalarField::New
    (
        "DnuTildaEff",
        (nuTilda_ + this->nu())/sigmaNut_
    );
}


template<class BasicMomentumTransportModel>
tmp<volScalarField> SpalartAllmarasBCM<BasicMomentumTransportModel>::k() const
{
    return volScalarField::New
    (
        "k",
        this->mesh_,
        dimensionedScalar(dimensionSet(0, 2, -2, 0, 0), 0)
    );
}


template<class BasicMomentumTransportModel>
tmp<volScalarField>
SpalartAllmarasBCM<BasicMomentumTransportModel>::epsilon() const
{
    WarningInFunction
        << "Turbulence kinetic energy dissipation rate not defined for "
        << "Spalart-Allmaras model. Returning zero field"
        << endl;

    return volScalarField::New
    (
        "epsilon",
        this->mesh_,
        dimensionedScalar(dimensionSet(0, 2, -3, 0, 0), 0)
    );
}


template<class BasicMomentumTransportModel>
tmp<volScalarField>
SpalartAllmarasBCM<BasicMomentumTransportModel>::omega() const
{
    WarningInFunction
        << "Turbulence specific dissipation rate not defined for "
        << "Spalart-Allmaras model. Returning zero field"
        << endl;

    return volScalarField::New
    (
        "omega",
        this->mesh_,
        dimensionedScalar(dimless/dimTime, 0)
    );
}


template<class BasicMomentumTransportModel>
void SpalartAllmarasBCM<BasicMomentumTransportModel>::correct()
{
    if (!this->turbulence_)
    {
        return;
    }

    // Local references
    const alphaField& alpha = this->alpha_;
    const rhoField& rho = this->rho_;
    const surfaceScalarField& alphaRhoPhi = this->alphaRhoPhi_;
    const Foam::fvModels& fvModels(Foam::fvModels::New(this->mesh_));
    const Foam::fvConstraints& fvConstraints
    (
        Foam::fvConstraints::New(this->mesh_)
    );

    eddyViscosity<RASModel<BasicMomentumTransportModel>>::correct();

    const volScalarField chi(this->chi());
    const volScalarField fv1(this->fv1(chi));

    const volScalarField::Internal Stilda(this->Stilda(chi, fv1));

    correctGamma();

    tmp<fvScalarMatrix> nuTildaEqn
    (
        fvm::ddt(alpha, rho, nuTilda_)
      + fvm::div(alphaRhoPhi, nuTilda_)
      - fvm::laplacian(alpha*rho*DnuTildaEff(), nuTilda_)
      - Cb2_/sigmaNut_*alpha*rho*magSqr(fvc::grad(nuTilda_))
     ==
        gamma_()*Cb1_*alpha()*rho()*Stilda*nuTilda_()
      - fvm::Sp
        (
            Cw1_*alpha()*rho()*fw(Stilda)*nuTilda_()/sqr(this->y()()),
            nuTilda_
        )
      + fvModels.source(alpha, rho, nuTilda_)
    );

    nuTildaEqn.ref().relax();
    fvConstraints.constrain(nuTildaEqn.ref());
    solve(nuTildaEqn);
    fvConstraints.constrain(nuTilda_);
    bound(nuTilda_, dimensionedScalar(nuTilda_.dimensions(), 0));
    nuTilda_.correctBoundaryConditions();

    correctNut(fv1);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace Foam

// ************************************************************************* //
