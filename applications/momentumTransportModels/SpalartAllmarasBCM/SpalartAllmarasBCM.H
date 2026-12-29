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

Class
    Foam::RASModels::SpalartAllmarasBCM

Description
    Spalart-Allmaras one-eqn mixing-length model with a laminar part of the
    flow. It is the model SpalartAllmaras of OpenFOAM 14, only the production
    has the factor gamma:

        gamma*Cb1*Stilda*nuTilda

    gamma is 0 where the flow is laminar and 1 where it is turbulent. The
    entry transition chooses how gamma is computed:

        off     1 in all cells, the same as SpalartAllmaras
        fixed   0 in front of xTransition, 1 behind. x is the centre of a cell
        BCM     from the flow. Tu is the turbulence of the wind in percent:

        gamma = 1 - exp(-sqrt(T1) - sqrt(T2))
        T1 = max(ReTheta - ReThetac, 0)/(chi1*ReThetac)
        T2 = nut/(chi2*nu)
        ReTheta = sqr(y)*Omega/(2.193*nu)
        ReThetac = 803.73*pow(Tu + 0.6067, -1.027)

    With BCM, nuTilda at the inlet must be 0.015*nu to 0.025*nu.

    The field gamma is written with the results. The solver
    adjointSpalartAllmaras uses it for off and fixed. For BCM it computes
    gamma and its derivatives with the same formulas in transition.H.

    Reference:
    \verbatim
        Spalart, P.R., & Allmaras, S.R. (1994).
        A one-equation turbulence model for aerodynamic flows.
        La Recherche Aerospatiale, 1, 5-21.

        Cakmakcioglu, S.C., Bas, O., Mura, R., & Kaynak, U. (2020).
        A revised one-equation transitional model for external aerodynamics.
        AIAA Paper 2020-2706.
    \endverbatim

    The model is implemented without the trip-term and hence the ft2 term is
    not needed.

    It is necessary to limit the Stilda generation term as the model generates
    unphysical results if this term becomes negative which occurs for complex
    flow.  Several approaches have been proposed to limit Stilda but it is not
    clear which is the most appropriate.  Here the limiter proposed by Spalart
    is implemented in which Stilda is clipped at Cs*Omega with the default value
    of Cs = 0.3.

    The default model coefficients are
    \verbatim
        SpalartAllmarasBCM
        {
            Cb1         0.1355;
            Cb2         0.622;
            Cw2         0.3;
            Cw3         2.0;
            Cv1         7.1;
            Cs          0.3;
            sigmaNut    0.66666;
            kappa       0.41;

            transition  fixed;      // no default
            xTransition 0;          // in m, only for fixed
            Tu          0.1;        // in percent, only for BCM, no default
            chi1        0.002;
            chi2        0.02;
        }
    \endverbatim

SourceFiles
    SpalartAllmarasBCM.C

\*---------------------------------------------------------------------------*/

#ifndef SpalartAllmarasBCM_H
#define SpalartAllmarasBCM_H

#include "RASModel.H"
#include "eddyViscosity.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace RASModels
{

/*---------------------------------------------------------------------------*\
                       Class SpalartAllmarasBCM Declaration
\*---------------------------------------------------------------------------*/

template<class BasicMomentumTransportModel>
class SpalartAllmarasBCM
:
    public eddyViscosity<RASModel<BasicMomentumTransportModel>>
{

protected:

    // Protected data

        // Model coefficients

            dimensionedScalar sigmaNut_;
            dimensionedScalar kappa_;

            dimensionedScalar Cb1_;
            dimensionedScalar Cb2_;
            dimensionedScalar Cw1_;
            dimensionedScalar Cw2_;
            dimensionedScalar Cw3_;
            dimensionedScalar Cv1_;
            dimensionedScalar Cs_;


        // Fields

            volScalarField nuTilda_;

            //- Factor of the production: 0 = laminar, 1 = turbulent
            volScalarField gamma_;


        // Transition

            //- off or fixed
            word transition_;

            //- fixed: laminar in front of this x, in m
            scalar xTransition_;

            //- Turbulence of the wind in percent, for BCM
            scalar Tu_;

            //- Constants of BCM
            scalar chi1_;
            scalar chi2_;


    // Protected Member Functions

        tmp<volScalarField> chi() const;

        tmp<volScalarField> fv1(const volScalarField& chi) const;

        tmp<volScalarField::Internal> fv2
        (
            const volScalarField::Internal& chi,
            const volScalarField::Internal& fv1
        ) const;

        tmp<volScalarField::Internal> Stilda
        (
            const volScalarField::Internal& chi,
            const volScalarField::Internal& fv1
        ) const;

        tmp<volScalarField::Internal> fw
        (
            const volScalarField::Internal& Stilda
        ) const;

        //- Compute gamma in every cell
        void correctGamma();

        void correctNut(const volScalarField& fv1);
        virtual void correctNut();


public:

    typedef typename BasicMomentumTransportModel::alphaField alphaField;
    typedef typename BasicMomentumTransportModel::rhoField rhoField;


    //- Runtime type information
    TypeName("SpalartAllmarasBCM");


    // Constructors

        //- Construct from components
        SpalartAllmarasBCM
        (
            const alphaField& alpha,
            const rhoField& rho,
            const volVectorField& U,
            const surfaceScalarField& alphaRhoPhi,
            const surfaceScalarField& phi,
            const viscosity& viscosity,
            const word& type = typeName
        );

        //- Disallow default bitwise copy construction
        SpalartAllmarasBCM(const SpalartAllmarasBCM&) = delete;


    //- Destructor
    virtual ~SpalartAllmarasBCM()
    {}


    // Member Functions

        //- Read RASProperties dictionary
        virtual bool read();

        //- Return the effective diffusivity for nuTilda
        tmp<volScalarField> DnuTildaEff() const;

        //- Return the turbulence kinetic energy
        virtual tmp<volScalarField> k() const;

        //- Return the turbulence kinetic energy dissipation rate
        virtual tmp<volScalarField> epsilon() const;

        //- Return the turbulence specific dissipation rate
        virtual tmp<volScalarField> omega() const;

        //- Solve the turbulence equations and correct the turbulence viscosity
        virtual void correct();


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const SpalartAllmarasBCM&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "SpalartAllmarasBCM.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
