/*---------------------------------------------------------------------------*\

Application
    adjointSpalartAllmaras.C

Description
    Adjoint solver for the Spalart-Allmaras turbulence model

Author
    Dennis Kasper (dennis.m.kasper@gmail.com)

\*---------------------------------------------------------------------------*/

// Include OpenFOAM directive
#include "argList.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvm.H"
#include "fvc.H"
#include "linear.H"
#include "boundedConvectionScheme.H"
#include "scalarMatrices.H"
#include "constrainHbyA.H"
#include "extrapolatedCalculatedFvPatchFields.H"
using namespace Foam;
#include "pointMesh.H"
#include "pointFields.H"
#include "wallDist.H"
#include "bound.H"
// Added due to the nutUSpalartAllmaras wall function error
#include "viscosityModel.H"
#include "incompressibleMomentumTransportModels.H"
// to create the scalarPointField
#include "valuePointPatchFields.H"

// Include  C++ directive
#include <fstream>
#include <functional>
#include <map>

// Include User directive
#include "transition.H"
#include "spalartAllmaras.H"
#include "terms.H"
#include "transposedGrad.H"
#include "nonOrthogonalPart.H"
#include "flowDerivative.H"
#include "navierStokes.H"
#include "flowEquations.H"
#include "force.H"
#include "coupledMatrix.H"
#include "fullAdjoint.H"
#include "sensitivityAnalysis.H"
#include "bumps.H"


int main(int argc, char *argv[])
{
    #include "setRootCase.H"      // Set the correct path
    #include "createTime.H"       // Create the time
    #include "createMesh.H"       // Create the mesh
    #include "createFields.H"     // Create the fields
    #include "createConstants.H"  // Create the Spalart-Allmaras constants
    #include "readInParameters.H" // Read in the paramters
  
    // Advance in pseudo time
    runTime++;
    Info << "runTime = " << runTime.name() << nl << endl;


    Info << "\n// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //" << endl;
    Info << "// * * * * * * * * * *       Solving primal problem      * * * * * * * * * * //\n" << endl;
  
    #include "primalProblem.H"
  
    Info << "\n// * * * * * * * * *     End solving primal problem    * * * * * * * * * * //" << endl;
    Info << "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n" << endl;


    Info << "\n// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //" << endl;
    Info << "// * * * * * * * * * *      Solving adjoint problem      * * * * * * * * * * //\n" << endl;

    #include "adjointProblem.H"
    
    Info << "\n// * * * * * * * * *    End solving adjoint problem    * * * * * * * * * * //" << endl;
    Info << "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n" << endl;
    
    
    Info << "\n// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //" << endl;
    Info << "// * * * * * * * * * *       Sensitivity analysis        * * * * * * * * * * //\n" << endl;
    
    #include "termTest.H"

    #include "flowTest.H"

    #include "cellTest.H"

    #include "fullAdjointProblem.H"

    #include "adjointMethod.H"
    
    #include "FDMethod.H"

    #include "bumpMethod.H"

    Info << "// * * * * * * * * * *     End sensitivity analysis      * * * * * * * * * * //" << endl;
    Info << "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n" << endl;

    
    Info<< nl << "Total executionTime = " << runTime.elapsedCpuTime() << " s" << "  ClockTime = " << runTime.elapsedClockTime() << " s" << nl << endl;
    Info<< nl << "End" << nl << endl;
       
    return 0;
}


