// Copyright (C) 2016-2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

// Get the analysis types
const word adjAnalysis = optimizationProperties.lookup("adjoint");
const word fdAnalysis = optimizationProperties.lookup("finiteDifference");

// Get the optimization patch IDs
const wordList optimizationPatchNames = optimizationProperties.lookup("optimizationPatchNames");
const label numOptimizationPatches = optimizationPatchNames.size();
labelList optimizationPatchIDs(numOptimizationPatches);
forAll(optimizationPatchNames, patchI)
{
    optimizationPatchIDs[patchI] = mesh.poly().boundary().findIndex(optimizationPatchNames[patchI]);
}

// Get the global IDs of the nodes
const labelList globalIDsAdj = optimizationProperties.lookup("globalIDsAdj");
const labelList globalIDsFD = optimizationProperties.lookup("globalIDsFD");

// Get the parameters for the step sizes study
const scalar FDStepStart = readScalar(optimizationProperties.lookup("stepStart"));
const scalar FDStepStop = readScalar(optimizationProperties.lookup("stepStop"));    
const scalar FDStepSize = readScalar(optimizationProperties.lookup("stepSize"));

// Read in the parameters for nonlinear equation solving
const label maxItr = readScalar(optimizationProperties.lookup("maxItr"));
const scalar eps = readScalar(optimizationProperties.lookup("eps"));
const scalar relaxFac = readScalar(optimizationProperties.lookup("relaxFac"));

// Read in the vector for the force direction
const vector vectorForce = optimizationProperties.lookup("vector");

// Get the objective function
const word objectiveFunction = optimizationProperties.lookup("objectiveFunction");

// Get the case example
const word caseExample = optimizationProperties.lookup("caseExample");

// Test the adjoint equation in every cell
const Switch cellTest = optimizationProperties.lookupOrDefault<Switch>("cellTest", false);

// Test the derivative of every single term T1 to T5 in every cell
const Switch termTest = optimizationProperties.lookupOrDefault<Switch>("termTest", false);

// Solve the adjoint of the flow and of the turbulence together, see fullAdjoint.H
const Switch fullAdjoint = optimizationProperties.lookupOrDefault<Switch>("fullAdjoint", false);
const scalar fullAdjointTolerance = optimizationProperties.lookupOrDefault<scalar>("fullAdjointTolerance", 1e-10);
const label fullAdjointSteps = optimizationProperties.lookupOrDefault<label>("fullAdjointSteps", 1000);
const label fullAdjointVectors = optimizationProperties.lookupOrDefault<label>("fullAdjointVectors", 200);
const label fullAdjointFill = optimizationProperties.lookupOrDefault<label>("fullAdjointFill", 4);
