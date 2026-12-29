# Discrete Adjoint Approach to the Spalart-Allmaras Turbulence Model for Incompressible Flow in OpenFOAM

Masterthesis in [Computational Mechanics](https://www.ed.tum.de/en/ed/studies/degree-program/computational-mechanics-m-sc/) at [Technical University Munich](https://www.tum.de/).

The thesis code was written for [OpenFoam-3.0.1](https://openfoam.org/version/3-0-1/). It is kept under the git tag `thesis-2016`. The current version runs with [OpenFOAM 14](https://openfoam.org/version/14/) on Ubuntu 24.04. For convenience a docker image and startup script is provided.

Since the thesis, `adjointSpalartAllmaras` got these new parts:

- The adjoint of the flow. Velocity, pressure, flux and turbulence are solved together (`fullAdjoint yes;`). In the thesis, the flow was held
- Lift and drag as objective function
- Heights of smooth bumps as shape parameters
- Optimization of a 2D wing, see [Wing](#wing)
- The turbulence model `SpalartAllmarasBCM`, laminar at the front of the wing, see [Laminar front](#laminar-front)
- An automatic test that compares the sensitivities with new simulations, see [Test](#test)

## Build Instructions

Clone this repository and open the root location in a terminal.

The following command will build a local Docker image called `openfoam/openfoam14`, with OpenFOAM, ParaView, the turbulence model `SpalartAllmarasBCM` and the two solvers `adjointLaplace` and `adjointSpalartAllmaras`

```bash
docker build -t openfoam/openfoam14 .
```

## Getting Started

Once built, start the container via the startup script

```bash
./openfoam14-ubuntu
```

which will start an interactive session in your Docker container with your current working directory on your local filesystem mounted as `/home/openfoam/` in your container. The container will be removed once you exit it.

You can also run a single command. This one creates the mesh of the unit cube

```bash
./openfoam14-ubuntu blockMesh -case run/unitCubeSpalartAllmaras
```

Expected output, at the end

```bash
End
```

Test the solver

```bash
./openfoam14-ubuntu adjointSpalartAllmaras -help
```

Expected output

```bash
Usage: adjointSpalartAllmaras [OPTIONS]
options:
  -case <dir>       specify alternate case directory, default is the cwd
  -fileHandler <handler>
                    override the fileHandler
  -hostRoots <((host1 dir1) .. (hostN dirN))>
                    slave root directories (per host) for distributed running
  -libs '("lib1.so" ... "libN.so")'
                    pre-load libraries
  -noFunctionObjects
                    do not execute functionObjects
  -parallel         run in parallel
  -roots <(dir1 .. dirN)>
                    slave root directories for distributed running
  -srcDoc           display source code in browser
  -doc              display application documentation in browser
  -help             print the usage

Using: OpenFOAM-14 (see https://openfoam.org)
Build: 14-a4867fc914c1
```

If you change the code or get a new version with `git pull`, build it again with the same `docker build` command as above. Otherwise the container still uses the old solver.

## Usage

### Cases

Follow [thesis](./thesis/thesis_dennis_kasper.pdf) chapter six (p. 25) for the unit cube example. In OpenFOAM 14, `foamRun` replaces `simpleFoam`.

The case `unitCubeTurbulent` works the same way. It is the same cube with stronger turbulence: the turbulent viscosity is 6 to 24 times the viscosity of the fluid, instead of at most 0.05 times. This shows errors in the turbulence terms that the first cube cannot show.

The case `unitCubeSkewed` is the turbulent cube with the top moved by 0.6 m, so the mesh is tilted by 31 degrees. It shows errors that only appear if the mesh is not orthogonal.

The case `channelSmall` is a 2D flow between two walls, a short and coarse version of the channel in chapter 7.2 of the thesis (600 cells). It takes 1 second for the flow (467 iterations) and about 20 seconds for `adjointSpalartAllmaras`, because it moves all 84 points of the walls for the finite differences.

The case `channelBump` is the same channel with a smooth bump on the lower wall, 0.3 m high. The wall is curved, the mesh is tilted by up to 12 degrees and the air flows backwards behind the bump.

This case also shows how to use bumps as shape parameters. A bump is one number, its height, and it moves many mesh points together. Set `adjoint` and `finiteDifference` to `bumps` in `constant/optimizationProperties` and list the bumps there. The results are in `sensitivityDataBumpsAdj.dat` and `sensitivityDataBumpsFD.dat`, and the movement of the mesh is in the fields `bump0`, `bump1`, ... for ParaView. The velocity and the flux are held, so this is not the full change of the objective function.

For the full change, set `fullAdjoint yes;` and `finiteDifference none;`. The solver then solves the adjoint equations of the velocity, the pressure, the flux and the turbulence together. This takes 31 steps and less than a second. The sensitivities for the three bumps are

| bump | flow held | full change | new simulations with `foamRun` |
|---|---|---|---|
| 0 | -0.0245078 | 0.0551623 | 0.0551623 |
| 1 | -0.0027528 | -0.0229294 | -0.0229294 |
| 2 | -0.0115056 | 0.0031952 | 0.0031952 |

### Unit cube

Start the container and go to the case

```bash
./openfoam14-ubuntu
cd run/unitCubeSpalartAllmaras
```

Create the mesh

```bash
blockMesh
```

Solve the flow. It converges in 54 iterations

```bash
foamRun
```

Copy `nuTilda` of the last time step to `adjnuTilda`, then call the solver

```bash
cp 54/nuTilda 54/adjnuTilda
adjointSpalartAllmaras
```

Expected output, at the end

```bash
Iteration = 52
DILUPBiCG:  Solving for nuTilda, Initial residual = 1.04183951192e-14, Final residual = 5.59263943772e-22, No Iterations 2

Iteration = 53
DILUPBiCG:  Solving for nuTilda, Initial residual = 8.05891962665e-15, Final residual = 2.25346494695e-22, No Iterations 2

...

End
```

The sensitivities are written to `sensitivityDataAdj.dat` (adjoint method) and `sensitivityDataFD.dat` (finite differences). For two points they are

| point | adjoint | finite differences | relative error |
|---|---|---|---|
| 116 | 6.498e-06 | 6.498e-06 | below 0.001 % |
| 117 | 7.775e-06 | 7.775e-06 | below 0.001 % |

These are the points of figure 6.7 in the thesis, but not the same numbers (-2.400e-05 and 1.645e-05 with the equation of the thesis). The solver now solves exactly the same turbulence equation as `foamRun`, and the thesis differs in two places:

| | OpenFOAM, used here | thesis |
|---|---|---|
| T3 + T4 | `- laplacian(nuEff, nuTilda) - cb2/sigma*\|grad(nuTilda)\|^2` | `- (1 + cb2)*laplacian(nuEff, nuTilda) + cb2*nuEff*laplacian(nuTilda)` |
| flux | `phi` of the flow solver, held like the velocity | interpolated velocity, changes when the mesh is moved |

T3 and T4 are the same on paper, but not on a mesh. The flux makes the large difference here: if it is held, the transport term T1 does not depend on the mesh points anymore. Its change belongs to the adjoint of the flow, see `fullAdjoint` in the case `channelBump`.

The relative errors in the thesis, 0.17 % and 0.11 %, came from the scheme `bounded Gauss linear` for the term T3b, which is now `Gauss linear`.

Meshes and results are not tracked by git. To start again, delete them with

```bash
foamListTimes -rm
```

Look at the results with ParaView

```bash
paraFoam -builtin
```

Click `Apply`, go to the last time step and choose a field, e.g. `nuTilda`, `adjnuTilda` or `adjSensField`.

### Wing

The case `wing2D` is the wing NACA 2412 in the wind, 1 m long, 20 m/s, 3 degrees, Reynolds number 2 million. The mesh is a ring around the wing, the outer circle has a radius of 400 m. It must be that far away: with 100 m the drag is 1 % too large, because the wing turns the air also far away. A Python script creates it instead of `blockMesh`. Start the container and go to the case

```bash
./openfoam14-ubuntu
cd run/wing2D
```

Create the mesh and solve the flow

```bash
python3 system/makeMesh.py
foamRun
```

The flow converges in 428 iterations (5 seconds). The lift coefficient is 0.551 and the drag coefficient 0.0117, in `postProcessing/forceCoeffs`. `python3 system/makeMesh.py fine` creates a finer mesh (41280 instead of 9240 cells), with 0.551 and 0.0108. Then

```bash
cp 428/nuTilda 428/adjnuTilda
adjointSpalartAllmaras
```

solves all adjoint equations together, in about 170 steps and 5 seconds. The objective function is the lift, `objectiveFunction force;` with the direction `vector` across the wind. For the drag, use the other `vector` in `constant/optimizationProperties`. The force is divided by the density, the lift is 110.1 and the drag 2.35. The shape parameters are the heights of ten bumps, five on each side. The change of the force for some of them, for 1 m of height, is

| bump | lift, adjoint | lift, new simulations with `foamRun` | drag, adjoint | drag, new simulations |
|---|---|---|---|---|
| 0 | 148.807 | 148.811 | 2.1899 | 2.1896 |
| 1 | 179.503 | 179.504 | 2.1599 | 2.1597 |
| 4 | 614.828 | 614.828 | 4.2454 | 4.2454 |
| 9 | -945.865 | -945.861 | -1.1325 | -1.1326 |

#### Look at the adjoint solution

```bash
paraFoam -builtin
```

1. Click `Apply` and go to the last time step (429). The flow is at 428, the adjoint solution at 429
2. Choose the field `adjU` and the component `X`
3. The mesh is 800 m wide and the wing only 1 m. Zoom to the wing in the middle with `Zoom to Box`
4. A few cells at the trailing edge have very large values, so first all looks grey. Click `Rescale to Custom Data Range` and take the range of the table

| field | belongs to | range for the lift |
|---|---|---|
| `adjU`, `X` or `Y` | momentum equation | -5 to 5 |
| `adjp` | mass balance | -50 to 50 |
| `adjnuTilda` | turbulence equation | -2000 to 2000 |

`adjU` shows where a small push on the air changes the lift. Where the component `X` is negative (blue), a push to the right gives more lift, for example above the wing. Where it is positive (red), it gives less. The fields `bump0`, `bump1`, ... show how the mesh moves with each bump.

After an optimization, the last step is in its own folder

```bash
paraFoam -builtin -case optimization/step8/lift
```

#### Optimize the shape

Start in the container, after `makeMesh.py`

```bash
python3 system/optimize.py
```

It searches the shape with the least drag that has 3 % more lift and the same area of the cross-section. Every step is one flow solution and one adjoint solution for lift and for drag. It takes 8 steps and about two minutes. The results are in the folder `optimization`: the heights of the bumps, the lift, area and drag of every step, and one case per step. To check the shape on a new mesh, `python3 system/makeMesh.py fine optimization/heights.dat` creates a mesh around the changed wing. The change of the forces is

| | lift | area | drag |
|---|---|---|---|
| `optimize.py`, the mesh moves along | +3.00 % | 0 | +0.36 % |
| new coarse mesh | +3.00 % | 0 | +0.41 % |
| new fine mesh | +2.99 % | 0 | +0.28 % |

For comparison: the old wing gets the same lift if it is turned by 0.15 degrees, but with 0.64 % more drag. Without more drag, the best shape has only about 0.8 % more lift.

#### Laminar front

With the model `SpalartAllmaras` the flow is turbulent everywhere. On a real wing it is laminar at the front. The model `SpalartAllmarasBCM` can do this. It is the model of OpenFOAM 14 with a factor `gamma` in front of the production term T2: 0 in the laminar cells, 1 in the others. You choose the place yourself (`fixed`), like the rough strips on a wing in a wind tunnel, or the flow finds it (`BCM`), like on a smooth wing. The code is in `applications/momentumTransportModels/SpalartAllmarasBCM`. Choose it in `constant/momentumTransport`

```bash
model           SpalartAllmarasBCM;
transition      BCM;        // off, fixed or BCM
Tu              0.1;        // BCM: turbulence of the wind in percent
xTransition     0.05;       // fixed: laminar in front of this x, in m
```

Nothing else changes: `foamRun`, `adjointSpalartAllmaras` and `optimize.py` work as before. With `transition off` the result is the same as with `SpalartAllmaras`. With `BCM` the air at the inlet must be calm, set `nuTilda` there to `0.02*nu`. The formulas are from the [Turbulence Modeling Resource](https://tmbwg.github.io/turbmodels/sa-bc_1eqn.html). The adjoint contains the derivatives of `gamma`, see `transition.H`.

The case `flatPlate` is a plate in the wind with `BCM`, 1.5 m long. The turbulence starts 0.5 m behind the front edge. The adjoint computes how the drag changes with the height of three bumps. Without the derivatives of `gamma` these numbers would be wrong by up to 250 %

```bash
cd run/flatPlate
blockMesh
foamRun
adjointSpalartAllmaras
```

With `fixed` the place stays where it is when the shape changes. The best shape of the wing with 3 % more lift is then

| laminar up to | lift coefficient, old wing | drag coefficient, old wing | drag of the best shape | the same, new fine mesh |
|---|---|---|---|---|
| turbulent everywhere | 0.551 | 0.0117 | +0.36 % | +0.28 % |
| 5 % | 0.553 | 0.0114 | +0.33 % | +0.21 % |
| 30 % | 0.568 | 0.0090 | +0.18 % | -0.16 % |

The first four columns are from the coarse mesh. For 30 % the two meshes do not agree if the drag rises or falls, the change is smaller than the error of the coarse mesh.

## Test

After a change in the code, run from the root of this repository

```bash
./openfoam14-ubuntu run/Alltest
```

It builds the turbulence model and both solvers from the source code, runs the four unit cubes, the two small channels, the flat plate and the wing and compares the adjoint sensitivities with the finite differences. It also runs three steps of `optimize.py`. The turbulent cube, the skewed cube and the small channels run with an objective function that uses all cells, for all points of all patches. The turbulent cube and the wing also run with a laminar front, the turbulent cube and the flat plate with `transition BCM`. It takes about three minutes and works on a copy, so your own results stay as they are. The last line is `TEST PASSED` or `TEST FAILED`.

One of the tests checks the adjoint equation itself. It changes `nuTilda` in one cell at a time, so it shows in which cell the adjoint matrix is wrong. To look at it, set in `constant/optimizationProperties`

```bash
caseExample             allCells;
cellTest                yes;
```

The solver then writes `cellTest.dat` and the field `cellTestError` for ParaView, in percent of the largest source term.

Another test checks the derivative of every single term T1 to T5 of the turbulence equation, so two mistakes cannot hide each other. Set `termTest yes;`. The solver then prints the largest error of each term and writes `termTest.dat`. The terms are in `terms.H`.

The same test checks the derivatives with respect to the velocity (only in T2 and T5) and the flux (only in T1), in `termTestU.dat` and `termTestPhi.dat`. They are in `flowDerivative.H`. The solver writes them as the fields `adjSourceU` and `adjSourcePhi`. These are the right-hand sides for the adjoint equation of the flow.

The equations of the flow are in `flowEquations.H`. It contains the derivatives with respect to `U`, `p`, `phi` and `nuTilda`. The derivative with respect to the mesh is computed with a small movement of the points. The adjoint of `div(phi,U)` is only written for `upwind`, `linearUpwind` and `linearUpwindV`. With other schemes it stops with an error message. `termTest` also checks them and writes `flowTestP.dat`, `flowTestU.dat`, `flowTestPhi.dat` and `flowTestNuTilda.dat`: the derivatives, the momentum equation and its coefficient 1/A against the matrix of OpenFOAM, and the flux against `phi` of `foamRun`.

The file `fullAdjoint.H` solves all adjoint equations together. It uses GMRES with a simplified matrix (`coupledMatrix.H`), where a cell only knows its direct neighbours. The simplified matrix only changes the number of steps, not the result. With `fullAdjointFill` in `constant/optimizationProperties` more entries are kept in it (default 4). GMRES stores `fullAdjointVectors` steps (default 200) before it starts again.

The last test of `Alltest` compares it with six new simulations with `foamRun`, for `channelBump`, `flatPlate` and `wing2D`: three bumps, each a bit higher and a bit lower. One of them changes the inlet of the channel. The objective functions are the sum of `nuTilda`, for the wing also lift and drag, for the plate the drag. Tested are walls, inlet and outlet, without wall functions. It does not run in parallel.

The force is in `force.H`. It is the same as in `forceCoeffs` of OpenFOAM. `termTest` checks its derivatives in `flowTestForce.dat`.

## Reference

[1] Docker build process [CFDEngine1](https://github.com/CFDEngine/simple-openfoam-dockerfile/), [CFDEngine2](https://www.cfdengine.com/blog/how-to-install-openfoam-anywhere-with-docker)  
[2] [OpenFoam](https://openfoam.org/) Startscript [openfoam4-linux](http://dl.openfoam.org/docker/openfoam4-linux) and [Install guide](https://openfoam.org/download/8-linux/)  
[3] [Master Thesis](./thesis/thesis_dennis_kasper.pdf)

## License

Copyright (C) 2016-2026 Dennis Kasper

The code in this repository is free software under the [GNU General Public License](./LICENSE), version 3 or any later version (`GPL-3.0-or-later`). It comes without any warranty.

It uses the libraries of [OpenFOAM](https://openfoam.org/) and contains changed code of it, Copyright (C) 2011-2026 OpenFOAM Foundation, under the same license:

- The turbulence model `SpalartAllmarasBCM` is a changed copy of `SpalartAllmaras` of OpenFOAM 14
- Some functions in `spalartAllmaras.H` of `adjointSpalartAllmaras` are from `SpalartAllmaras.C` of OpenFOAM 3.0.1
- The start script `openfoam14-ubuntu` is a changed copy of `openfoam8-linux`

The thesis and the poster are not under this license: Copyright (C) 2016-2017 Dennis Kasper, all rights reserved, see [thesis/LICENSE](./thesis/LICENSE).

Until December 2026 this repository had the MIT License. That was not correct for the parts from OpenFOAM.

This project is not approved or endorsed by the OpenFOAM Foundation or OpenCFD Ltd. OPENFOAM is a registered trademark of OpenCFD Ltd.

## ToDo

- [x] Add NACA 2412 Airfoil example
- [ ] Add ONERA M6 Wing example
