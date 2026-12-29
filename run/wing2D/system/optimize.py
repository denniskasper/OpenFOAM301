#!/usr/bin/env python3
# Copyright (C) 2026 Dennis Kasper
# SPDX-License-Identifier: GPL-3.0-or-later
"""Change the shape of the wing: the least drag for 3 % more lift and the same area of the cross-section.

Start in the case, inside the container, after makeMesh.py:

    python3 system/optimize.py

The shape parameters are the heights h of the bumps in constant/optimizationProperties:

    drag(h) -> min,   lift(h) = 1.03*lift(0),   area(h) = area(0)

Every step is

    1. foamRun solves the flow
    2. adjointSpalartAllmaras computes the slopes of lift and drag, one run for each of them
    3. near the current h, lift and area are straight lines and the drag is a parabola with the curvature B.
       Then the best change d of the heights follows from a small linear system
    4. move the mesh by d and start again, until h does not change anymore

B is not known at the start. It is learned from the change of the slopes from step to step (BFGS).

Every step is in its own folder in optimization. The heights are written to optimization/heights.dat, and
all steps to optimization/history.dat.
"""
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

moreLift = 0.03         # part of the lift of the first shape
maxSteps = 40
firstChange = 1e-3      # largest change of a height in the first step, in m
tolerance = 5e-5        # stop if no height changes by more than this, in m

folder = Path('optimization')


def run(case, command):
    """start a program of OpenFOAM, its output goes to log.<program>"""
    return subprocess.Popen(command, cwd=case, stdout=open(case/f'log.{command}', 'w'), stderr=subprocess.STDOUT)


def wait(programs):
    if any([p.wait() for p in programs]):
        sys.exit(f'Stopped with an error, see the log files in {folder}')


def lastTime(case):
    return max((d for d in case.iterdir() if re.fullmatch(r'[1-9]\d*', d.name)), key=lambda d: int(d.name))


def readVectors(file):
    """the numbers of a list of vectors, for points and for bump0, bump1, ..."""
    text = file.read_text()
    text = text[text.index('internalField'):] if 'internalField' in text else text
    vectors = re.findall(r'^\(([^ ()]+) ([^ ()]+) ([^ ()]+)\)$', text, re.M)
    return np.array(vectors, float)


def readWall(case):
    """the edges of the wing at z = 0, as pairs of points"""
    boundary = (case/'constant/polyMesh/boundary').read_text()
    n, start = (int(re.search(rf'wing\s*{{[^}}]*{key}\s+(\d+)', boundary)[1]) for key in ('nFaces', 'startFace'))
    faces = re.findall(r'^4\((\d+) (\d+) \d+ \d+\)$', (case/'constant/polyMesh/faces').read_text(), re.M)
    return np.array(faces[start:start + n], int).T


def cross(a, b):
    return (a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0]).sum()


def area(points, wall):
    """area of the cross-section, sum of the triangles from the origin to every edge"""
    return -cross(points[wall[0]], points[wall[1]])/2


def areaSlope(points, wall, V):
    """how fast the area changes if the points move with V"""
    a, b = wall
    return -(cross(V[a], points[b]) + cross(points[a], V[b]))/2


def newCase(case, old, points=None):
    """copy a case, start with the last flow. With points: also move the mesh"""
    shutil.copytree(old, case, ignore=shutil.ignore_patterns('[0-9]*', 'lift', 'drag', 'log.*', 'postProcessing', 'optimization', '*.dat'))
    shutil.copytree(lastTime(old) if points is not None else old/'0', case/'0', ignore=shutil.ignore_patterns('phi', 'uniform', 'adj*', 'bump*'))
    if points is not None:
        file = case/'constant/polyMesh/points'
        text = file.read_text()
        head = text[:re.search(r'^\([^ ()]+ ', text, re.M).start()]
        file.write_text(head + '\n'.join('(%.15g %.15g %.15g)' % tuple(p) for p in points) + '\n)\n')


def adjoint(case, name):
    """prepare the adjoint of lift or drag. Both directions are in the file, one of them is a comment"""
    new = case/name
    time = lastTime(case)
    for d in ('constant', 'system', time.name):
        shutil.copytree(case/d, new/d)
    shutil.copy(time/'nuTilda', new/time.name/'adjnuTilda')
    file = new/'constant/optimizationProperties'
    lines = file.read_text().splitlines()
    lines = [re.sub('^//', '', l) if f'// {name}' in l else l for l in lines
             if not re.match('(//)?vector ', l) or f'// {name}' in l]
    file.write_text('\n'.join(lines) + '\n')
    return run(new, 'adjointSpalartAllmaras')


def slopes(case):
    """force and slope for every bump, from the adjoint of lift and drag"""
    wait([adjoint(case, name) for name in ('lift', 'drag')])
    force, slope = [], []
    for name in ('lift', 'drag'):
        log = (case/name/'log.adjointSpalartAllmaras').read_text()
        force.append(float(re.search(r'^Force on .*: (\S+)$', log, re.M)[1]))
        slope.append(np.loadtxt(case/name/'sensitivityDataBumpsAdj.dat', skiprows=1)[:, 2])
    return np.array(force), np.array(slope)


def bestStep(B, slopeDrag, G, missing):
    """the change d of the heights with the least drag, if

        drag = slopeDrag*d + d*B*d/2 (+ the drag now)     and     G*d = missing

    G contains the slopes of lift and area, missing is what they need to reach their goal.
    The factors say how much drag one more unit of lift or area saves"""
    n = len(G)
    K = np.block([[B, G.T], [G, np.zeros((n, n))]])
    x = np.linalg.solve(K, np.r_[-slopeDrag, missing])
    return x[:-n], x[-n:]


def updateCurvature(B, s, y):
    """BFGS: the new B fits to the last step, B*s = y. s: change of h, y: change of the slope.
    It is mixed with the old B if B would not stay positive (Powell 1978)"""
    Bs = B @ s
    if s @ y < 0.2*(s @ Bs):
        w = 0.8*(s @ Bs)/(s @ Bs - s @ y)
        y = w*y + (1 - w)*Bs
    return B - np.outer(Bs, Bs)/(s @ Bs) + np.outer(y, y)/(s @ y)


def main():
    if not Path('constant/polyMesh/points').exists():
        sys.exit('Start in the case, after: python3 system/makeMesh.py')
    if folder.exists():
        sys.exit(f'The folder {folder} is already there. Delete it to start again')
    folder.mkdir()

    case = folder/'step0'
    newCase(case, Path('.'))
    wall = readWall(case)
    history = []

    for step in range(maxSteps + 1):
        wait([run(case, 'foamRun')])
        (lift, drag), (slopeLift, slopeDrag) = slopes(case)

        points = readVectors(case/'constant/polyMesh/points')
        fields = lastTime(case/'lift')
        V = [readVectors(fields/f'bump{i}') for i in range(len(slopeLift))]
        G = np.array([slopeLift, [areaSlope(points, wall, v) for v in V]])

        value = np.array([lift, area(points, wall), drag])
        if step == 0:
            h = np.zeros(len(V))
            first = value
            goal = value[:2]*[1 + moreLift, 1]
            print('step      lift  area/m^2      drag   lift/%  area/%  drag/%   heights/mm')
        history.append([step, *value, *h])
        print(f'{step:4d} {value[0]:9.4f} {value[1]:9.7f} {value[2]:9.6f}  ', *('%+7.3f' % c for c in 100*(value/first - 1)),
              ' ', *('%+.2f' % (1e3*x) for x in h), flush=True)

        missing = goal - value[:2]
        if step == 0:
            # no curvature yet: the same number for all heights, so that the first change is not too large
            B = np.eye(len(h))
            while abs(bestStep(B, slopeDrag, G, 0*missing)[0]).max() > firstChange:
                B *= 1.1
        else:
            y = slopeDrag - oldDrag + factors @ (G - oldG)
            if step == 1:
                B = np.eye(len(h))*(y @ y)/(d @ y) if d @ y > 0 else B
            B = updateCurvature(B, d, y)

        d, factors = bestStep(B, slopeDrag, G, missing)
        if abs(d).max() < tolerance:
            print('Finished, the heights do not change anymore')
            break
        if step == maxSteps:
            print('NOT finished, the heights still change')
            break

        old, case = case, folder/f'step{step + 1}'
        newCase(case, old, points + sum(di*v for di, v in zip(d, V)))
        h = h + d
        oldDrag, oldG = slopeDrag, G

    np.savetxt(folder/'heights.dat', h)
    np.savetxt(folder/'history.dat', history, header='step lift area drag heights')


if __name__ == '__main__':
    main()
