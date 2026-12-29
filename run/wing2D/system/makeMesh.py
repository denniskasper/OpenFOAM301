#!/usr/bin/env python3
# Copyright (C) 2026 Dennis Kasper
# SPDX-License-Identifier: GPL-3.0-or-later
"""Mesh around a 2D wing with a NACA profile of four digits. Writes constant/polyMesh.

Start in the case, inside the container:

    python3 system/makeMesh.py          coarse mesh, for the daily work
    python3 system/makeMesh.py fine     fine mesh, for the final check
    python3 system/makeMesh.py fine optimization/heights.dat    with bumps of these heights

The mesh is a ring. The first ring of cells lies on the wing, the last one on a circle far away:

    1. the line of the wing from the NACA formula, with a small half circle at the trailing edge
    2. points on this line, close together at the nose and at the trailing edge
    3. from every point a line goes out to the circle: straight away from the wing first, then to the circle
    4. points on these lines, every cell is a bit higher than the one before
    5. four neighbour points make a cell, with one cell between the two empty sides

All lengths are in m, the wing is 1 m long.
"""
import re
import sys
from pathlib import Path

import numpy as np

profile = '2412'        # camber 2 %, at 40 % of the length, thickness 12 %
angle = 3               # direction of the wind in degrees, the same as in 0/U and system/controlDict
radius = 400            # of the outer circle
blend = 0.5             # distance from the wing where a line is halfway turned to the circle
outletAngle = 60        # the outlet is the part of the circle up to this angle on both sides of the wind

sizes = {
    'coarse': dict(
        side=64,        # cells on the upper side, and on the lower side
        trailing=12,    # cells on the half circle at the trailing edge
        normal=66,      # cells from the wing to the circle
        first=2e-5,     # height of the first cell at the wing
        nose=2e-3,      # length of the cells at the nose
    ),
    'fine': dict(side=160, trailing=24, normal=120, first=5e-6, nose=5e-4),
}

heights = []    # of the bumps in constant/optimizationProperties, from the file


def unit(v):
    return v/np.hypot(*v.T)[..., None]


def left(v):
    """turn vectors by 90 degrees"""
    return np.stack([-v[..., 1], v[..., 0]], -1)


def wingLines(x):
    """step 1: points of the upper and the lower side at the positions x, from the nose to the back"""
    m, p, t = int(profile[0])/100, int(profile[1])/10, int(profile[2:])/100

    # half of the thickness, the wing is 0.25 % thick at the end
    half = 5*t*(0.2969*np.sqrt(x) - 0.1260*x - 0.3516*x**2 + 0.2843*x**3 - 0.1015*x**4)

    # middle line and its slope
    middle, slope = 0*x, 0*x
    if m > 0:
        front = x < p
        middle = np.where(front, m/p**2*(2*p*x - x**2), m/(1 - p)**2*(1 - 2*p + 2*p*x - x**2))
        slope = np.where(front, 2*m/p**2*(p - x), 2*m/(1 - p)**2*(p - x))

    line = np.c_[x, middle]
    normal = unit(np.c_[-slope, 0*x + 1])
    upper, lower = line + half[:, None]*normal, line - half[:, None]*normal

    # The same bumps as in bumps.H of adjointSpalartAllmaras: up on the upper side, down on the lower side
    for (centre, width, up), height in zip(readBumps() if len(heights) else [], heights):
        side = upper if up > 0 else lower
        s = (side[:, 0] - centre)/width
        side[:, 1] += height*up*np.where(abs(s) < 0.5, (1 + np.cos(2*np.pi*s))/2, 0)
    return upper, lower


def readBumps():
    """centre, width and direction (1 = up, -1 = down) of every bump"""
    text = re.sub('//.*', '', Path('constant/optimizationProperties').read_text())
    bumps = re.findall(r'centre (\S+); width (\S+); direction \(0 (\S+) 0\);', text)
    return np.array(bumps, float)


def twoSided(n, first, last):
    """n cells between 0 and 1, the first and the last size are given (Vinokur 1983)"""
    a, b = np.sqrt(last/first), 1/(n*np.sqrt(first*last))
    low, high = 1e-6, 50
    for _ in range(100):    # sinh(d)/d = b
        d = (low + high)/2
        low, high = (d, high) if np.sinh(d)/d < b else (low, d)
    u = (1 + np.tanh(d*(np.linspace(0, 1, n + 1) - 0.5))/np.tanh(d/2))/2
    return u/(a + (1 - a)*u)


def growing(n, first, length):
    """distances of n cells from the wing. Every cell is g times as high as the one before"""
    low, high = 1 + 1e-9, 5
    for _ in range(100):    # first*(1 + g + g^2 + ...) = length
        g = (low + high)/2
        low, high = (g, high) if first*(g**n - 1)/(g - 1) < length else (low, g)
    return first*(g**np.arange(n + 1) - 1)/(g - 1)


def wingPoints(side, trailing, nose):
    """steps 1 and 2: closed line, clockwise from the middle of the trailing edge: lower side, nose, upper side"""
    x = (1 - np.cos(np.linspace(0, np.pi, 40001)))/2
    upper, lower = wingLines(x)

    # Half circle that touches both sides: centre = end + radius*(direction into the wing)
    nUpper, nLower = left(unit(upper[-1] - upper[-2])), -left(unit(lower[-1] - lower[-2]))
    gap = upper[-1] - lower[-1]
    r = gap @ gap/(gap @ (nUpper - nLower))
    centre = upper[-1] - r*nUpper
    a = np.linspace(np.arctan2(*nUpper[::-1]), np.arctan2(*nLower[::-1]), trailing + 1)
    circle = centre + r*np.c_[np.cos(a), np.sin(a)]

    def spread(line, number):
        length = np.r_[0, np.cumsum(np.hypot(*np.diff(line, axis=0).T))]
        s = length[-1]*twoSided(side, nose/length[-1], r*np.pi/trailing/length[-1])
        return wingLines(np.interp(s, length, x))[number]

    half = trailing//2
    return np.r_[circle[half:], spread(lower, 1)[-2::-1], spread(upper, 0)[1:], circle[1:half]]


def meshPoints(side, trailing, normal, first, nose):
    """steps 3 and 4: X[i, j] is the point j on the line that starts at the wing point i"""
    wing = wingPoints(side, trailing, nose)

    # Directions away from the wing. The shorter neighbour edge counts more
    after, before = np.roll(wing, -1, 0) - wing, wing - np.roll(wing, 1, 0)
    lAfter, lBefore = np.hypot(*after.T)[:, None], np.hypot(*before.T)[:, None]
    away = left(unit(after/lAfter*lBefore + before/lBefore*lAfter))

    # Position on the circle, 0 to 1: half from the length along the wing, half from the direction
    length = np.r_[0, np.cumsum(lAfter)]
    turn = -np.unwrap(np.arctan2(away[:, 1], away[:, 0]))
    share = (length[:-1]/length[-1] + np.maximum.accumulate(turn - turn[0])/(2*np.pi))/2
    a = np.arctan2(away[0, 1], away[0, 0]) - 2*np.pi*share
    circle = np.r_[0.5, 0] + radius*np.c_[np.cos(a), np.sin(a)]

    X = np.empty((len(wing), normal + 1, 2))
    for i in range(len(wing)):
        distance = np.hypot(*(circle[i] - wing[i]))
        s = growing(normal, first, distance)[:, None]
        w = s/(s + blend)
        w /= w[-1]      # 0 at the wing, 1 at the circle
        X[i] = wing[i] + s*((1 - w)*away[i] + w*(circle[i] - wing[i])/distance)
    return X


def writeMesh(X):
    """step 5: cells and faces. The points are numbered line by line, first for z = 0, then for z = 1"""
    nLines, nPoints = X.shape[:2]
    nLayers, n2D = nPoints - 1, nLines*nPoints
    point = lambda i, j: (i % nLines)*nPoints + j       # the last line is the first one again
    cell = lambda i, j: (i % nLines)*nLayers + j

    # A face looks from the cell with the smaller number to the other one, or out of the mesh.
    # a, b: the two points at z = 0. Seen in the direction from a to b, the face looks to the right
    face = lambda a, b: (a, b, b + n2D, a + n2D)
    inner = []
    patches = {'inlet': [], 'outlet': [], 'wing': [], 'frontAndBack': []}
    wind = np.radians(angle)
    wind = np.r_[np.cos(wind), np.sin(wind)]

    for i in range(nLines):
        for j in range(nLayers):
            c, next_ = cell(i, j), cell(i + 1, j)
            a, b = point(i + 1, j), point(i + 1, j + 1)
            inner.append((c, next_, face(a, b)) if c < next_ else (next_, c, face(b, a)))
            if j < nLayers - 1:
                inner.append((c, c + 1, face(b, point(i, j + 1))))

            corners = (point(i, j), point(i, j + 1), b, a)      # clockwise
            patches['frontAndBack'].append((c, corners))
            patches['frontAndBack'].append((c, tuple(p + n2D for p in corners[::-1])))

        patches['wing'].append((cell(i, 0), face(point(i, 0), point(i + 1, 0))))

        a, b = point(i, nLayers), point(i + 1, nLayers)
        out = (X[i, -1] + X[(i + 1) % nLines, -1])/2 - np.r_[0.5, 0]
        name = 'outlet' if out @ wind > np.cos(np.radians(outletAngle))*np.hypot(*out) else 'inlet'
        patches[name].append((cell(i, nLayers - 1), face(b, a)))

    inner.sort()
    boundary = [f for patch in patches.values() for f in patch]
    faces = [f for _, _, f in inner] + [f for _, f in boundary]
    owner = [c for c, _, _ in inner] + [c for c, _ in boundary]
    neighbour = [c for _, c, _ in inner]

    types = {'wing': 'wall', 'frontAndBack': 'empty'}
    lines, start = [], len(inner)
    for name, patch in patches.items():
        lines += [f'    {name}', '    {', f'        type            {types.get(name, "patch")};',
                  f'        nFaces          {len(patch)};', f'        startFace       {start};', '    }']
        start += len(patch)

    folder = Path('constant/polyMesh')
    folder.mkdir(parents=True, exist_ok=True)

    def write(name, className, number, lines):
        header = f'FoamFile\n{{\n    format      ascii;\n    class       {className};\n    object      {name};\n}}\n'
        (folder/name).write_text(header + f'\n{number}\n(\n' + '\n'.join(lines) + '\n)\n')

    points = [f'({x:.15g} {y:.15g} {z})' for z in (0, 1) for x, y in X.reshape(-1, 2)]
    write('points', 'vectorField', len(points), points)
    write('faces', 'faceList', len(faces), ['4(%d %d %d %d)' % f for f in faces])
    write('owner', 'labelList', len(owner), map(str, owner))
    write('neighbour', 'labelList', len(neighbour), map(str, neighbour))
    write('boundary', 'polyBoundaryMesh', len(patches), lines)
    print(f'{nLines} lines with {nLayers} cells = {nLines*nLayers} cells')


if __name__ == '__main__':
    size = sys.argv[1] if len(sys.argv) > 1 else 'coarse'
    if len(sys.argv) > 2:
        heights = np.loadtxt(sys.argv[2])
    if size not in sizes:
        sys.exit(f'Choose one of: {" ".join(sizes)}')
    if not Path('system/controlDict').exists():
        sys.exit('Start in the case: python3 system/makeMesh.py')
    writeMesh(meshPoints(**sizes[size]))
