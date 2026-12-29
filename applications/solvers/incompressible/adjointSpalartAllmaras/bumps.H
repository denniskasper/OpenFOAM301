// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

// Bumps as shape parameters
//
// One bump is one shape parameter: its height h. If h changes by dh, every mesh point moves by dh*V.
//
//      V = shape(x) * fade(distance to the wall) * direction
//
//      shape = (1 + cos(2*pi*(x - centre)/width))/2    1 at the centre, 0 at both ends
//      fade  = (1 + cos(pi*distance/bumpDistance))/2   1 at the wall, 0 from bumpDistance on
//
// The mesh close to the wall moves along with it, so the thin cells there are not squeezed.
// Only the part of the wall moves that faces the direction. So a bump on the upper side of
// an airfoil with the direction (0 1 0) does not move the lower side.

namespace Bumps
{

tmp<vectorField> calcDisplacement
(
    const fvMesh& mesh,
    const labelList& optimizationPatchIDs,
    const dictionary& bump,
    const scalar bumpDistance
)
{
    const scalar centre = readScalar(bump.lookup("centre"));
    const scalar width = readScalar(bump.lookup("width"));
    const vector direction = bump.lookup("direction");

    const pointField& points = mesh.points();

    tmp<vectorField> tV(new vectorField(points.size(), Zero));
    vectorField& V = tV.ref();

    forAll(points, pI)
    {
        const scalar s = (points[pI].x() - centre)/width;
        if (mag(s) >= 0.5)
        {
            continue;
        }

        // Find the closest point of the wall
        scalar distance = great;
        vector normal = Zero;
        forAll(optimizationPatchIDs, patchI)
        {
            const polyPatch& patch = mesh.poly().boundary()[optimizationPatchIDs[patchI]];
            const pointField& patchPoints = patch.localPoints();
            const vectorField& patchNormals = patch.pointNormals();

            forAll(patchPoints, ppI)
            {
                const scalar dist = mag(points[pI] - patchPoints[ppI]);
                if (dist < distance)
                {
                    distance = dist;
                    normal = patchNormals[ppI];     // points out of the flow
                }
            }
        }

        if (distance < bumpDistance && (normal & direction) < 0)
        {
            const scalar pi = constant::mathematical::pi;
            const scalar shape = 0.5*(1.0 + Foam::cos(2.0*pi*s));
            const scalar fade = 0.5*(1.0 + Foam::cos(pi*distance/bumpDistance));
            V[pI] = shape*fade*direction;
        }
    }

    return tV;
}

} // End namespace Bumps
