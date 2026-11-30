/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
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

Class
    Foam::explosiveBoiling

Description
    Explosive boiling of the superheated metal layer on the glass side of the
    film (phase B of the near-critical closure plan).

    This version only MARKS the layer; it does not change the solution. The
    layer is the set of cells connected through faces to a glass-side
    surface cell (advancedInterfaceCapturing::isGlassSideSurfaceCell) in
    which alpha > 0.5 and T_l > Tspinodal:
      - seeds: glass-side surface cells with alpha > 0.5 and T_l > Tspinodal;
      - growth: face neighbours with alpha > 0.5 and T_l > Tspinodal;
      - processor patches are synchronised and the fill is repeated until no
        cell changes on any processor, so the layer does not depend on the
        decomposition.
    The marked cells are 1 in the field explosiveLayer (written with the
    other fields), all others 0.

    Settings, in system/controlDict:
    \verbatim
    explosiveBoiling
    {
        enabled     false;   // default false: nothing is marked or written
        Tspinodal   8082;    // [K] 0.9 T_c, T_c = 8980 K
        tau         1e-12;   // [s] conversion time, read for the conversion
                             //     of a later version, not used here
    }
    \endverbatim

    The old phase-explosion model (enhancedLIFTPhysics.phaseExplosionCoeffs
    .enablePhaseExplosion) cannot be on at the same time: FatalError.

SourceFiles
    explosiveBoiling.C

\*---------------------------------------------------------------------------*/

#ifndef explosiveBoiling_H
#define explosiveBoiling_H

#include "fvMesh.H"
#include "volFields.H"
#include "advancedInterfaceCapturing.H"

namespace Foam
{

class explosiveBoiling
{
    // Private data

        const fvMesh& mesh_;

        //- explosiveBoiling.enabled
        Switch enabled_;

        //- explosiveBoiling.Tspinodal [K]
        scalar Tspinodal_;

        //- explosiveBoiling.tau [s] (not used by the marking)
        scalar tau_;

        //- 1 in marked cells, 0 elsewhere; written as explosiveLayer when
        //  enabled
        volScalarField layer_;

        //- Number of marked cells (all processors) at the last markLayer
        label nMarked_;


public:

    // Constructors

        //- Read the explosiveBoiling sub-dictionary of controlDict
        explosiveBoiling(const fvMesh& mesh, const dictionary& controlDict);

        //- No copy construct, no copy assignment
        explosiveBoiling(const explosiveBoiling&) = delete;
        void operator=(const explosiveBoiling&) = delete;


    // Member functions

        //- Mark the layer from the current alpha (metal fraction) and
        //  lattice temperature Tl. Does nothing when not enabled.
        void markLayer
        (
            const volScalarField& alpha,
            const volScalarField& Tl,
            const advancedInterfaceCapturing& aic
        );

        //- 1 in marked cells, 0 elsewhere
        const volScalarField& layer() const { return layer_; }

        bool enabled() const { return enabled_; }
        scalar Tspinodal() const { return Tspinodal_; }
        scalar tau() const { return tau_; }

        //- Number of marked cells (all processors) at the last markLayer
        label nMarked() const { return nMarked_; }
};

} // End namespace Foam

#endif
