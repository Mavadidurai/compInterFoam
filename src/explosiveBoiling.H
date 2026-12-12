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
    film (phase B of the near-critical closure plan): the layer is marked and
    its metal is converted into vapour of the trapped-vapour pocket, with its
    latent heat.

    Marking. The layer is the set of cells connected through faces to a
    glass-side surface cell (advancedInterfaceCapturing::
    isGlassSideSurfaceCell) in which alpha > 0.5 and T_l > Tspinodal:
      - seeds: glass-side surface cells with alpha > 0.5 and T_l > Tspinodal
        that have a face neighbour with alpha <= 0.5 on the glass side
        (outward face normal along confinedVapourDirection). Without this
        condition the glass-side surface test also seeded the metal cell
        under a partly converted surface cell that had cooled below
        Tspinodal (1-D columns, Task 6), i.e. metal covered by liquid. The
        log line reports these rejected seeds;
      - growth: face neighbours with alpha > 0.5 and T_l > Tspinodal;
      - processor patches are synchronised and the fill is repeated until no
        cell changes on any processor, so the layer does not depend on the
        decomposition.
    The marked cells are 1 in the field explosiveLayer, all others 0.

    Conversion (update(), called once at the start of every time step,
    before the phase change of the first outer iteration). The layer is
    marked from the state at the start of the step, and every marked cell
    loses metal at the rate
        m_dot = min( alpha rho_metal / max(tau, dt),
                     C_l alpha dT / ((L(Tspinodal) + C_l dT/rho_metal) dt) )
        dT = max(T_l - Tspinodal, 0)                  [kg/(m3 s)]
    i.e. alpha rho_metal/tau, limited so that m_dot dt does not exceed the
    metal present in the cell (alpha rho_metal) and so that the latent heat
    of the mass converted in the step does not exceed the energy of the
    remaining metal above the spinodal (energy limit; C_l =
    twoTemperatureProperties Cl, T_l and alpha at the start of the step;
    L(Tspinodal) is the largest L met while T_l falls to Tspinodal; this
    implies m_c L(T_l) <= C_l V alpha dT). No energy limit at T_l >= T_c
    (L = 0). Without the limit, tau = 0.1 ps converted 10 % of a cell per
    10 fs step and cooled it about 1000 K below Tspinodal. m_dot is held for the whole step and written as
    explosiveBoilingMassSource.
    With the idealSaturated pocket (the pocket's default), the pocket mass
    above saturation is removed by the pocket's clamp, so most of the
    converted mass leaves the model there. It enters
      - the alpha equation as an explicit sink m_dot/rho_metal (through
        twoPhaseMixtureThermo: phaseChangeVolumetricRate and dgdt; alphaSuSp.H
        applies this part explicitly, so that the metal removed in the step
        is ~ m_dot V dt: exact for Sp = 0 before clipping; the metal-side
        converted mass is logged and checked);
      - the lattice energy equation as the latent-heat sink
        L(T_l) m_dot [W/m3], with the Watson form
        L(T) = L_b ((T_c - T)/(T_c - T_b))^0.38 (0 for T >= T_c),
        L_b = phaseChangeCoeffs hf, T_b = Tvap, T_c = Tcritical. The sink
        is explicit in T_l, as the evaporation sink; in the final outer
        iteration of a step that converts metal, the thermal update is
        repeated (at most latentCorrectors times) until the latent heat
        changes by less than latentTolerance, so that L is evaluated at the
        step's final T_l;
      - the trapped-vapour pocket as a mass inflow sum(m_dot V) per radial
        bin (advancedInterfaceCapturing), at the cell's T_l.
    One line per step is logged:
        explosiveBoiling: t = ..  converted = .. kg  latent = .. J
                          pocketGain = .. kg  dt = .. s
                          latent corrections = n (change ..)
                          energy-limited cells = n
                          latent drop beyond superheat = n
                          cooled below Tspinodal = n
    (latent drop beyond superheat: converted cells whose latent drop
    L(T_l) m_dot dt/(C_l alpha), with the final T_l and alpha of the step,
    exceeds the superheat at its start, T_l,0 - Tspinodal, by more than 1 K;
    it should be 0. cooled below Tspinodal: converted cells that end below
    Tspinodal - 1 K and would be above it without the latent drop; this
    also counts cooling by the other terms of the step once the conversion
    has used the superheat)
    (tools/benchmarks/check_explosive_balance.py checks it.)

    Timing of the written fields. The conversion of step n uses the layer
    marked from the state at the start of step n (the end of step n-1). At a
    write time the layer is marked once more from the final state of the
    step, so the written explosiveLayer belongs to the written alpha.metal
    and Tl (it is the layer that the next step converts), while the written
    explosiveBoilingMassSource is the source of the step that ended there.
    Neither field is read on a restart: both start at zero and are
    recomputed at the start of the first step.

    Settings, in system/controlDict:
    \verbatim
    explosiveBoiling
    {
        enabled     false;   // default false: nothing is marked or written
        Tspinodal   8082;    // [K] 0.9 T_c, T_c = 8980 K
        tau         1e-12;   // [s] conversion (nucleation) time [UNCERTAIN]
        // optional:
        latentCorrectors  20;    // extra thermal updates per step, at most
        latentTolerance   1e-4;  // relative change of the latent heat
    }
    \endverbatim
    Enabled, it needs
      - advancedInterfaceCapturing.confinedVapourPocket.enabled true (the
        converted mass goes into the pocket), FatalIOError otherwise;
      - phaseChangeCoeffs.phaseChangeVolumeSource false (default true): the
        converted mass is pocket vapour, not a volume source of the
        pressure equation; FatalIOError otherwise;
      - phaseChangeCoeffs Tcritical (for L(T)), FatalError otherwise.
    The old phase-explosion model (enhancedLIFTPhysics.phaseExplosionCoeffs
    .enablePhaseExplosion) cannot be on at the same time: FatalIOError.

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

        //- explosiveBoiling.tau [s]
        scalar tau_;

        //- 1 in marked cells, 0 elsewhere; written as explosiveLayer when
        //  enabled
        volScalarField layer_;

        //- Converted mass rate m_dot [kg/(m3 s)] of the current step;
        //  written as explosiveBoilingMassSource when enabled
        volScalarField massSource_;

        //- Number of marked cells (all processors) at the last markLayer
        label nMarked_;

        //- Mass converted in the current step, sum(m_dot V dt) [kg]
        scalar converted_;

        //- Metal mass sum(alpha rho V) at the start of the step [kg]
        scalar metalStart_;

        //- explosiveBoiling.latentCorrectors: largest number of extra
        //  thermal updates per step for the latent heat (default 20)
        label latentCorrectors_;

        //- explosiveBoiling.latentTolerance: relative change of the latent
        //  heat at which the extra thermal updates stop (default 1e-4)
        scalar latentTolerance_;

        //- Extra thermal updates of the current step, and the relative
        //  change of the latent heat at the last one
        label latentCorrections_;
        scalar latentChange_;

        //- Cells whose rate the energy limit reduced in the current step
        label nEnergyLimited_;

        //- C_l [J/(m3 K)], L_b [J/kg], T_b, T_c [K] of the current step
        scalar Cl_, Lb_, Tb_, Tc_;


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

        //- Start of a time step: mark the layer from the current (start of
        //  step) alpha and Tl, and set the mass source of the step in marked
        //  cells (0 elsewhere): m_dot = alpha rho_metal/max(tau, dt), below
        //  T_c also limited by the superheat (energy limit, see the class
        //  description). Stores sum(alpha rho V) for the metal-side
        //  balance. Does nothing when not enabled.
        void update
        (
            const volScalarField& alpha,
            const volScalarField& Tl,
            const advancedInterfaceCapturing& aic,
            const volScalarField& rhoMetal,
            const scalar Cl,   // lattice heat capacity C_l [J/(m3 K)]
            const scalar Lb,   // latent heat at T_b [J/kg]
            const scalar Tb,   // boiling temperature [K]
            const scalar Tc    // critical temperature [K]
        );

        //- Log the balance line of the step (call once, at its end):
        //  latent heat removed [J], mass added to the pocket [kg]; alpha and
        //  Tl at the end of the step (for the count of converted cells that
        //  the latent heat took below Tspinodal - 1 K)
        void report
        (
            const scalar latent,
            const scalar pocketGain,
            const volScalarField& alpha,
            const volScalarField& Tl,
            const scalar metalAfter,     // sum(alpha rho V) after the alpha solve [kg]
            const scalar otherSource     // other nominal metal sources [kg]
        ) const;

        //- 1 in marked cells, 0 elsewhere
        const volScalarField& layer() const { return layer_; }

        //- Converted mass rate of the current step [kg/(m3 s)]
        const volScalarField& massSource() const { return massSource_; }

        //- Converted mass rate of a cell [kg/(m3 s)]: in marked cells
        //  alpha rho_metal/max(tau, dt), limited below T_c by the superheat
        //  (energy limit); 0 otherwise
        scalar massRate(const label celli) const
        {
            return massSource_[celli];
        }

        //- Mass converted in the current step [kg]
        scalar converted() const { return converted_; }

        label latentCorrectors() const { return latentCorrectors_; }
        scalar latentTolerance() const { return latentTolerance_; }

        //- Record the extra thermal updates of the step (for the log)
        void setLatentCorrection(const label n, const scalar change)
        {
            latentCorrections_ = n;
            latentChange_ = change;
        }

        bool enabled() const { return enabled_; }
        scalar Tspinodal() const { return Tspinodal_; }
        scalar tau() const { return tau_; }

        //- Number of marked cells (all processors) at the last markLayer
        label nMarked() const { return nMarked_; }
};

} // End namespace Foam

#endif
