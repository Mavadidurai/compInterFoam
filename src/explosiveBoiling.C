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

\*---------------------------------------------------------------------------*/

#include "explosiveBoiling.H"
#include "nearCriticalClosure.H"
#include "syncTools.H"
#include "PstreamReduceOps.H"
#include "DynamicList.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::explosiveBoiling::explosiveBoiling
(
    const fvMesh& mesh,
    const dictionary& controlDict
)
:
    mesh_(mesh),
    enabled_(false),
    Tspinodal_(8082.0),
    tau_(1e-12),
    layer_
    (
        IOobject
        (
            "explosiveLayer",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false   // registered (and written) only when enabled, below
        ),
        mesh,
        dimensionedScalar(dimless, Zero)
    ),
    massSource_
    (
        IOobject
        (
            "explosiveBoilingMassSource",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,   // recomputed at the start of every step
            IOobject::NO_WRITE,
            false   // registered (and written) only when enabled, below
        ),
        mesh,
        dimensionedScalar(dimDensity/dimTime, Zero)
    ),
    nMarked_(0),
    converted_(0),
    metalStart_(0),
    latentCorrectors_(20),
    latentTolerance_(1e-4),
    latentCorrections_(0),
    latentChange_(0),
    nEnergyLimited_(0),
    Cl_(1),
    Lb_(0),
    Tb_(0),
    Tc_(0)
{
    const dictionary& dict = controlDict.subOrEmptyDict("explosiveBoiling");
    enabled_ = dict.getOrDefault<Switch>("enabled", false);
    Tspinodal_ = dict.getOrDefault<scalar>("Tspinodal", 8082.0);
    tau_ = dict.getOrDefault<scalar>("tau", 1e-12);
    latentCorrectors_ = dict.getOrDefault<label>("latentCorrectors", 20);
    latentTolerance_ = dict.getOrDefault<scalar>("latentTolerance", 1e-4);

    if (!enabled_)
    {
        return;
    }

    // The old phase-explosion sub-model (enhancedLIFTPhysics) is a second
    // model of the same process; both on would remove the layer twice.
    const bool oldModel =
        controlDict.subOrEmptyDict("enhancedLIFTPhysics")
            .subOrEmptyDict("phaseExplosionCoeffs")
            .getOrDefault<Switch>("enablePhaseExplosion", false);
    if (oldModel)
    {
        FatalIOErrorInFunction(dict)
            << "explosiveBoiling.enabled and "
            << "enhancedLIFTPhysics.phaseExplosionCoeffs.enablePhaseExplosion"
            << " are both true in controlDict. They model the same process;"
            << " switch one of them off." << exit(FatalIOError);
    }
    // The converted metal becomes vapour of the trapped-vapour pocket; without
    // the pocket it would leave the metal without going anywhere.
    const bool pocket =
        controlDict.subOrEmptyDict("advancedInterfaceCapturing")
            .subOrEmptyDict("confinedVapourPocket")
            .getOrDefault<Switch>("enabled", false);
    if (!pocket)
    {
        FatalIOErrorInFunction(dict)
            << "explosiveBoiling.enabled is true but "
            << "advancedInterfaceCapturing.confinedVapourPocket.enabled is not:"
            << " the converted metal goes into the trapped-vapour pocket."
            << " Enable the pocket or switch explosiveBoiling off."
            << exit(FatalIOError);
    }
    // The default pocket EOS (idealSaturated) caps the vapour at p_sat and
    // resets the bin mass to p_sat V/(R T): it deleted more than 98 % of the
    // converted mass. The real-gas pocket keeps it.
    const word pocketEOS =
        controlDict.subOrEmptyDict("advancedInterfaceCapturing")
            .subOrEmptyDict("confinedVapourPocket")
            .getOrDefault<word>("pocketEOS", "idealSaturated");
    if (pocketEOS != "vanDerWaals")
    {
        FatalIOErrorInFunction(dict)
            << "explosiveBoiling.enabled is true but "
            << "advancedInterfaceCapturing.confinedVapourPocket.pocketEOS is "
            << pocketEOS << " (default idealSaturated): its saturation cap"
            << " resets the pocket mass to p_sat V/(R T) and deletes the"
            << " converted vapour. Set confinedVapourPocket.pocketEOS"
            << " vanDerWaals or switch explosiveBoiling off."
            << exit(FatalIOError);
    }
    // The converted mass is pocket vapour. The pressure equation's
    // phase-change volume source (rho_metal/rho_gas - 1) dgdt would also
    // count it as gas expanding in the cell, with dgdt up to alpha/tau
    // ~ 1e12-1e13 1/s here: a huge local dilatation and a double count.
    // phaseChangeVolumeSource defaults to true in pEqn.H.
    const bool volumeSource =
        controlDict.subOrEmptyDict("phaseChangeCoeffs")
            .getOrDefault<Switch>("phaseChangeVolumeSource", true);
    if (volumeSource)
    {
        FatalIOErrorInFunction(dict)
            << "explosiveBoiling.enabled is true and "
            << "phaseChangeCoeffs.phaseChangeVolumeSource is true (its"
            << " default when the entry is absent): the converted metal goes"
            << " into the trapped-vapour pocket and must not also be a"
            << " volume source of the pressure equation. Set"
            << " phaseChangeCoeffs.phaseChangeVolumeSource false or switch"
            << " explosiveBoiling off." << exit(FatalIOError);
    }
    if (!(Tspinodal_ > 0) || !(tau_ > 0))
    {
        FatalIOErrorInFunction(dict)
            << "explosiveBoiling: Tspinodal (" << Tspinodal_ << " K) and tau ("
            << tau_ << " s) must be positive" << exit(FatalIOError);
    }

    layer_.writeOpt(IOobject::AUTO_WRITE);
    layer_.checkIn();
    massSource_.writeOpt(IOobject::AUTO_WRITE);
    massSource_.checkIn();

    Info<< "explosiveBoiling: enabled, Tspinodal " << Tspinodal_
        << " K, tau " << tau_ << " s: the glass-side layer above Tspinodal"
        << " is converted into pocket vapour at alpha rho/max(tau, dt), with"
        << " the latent heat L(T_l); fields " << layer_.name() << " and "
        << massSource_.name() << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::explosiveBoiling::markLayer
(
    const volScalarField& alpha,
    const volScalarField& Tl,
    const advancedInterfaceCapturing& aic
)
{
    if (!enabled_)
    {
        return;
    }

    aic.updateGlassSideSurface();

    const scalarField& a = alpha.primitiveField();
    const scalarField& T = Tl.primitiveField();
    const label nCells = mesh_.nCells();

    const labelUList& own = mesh_.faceOwner();
    const label nInternal = mesh_.nInternalFaces();
    const label nFaces = mesh_.nFaces();

    // Seeds must lie at the glass-side surface itself: a face neighbour with
    // alpha <= 0.5 on the glass side (outward face normal along
    // confinedVapourDirection). The glass-side surface test alone (grad
    // alpha towards the glass) also holds below a partly converted surface
    // cell: the 1-D columns of Task 6 seeded the second metal cell under a
    // surface cell that had cooled below Tspinodal, i.e. converted metal
    // that is covered by liquid. This condition is used for the marking
    // only (the pocket keeps isGlassSideSurfaceCell as it is).
    boolList gasOnGlassSide(nCells, false);
    {
        vector dir =
            mesh_.time().controlDict()
                .subOrEmptyDict("advancedInterfaceCapturing")
                .getOrDefault<vector>("confinedVapourDirection", vector(0, 1, 0));
        dir /= Foam::max(Foam::mag(dir), VSMALL);

        const labelUList& nei = mesh_.faceNeighbour();
        const vectorField& Sf = mesh_.faceAreas();
        for (label facei = 0; facei < nInternal; ++facei)
        {
            const scalar sd = (Sf[facei] & dir);
            const scalar tol = 1e-6*Foam::mag(Sf[facei]);
            if (sd > tol && a[nei[facei]] <= 0.5)
            {
                gasOnGlassSide[own[facei]] = true;
            }
            if (sd < -tol && a[own[facei]] <= 0.5)
            {
                gasOnGlassSide[nei[facei]] = true;
            }
        }
        forAll(alpha.boundaryField(), patchi)
        {
            const fvPatchScalarField& ap = alpha.boundaryField()[patchi];
            if (!ap.coupled())
            {
                continue;
            }
            const scalarField aNbr(ap.patchNeighbourField());
            const labelUList& fc = ap.patch().faceCells();
            const label start = ap.patch().start();
            forAll(fc, i)
            {
                const label facei = start + i;
                if
                (
                    (Sf[facei] & dir) > 1e-6*Foam::mag(Sf[facei])
                 && aNbr[i] <= 0.5
                )
                {
                    gasOnGlassSide[fc[i]] = true;
                }
            }
        }
    }

    // Cells that may belong to the layer, and the seeds
    boolList candidate(nCells, false);
    boolList marked(nCells, false);
    DynamicList<label> front;
    label nSeeds = 0;
    label nRejected = 0;   // glass-side surface test true, no gas above
    for (label celli = 0; celli < nCells; ++celli)
    {
        candidate[celli] = a[celli] > 0.5 && T[celli] > Tspinodal_;
        if (candidate[celli] && aic.isGlassSideSurfaceCell(celli))
        {
            if (gasOnGlassSide[celli])
            {
                marked[celli] = true;
                front.append(celli);
                ++nSeeds;
            }
            else
            {
                ++nRejected;
            }
        }
    }
    reduce(nSeeds, sumOp<label>());
    reduce(nRejected, sumOp<label>());

    // Flood fill through faces. Within a processor: breadth first over the
    // internal faces. Across coupled (processor, cyclic) faces: swap the
    // owner-cell marks and continue from newly reached cells, until no cell
    // changes on any processor.
    const labelListList& cellCells = mesh_.cellCells();
    boolList faceMark(nFaces, false);
    label nPasses = 0;

    while (true)
    {
        ++nPasses;
        while (front.size())
        {
            DynamicList<label> next;
            for (const label celli : front)
            {
                for (const label nbr : cellCells[celli])
                {
                    if (candidate[nbr] && !marked[nbr])
                    {
                        marked[nbr] = true;
                        next.append(nbr);
                    }
                }
            }
            front.transfer(next);
        }

        for (label facei = nInternal; facei < nFaces; ++facei)
        {
            faceMark[facei] = marked[own[facei]];
        }
        // coupled boundary faces now hold the neighbour cell's mark; the
        // other boundary faces keep the owner's own mark
        syncTools::swapFaceList(mesh_, faceMark);

        label nNew = 0;
        for (label facei = nInternal; facei < nFaces; ++facei)
        {
            const label celli = own[facei];
            if (faceMark[facei] && candidate[celli] && !marked[celli])
            {
                marked[celli] = true;
                front.append(celli);
                ++nNew;
            }
        }
        if (returnReduce(nNew, sumOp<label>()) == 0)
        {
            break;
        }
    }

    scalarField& L = layer_.primitiveFieldRef();
    const scalarField& V = mesh_.V().field();
    label n = 0;
    scalar vol = 0;
    forAll(L, celli)
    {
        L[celli] = marked[celli] ? 1.0 : 0.0;
        if (marked[celli])
        {
            ++n;
            vol += V[celli];
        }
    }
    layer_.correctBoundaryConditions();
    nMarked_ = returnReduce(n, sumOp<label>());
    reduce(vol, sumOp<scalar>());

    Info<< "explosiveBoiling: t = " << mesh_.time().value()
        << "  layer cells = " << nMarked_
        << "  layer volume = " << vol << " m3"
        << "  fill passes = " << nPasses
        << "  seeds = " << nSeeds
        << "  rejected seeds (no gas on the glass side) = " << nRejected
        << endl;
}


void Foam::explosiveBoiling::update
(
    const volScalarField& alpha,
    const volScalarField& Tl,
    const advancedInterfaceCapturing& aic,
    const volScalarField& rhoMetal,
    const scalar Cl,
    const scalar Lb,
    const scalar Tb,
    const scalar Tc
)
{
    if (!enabled_)
    {
        return;
    }

    Cl_ = Cl;
    Lb_ = Lb;
    Tb_ = Tb;
    Tc_ = Tc;

    markLayer(alpha, Tl, aic);
    latentCorrections_ = 0;
    latentChange_ = 0;

    // Rate: m_dot = alpha rho/tau, limited to the metal present (m_dot dt
    // at most alpha rho: rate 1/max(tau, dt)) and, below T_c, to the
    // superheat (energy limit). The plan's ruling asks for
    //     m_c L(T_l) <= C_l V alpha max(T_l - T_spin, 0),   m_c = m_dot V dt
    // with T_l, alpha at the start of the step. The latent heat is however
    // taken at the step's final T_l (latent-heat iteration, compInterFoam.C)
    // and from the metal that remains, alpha - m_c/(rho V): with L(T_l,0)
    // in the bound, the latent drop exceeded the superheat by more than 1 K
    // in 82 (tau = 0.1 ps), 13 (1 ps) and 16 (10 ps) of 276 steps. So the
    // bound uses the largest L the conversion can meet before T_l reaches
    // T_spin, L(T_spin) >= L(T_l,0), and the remaining metal:
    //     m_c (L(T_spin) + C_l dT/rho) <= C_l V alpha dT,  dT = T_l,0 - T_spin
    // which implies the ruling's inequality. At T_l,0 >= T_c (L = 0) only the
    // tau rate and the metal-present limit apply, as ruled.
    // NOTE (pocket): the converted mass goes into the trapped-vapour pocket.
    // With the idealSaturated pocket (today's default), the pocket mass
    // above saturation, p_sat V/(R T), is removed by the pocket's clamp
    // ("condenses"), so most of the converted mass leaves the model there
    // (Task 7 makes explosiveBoiling require pocketEOS vanDerWaals).
    const scalar dt = mesh_.time().deltaTValue();
    const scalar rate = 1.0/Foam::max(tau_, dt);

    const scalarField& L = layer_.primitiveField();
    const scalarField& a = alpha.primitiveField();
    const scalarField& T = Tl.primitiveField();
    const scalarField& rho = rhoMetal.primitiveField();
    const scalarField& V = mesh_.V().field();
    scalarField& S = massSource_.primitiveFieldRef();
    // largest latent heat met while T_l falls to T_spin
    const scalar LSpin =
        nearCritical::latent_heat_watson(Tspinodal_, Lb, Tb, Tc);
    scalar m = 0;
    label nLimited = 0;
    forAll(S, celli)
    {
        if (L[celli] > 0.5)
        {
            const scalar ac =
                Foam::min(Foam::max(a[celli], scalar(0)), scalar(1));
            S[celli] = ac*rho[celli]*rate;

            if (T[celli] < Tc)
            {
                const scalar dT =
                    Foam::max(T[celli] - Tspinodal_, scalar(0));
                const scalar Smax =
                    Cl*ac*dT
                   /((LSpin + Cl*dT/Foam::max(rho[celli], SMALL))*dt);
                if (S[celli] > Smax)
                {
                    S[celli] = Smax;
                    ++nLimited;
                }
            }
            m += S[celli]*V[celli];
        }
        else
        {
            S[celli] = 0;
        }
    }
    massSource_.correctBoundaryConditions();
    converted_ = returnReduce(m, sumOp<scalar>())*dt;
    nEnergyLimited_ = returnReduce(nLimited, sumOp<label>());

    // metal mass at the start of the step, for the metal-side balance
    scalar mMetal = 0;
    forAll(a, celli)
    {
        mMetal += a[celli]*rho[celli]*V[celli];
    }
    metalStart_ = returnReduce(mMetal, sumOp<scalar>());
}


void Foam::explosiveBoiling::report
(
    const scalar latent,
    const scalar pocketGain,
    const volScalarField& alpha,
    const volScalarField& Tl,
    const scalar metalAfter,
    const scalar otherSource
) const
{
    if (!enabled_)
    {
        return;
    }

    // Converted cells that the latent heat of this step took below
    // T_spin - 1 K: T_l < T_spin - 1 K but T_l + dT_lat >= T_spin - 1 K, with
    // dT_lat = L(T_l) m_dot dt/(C_l alpha) (final alpha and T_l of the step;
    // tools/benchmarks/check_explosive_balance.py applies the same test to
    // the written fields)
    const scalar dt = mesh_.time().deltaTValue();
    const scalarField& S = massSource_.primitiveField();
    const scalarField& a = alpha.primitiveField();
    const scalarField& T = Tl.primitiveField();
    label nCooled = 0;
    label nBeyond = 0;
    scalar Tlowest = GREAT;
    const scalarField& T0 = Tl.oldTime().primitiveField();
    forAll(S, celli)
    {
        // direct test of the energy limit: the latent drop of the step must
        // not exceed the superheat at its start, T_l,0 - Tspinodal, by more
        // than 1 K
        if (S[celli] > 0)
        {
            const scalar ac =
                Foam::max(Foam::min(a[celli], scalar(1)), VSMALL);
            const scalar dTlat =
                nearCritical::latent_heat_watson(T[celli], Lb_, Tb_, Tc_)
               *S[celli]*dt/(Cl_*ac);
            if (dTlat > T0[celli] - Tspinodal_ + 1)
            {
                ++nBeyond;
            }
        }
        if (S[celli] > 0 && T[celli] < Tspinodal_ - 1)
        {
            const scalar ac =
                Foam::max(Foam::min(a[celli], scalar(1)), VSMALL);
            const scalar dTlat =
                nearCritical::latent_heat_watson(T[celli], Lb_, Tb_, Tc_)
               *S[celli]*dt/(Cl_*ac);
            if (T[celli] + dTlat >= Tspinodal_ - 1)
            {
                ++nCooled;
                Tlowest = Foam::min(Tlowest, T[celli]);
            }
        }
    }
    reduce(nCooled, sumOp<label>());
    reduce(nBeyond, sumOp<label>());
    reduce(Tlowest, minOp<scalar>());

    // 12 digits: tools/benchmarks/check_explosive_balance.py sums these
    // values over all steps and compares them to 1e-6
    OSstream& os = Info.stream();
    const label oldPrecision = os.precision(12);
    Info<< "explosiveBoiling: t = " << mesh_.time().value()
        << "  converted = " << converted_ << " kg"
        << "  latent = " << latent << " J"
        << "  pocketGain = " << pocketGain << " kg"
        << "  dt = " << dt << " s"
        << "  latent corrections = " << latentCorrections_
        << " (change " << latentChange_ << ")"
        << "  energy-limited cells = " << nEnergyLimited_
        << "  latent drop beyond superheat = " << nBeyond
        << "  cooled below Tspinodal = " << nCooled;
    if (nCooled)
    {
        Info<< " (lowest T_l " << Tlowest << " K)";
    }
    // Metal side: metal lost in the alpha solve of the step minus the loss
    // the other alpha terms account for (their nominal source otherSource,
    // alphaSuSp.H) = metal that the explosive sink actually removed.
    const scalar metalLoss = metalStart_ - metalAfter;
    Info<< "  metal loss = " << metalLoss << " kg"
        << "  other alpha sources = " << otherSource << " kg"
        << "  metal-side converted = " << metalLoss + otherSource << " kg"
        << endl;
    os.precision(oldPrecision);
}


// ************************************************************************* //
