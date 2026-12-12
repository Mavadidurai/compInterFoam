/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) OpenCFD OpenCFD Ltd.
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

Application
    compressibleInterFoam

Group
    grpMultiphaseSolvers

Description
    Solver for two compressible, non-isothermal immiscible fluids using a VOF
    (volume of fluid) phase-fraction based interface capturing approach.

    The momentum and other fluid properties are of the "mixture" and a single
    momentum equation is solved.

    Either mixture or two-phase transport modelling may be selected.  In the
    mixture approach a single laminar, RAS or LES model is selected to model the
    momentum stress.  In the Euler-Euler two-phase approach separate laminar,
    RAS or LES selected models are selected for each of the phases.

    Extended with femtosecond laser modeling, two-temperature physics, 
    and advanced interface capturing for Laser-Induced Forward Transfer (LIFT).

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "OSspecific.H"
#include "CMULES.H"
#include "EulerDdtScheme.H"
#include "localEulerDdtScheme.H"
#include "localMax.H"
#include "localMin.H"
#include "CrankNicolsonDdtScheme.H"
#include "subCycle.H"
#include "compressibleInterPhaseTransportModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "autoPtr.H"
#include "Pstream.H"
#include "PstreamReduceOps.H"
#include "fvcSmooth.H"
#include "twoPhaseMixtureThermo.H"
#include "extrapolatedCalculatedFvPatchFields.H"
// LIFT-specific model headers
#include "femtosecondLaserModel.H"
#include "twoTemperatureModel.H"
#include "advancedInterfaceCapturing.H"
#include "enhancedLIFTPhysics.H"
#include "explosiveBoiling.H"
#include "OFstream.H"
#include <cmath>
#include <string>
#include <iomanip>
#include <sstream>

Foam::Switch verbose(false);
namespace
{
    inline void refreshLegacyRecoilPressure(Foam::volScalarField* fieldPtr)
    {
        if (!fieldPtr)
        {
            return;
        }

        Foam::volScalarField& recoilField = *fieldPtr;
        recoilField.primitiveFieldRef() = 0.0;
        recoilField.correctBoundaryConditions();
    }
    inline Foam::dictionary compInterFoamCoeffsDict(const Foam::fvMesh& mesh)
    {
        const Foam::dictionary& solutionDict = mesh.solutionDict();

        if (solutionDict.found("compInterFoamCoeffs"))
        {
            return solutionDict.subDict("compInterFoamCoeffs");
        }

        return Foam::dictionary();
    }

    // Face value of the recoil pressure for the interface traction
    // p_r*snGrad(alpha1)*|Sf|.  p_r lives only in the surface cell, so a
    // linear interpolation halves it on both faces that carry the alpha jump
    // and the summed traction is p_r/2 per unit area (measured: 0.5).
    // localMax keeps the surface-cell value on those faces, so
    // sum_f p_r,f*dAlpha_f = p_r exactly for a monotone interface (fix).
    // compInterFoamCoeffs.recoilFaceInterpolation: localMax (default) | linear
    // (previous behaviour, for reproducing archived runs).
    inline Foam::tmp<Foam::surfaceScalarField> recoilFaceValue
    (
        const Foam::volScalarField& pr
    )
    {
        const Foam::word scheme =
            compInterFoamCoeffsDict(pr.mesh()).lookupOrDefault<Foam::word>
            (
                "recoilFaceInterpolation",
                "localMax"
            );
        if (scheme == "linear")
        {
            return Foam::fvc::interpolate(pr);
        }
        if (scheme != "localMax")
        {
            FatalErrorInFunction
                << "recoilFaceInterpolation must be localMax or linear, not "
                << scheme << Foam::exit(Foam::FatalError);
        }
        // Sign-aware: at a condensing interface p_r < 0 while the
        // neighbouring bulk/gas cells are 0; plain localMax would pick 0 and
        // drop the (reversed) traction. Take the face value of larger
        // magnitude: localMax where p_r >= 0 (unchanged), localMin where the
        // negative value dominates.
        const Foam::surfaceScalarField fMax
        (
            Foam::localMax<Foam::scalar>(pr.mesh()).interpolate(pr)
        );
        const Foam::surfaceScalarField fMin
        (
            Foam::localMin<Foam::scalar>(pr.mesh()).interpolate(pr)
        );
        return Foam::pos0(fMax + fMin)*fMax + Foam::neg(fMax + fMin)*fMin;
    }
    static void liftProcessTracker
    (
        const Foam::Time& runTime,
        const Foam::fvMesh& mesh,
        const Foam::twoTemperatureModel& ttm,
        const Foam::volScalarField& alpha1,
        const Foam::volScalarField& rho,
        const Foam::volScalarField& p_rgh,
        const Foam::volScalarField& gh,
        const Foam::twoPhaseMixtureThermo& mixture,
        const Foam::volVectorField& U,
        const Foam::volScalarField* recoilPressurePtr,
        const Foam::Switch trackerEnabled,
        const Foam::femtosecondLaserModel& laser
    )
    {
        static bool statusPrinted = false;

        if (!trackerEnabled)
        {
            if (!statusPrinted && Foam::Pstream::master())
            {
                Info<< "Lift process tracker disabled by controlDict entry"
                    << " (enableLiftProcessTracker = false)" << Foam::endl;
                statusPrinted = true;
            }
            return;
        }

        if (!statusPrinted && Foam::Pstream::master())
        {
            Info<< "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━" << Foam::nl

                << "   ADVANCED LIFT PROCESS TRACKER" << Foam::nl

                << "   Physics-based diagnostics with real-time prediction" << Foam::nl

                << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━" << Foam::endl;
            statusPrinted = true;
        }
        // Extract input parameters once and store as static variables for CSV logging
        static bool inputParamsExtracted = false;
        static Foam::scalar input_pulseEnergy = 0.0;
        static Foam::scalar input_pulseWidth = 0.0;
        static Foam::scalar input_wavelength = 0.0;
        static Foam::scalar input_spotSize = 0.0;
        static Foam::scalar input_absorptionCoeff = 0.0;
        static Foam::scalar input_reflectivity = 0.0;
        static Foam::scalar input_focus_x = 0.0;
        static Foam::scalar input_focus_y = 0.0;
        static Foam::scalar input_focus_z = 0.0;
        static Foam::scalar input_maxCo = 0.0;
        static Foam::scalar input_maxAlphaCo = 0.0;
        static Foam::scalar input_maxThermalCourant = 0.0;
        static Foam::scalar input_Tvap = 0.0;
        static Foam::scalar input_Tsol = 0.0;
        static Foam::scalar input_evaporationCoeff = 0.0;
        static Foam::scalar input_momentumAccommodationCoeff = 0.0;
        static Foam::scalar input_maxDi = 0.0;
        static Foam::scalar input_thermalFluxRelax = 0.0;
        static Foam::scalar input_adjustTimeStep = 0.0;
        static Foam::scalar input_deltaT = 0.0;
        static Foam::scalar input_maxDeltaT = 0.0;
        static Foam::scalar input_minDeltaT = 0.0;
        static Foam::scalar input_endTime = 0.0;
        static Foam::scalar input_laserStartTime = 0.0;
        static Foam::scalar input_laserEndTime = 0.0;
        static Foam::scalar input_hf = 0.0;
        static Foam::scalar input_gasConstant = 0.0;
        static Foam::scalar input_p_ref = 0.0;
        static Foam::scalar input_relaxationTime = 0.0;
        static Foam::scalar input_maxSource = 0.0;
        static Foam::scalar input_alphaMin = 0.0;
        static Foam::scalar input_metalFractionCutoff = 0.0;
        static Foam::scalar input_Cl = 0.0;
        static Foam::scalar input_De = 0.0;
        static Foam::scalar input_Ce_coeff = 0.0;
        static Foam::scalar input_maxTe = 0.0;
        static Foam::scalar input_maxTl = 0.0;
        static Foam::scalar input_minTe = 0.0;
        static Foam::scalar input_stickingCoeff = 0.0;
        static Foam::scalar input_recoilMax = 0.0;
        static Foam::scalar input_metal_Cp = 0.0;
        static Foam::scalar input_metal_mu = 0.0;
        static Foam::scalar input_metal_molWeight = 0.0;
        static Foam::scalar input_metal_rho0 = 0.0;
        static Foam::label input_totalCells = 0;
        static Foam::scalar input_domainVolume = 0.0;
        static Foam::scalar input_minCellVolume = 0.0;
        static Foam::scalar input_maxCellVolume = 0.0;

        if (!inputParamsExtracted)
        {
            // ===== Extract laser properties =====
            input_pulseEnergy = laser.pulseEnergy().value();
            input_pulseWidth = laser.pulseWidth().value();
            input_wavelength = laser.wavelength().value();
            input_spotSize = laser.spotSize().value();
            const Foam::point focusPoint = laser.focus();
            input_focus_x = focusPoint.x();
            input_focus_y = focusPoint.y();
            input_focus_z = focusPoint.z();

            // ===== Extract from controlDict =====
            const Foam::dictionary& controlDict = runTime.controlDict();
            // Solver settings
            input_maxCo = controlDict.lookupOrDefault<Foam::scalar>("maxCo", 0.5);
            input_maxAlphaCo = controlDict.lookupOrDefault<Foam::scalar>("maxAlphaCo", 0.5);
            input_maxThermalCourant = controlDict.lookupOrDefault<Foam::scalar>("maxThermalCourant", 0.5);
            input_maxDi = controlDict.lookupOrDefault<Foam::scalar>("maxDi", 20.0);
            input_thermalFluxRelax = controlDict.lookupOrDefault<Foam::scalar>("thermalFluxRelax", 0.15);
            input_adjustTimeStep = controlDict.lookupOrDefault<Foam::Switch>("adjustTimeStep", true) ? 1.0 : 0.0;
            // Time stepping
            input_deltaT = controlDict.lookupOrDefault<Foam::scalar>("deltaT", 1e-15);
            input_maxDeltaT = controlDict.lookupOrDefault<Foam::scalar>("maxDeltaT", 1e-14);
            input_minDeltaT = controlDict.lookupOrDefault<Foam::scalar>("minDeltaT", 5e-16);
            input_endTime = controlDict.lookupOrDefault<Foam::scalar>("endTime", 2e-10);
            // Laser timing
            input_laserStartTime = controlDict.lookupOrDefault<Foam::scalar>("laserStartTime", 0.0);
            input_laserEndTime = controlDict.lookupOrDefault<Foam::scalar>("laserEndTime", 2e-10);

  

            // ===== Extract phase change parameters =====

            if (controlDict.found("phaseChangeCoeffs"))

            {

                const Foam::dictionary& phaseChangeDict = controlDict.subDict("phaseChangeCoeffs");

 

                // Dimensioned parameters - use modern get<> API
                if (phaseChangeDict.found("Tvap"))
                {
                    input_Tvap = phaseChangeDict.get<Foam::dimensionedScalar>("Tvap").value();
                }

                if (phaseChangeDict.found("Tsol"))
                {
                    input_Tsol = phaseChangeDict.get<Foam::dimensionedScalar>("Tsol").value();
                }

                if (phaseChangeDict.found("hf"))
                {
                    input_hf = phaseChangeDict.get<Foam::dimensionedScalar>("hf").value();
                }

                if (phaseChangeDict.found("gasConstant"))
                {
                    input_gasConstant = phaseChangeDict.get<Foam::dimensionedScalar>("gasConstant").value();
                }

                if (phaseChangeDict.found("p_ref"))
                {
                    input_p_ref = phaseChangeDict.get<Foam::dimensionedScalar>("p_ref").value();
                }

                if (phaseChangeDict.found("maxSource"))
                {
                    input_maxSource = phaseChangeDict.get<Foam::dimensionedScalar>("maxSource").value();
                }
 

                // Dimensionless parameters - read directly
                input_evaporationCoeff = phaseChangeDict.lookupOrDefault<Foam::scalar>("evaporationCoeff", 0.0);
                input_relaxationTime = phaseChangeDict.lookupOrDefault<Foam::scalar>("evapRelaxationTime", 1e-12);
                input_alphaMin = phaseChangeDict.lookupOrDefault<Foam::scalar>("alphaMin", 0.001);
                input_metalFractionCutoff = phaseChangeDict.lookupOrDefault<Foam::scalar>("metalFractionCutoff", 1e-6);
            }

          // ===== Extract two-temperature model parameters =====
            if (controlDict.found("twoTemperatureProperties"))
            {
                const Foam::dictionary& twoTempDict = controlDict.subDict("twoTemperatureProperties");

 

                // Dimensioned parameters - use modern get<> API
                if (twoTempDict.found("Cl"))
                {
                    input_Cl = twoTempDict.get<Foam::dimensionedScalar>("Cl").value();
                }

                if (twoTempDict.found("De"))
                {
                    input_De = twoTempDict.get<Foam::dimensionedScalar>("De").value();
                }

 

                // Extract Ce coefficient from polynomial if present
                if (twoTempDict.found("Ce"))
                {
                    const Foam::dictionary& CeDict = twoTempDict.subDict("Ce");
                    if (CeDict.found("coeffs"))
                    {
                        Foam::List<Foam::Tuple2<Foam::scalar, Foam::scalar>> coeffs =
                            CeDict.lookup("coeffs");

                        // Look for linear coefficient (second entry)
                        if (coeffs.size() > 1)
                        {
                            input_Ce_coeff = coeffs[1].first();
                        }
                    }
                }

                // Dimensionless parameters - read directly
                input_maxTe = twoTempDict.lookupOrDefault<Foam::scalar>("maxTe", 20000.0);
                input_maxTl = twoTempDict.lookupOrDefault<Foam::scalar>("maxTl", 10000.0);
                input_minTe = twoTempDict.lookupOrDefault<Foam::scalar>("minTe", 200.0);
            }


            // ===== Extract advanced interface capturing parameters =====
            if (controlDict.found("advancedInterfaceCapturing"))
            {
                const Foam::dictionary& advancedDict = controlDict.subDict("advancedInterfaceCapturing");
                input_momentumAccommodationCoeff = advancedDict.lookupOrDefault<Foam::scalar>("momentumAccommodationCoeff", 0.0);
                input_stickingCoeff = advancedDict.lookupOrDefault<Foam::scalar>("stickingCoeff", 0.0);
                input_recoilMax = advancedDict.lookupOrDefault<Foam::scalar>("recoilMax", 0.0);
                if (input_recoilMax == 0.0)
                {
                    input_recoilMax = advancedDict.lookupOrDefault<Foam::scalar>("maxRecoilPressure", 0.0);
                }
            }

            // ===== Extract from laser properties dict =====
            Foam::IOdictionary laserPropsDict
            (
                Foam::IOobject
                (
                    "laserProperties",
                    runTime.constant(),
                    mesh,
                    Foam::IOobject::READ_IF_PRESENT,
                    Foam::IOobject::NO_WRITE,
                    false
                )
            );
            if (laserPropsDict.headerOk())
            {
                input_absorptionCoeff = laserPropsDict.lookupOrDefault<Foam::scalar>("absorptionCoeff", 0.0);
                input_reflectivity = laserPropsDict.lookupOrDefault<Foam::scalar>("reflectivity", 0.0);
            }

            // ===== Extract material properties from thermophysicalProperties.metal =====
            Foam::IOdictionary metalPropsDict
            (
                Foam::IOobject
                (
                    "thermophysicalProperties.metal",
                    runTime.constant(),
                    mesh,
                    Foam::IOobject::READ_IF_PRESENT,
                    Foam::IOobject::NO_WRITE,
                    false
                )
            );
            if (metalPropsDict.headerOk() && metalPropsDict.found("mixture"))
            {
                const Foam::dictionary& mixtureDict = metalPropsDict.subDict("mixture");

                if (mixtureDict.found("thermodynamics"))
                {
                    const Foam::dictionary& thermoDict = mixtureDict.subDict("thermodynamics");
                    input_metal_Cp = thermoDict.lookupOrDefault<Foam::scalar>("Cp", 0.0);
                }
                if (mixtureDict.found("transport"))
                {
                    const Foam::dictionary& transportDict = mixtureDict.subDict("transport");
                    input_metal_mu = transportDict.lookupOrDefault<Foam::scalar>("mu", 0.0);
                }

                if (mixtureDict.found("specie"))
                {
                    const Foam::dictionary& specieDict = mixtureDict.subDict("specie");
                    input_metal_molWeight = specieDict.lookupOrDefault<Foam::scalar>("molWeight", 0.0);
                }
                if (mixtureDict.found("equationOfState"))
                {
                    const Foam::dictionary& eosDict = mixtureDict.subDict("equationOfState");
                    input_metal_rho0 = eosDict.lookupOrDefault<Foam::scalar>("rho0", 0.0);
                }
            }

            // ===== Extract mesh/domain information =====
            input_totalCells = mesh.nCells();
            input_domainVolume = Foam::gSum(mesh.V().field());

            const Foam::scalarField& cellVols = mesh.V().field();
            if (cellVols.size() > 0)
            {
                input_minCellVolume = Foam::gMin(cellVols);
                input_maxCellVolume = Foam::gMax(cellVols);
            }

            inputParamsExtracted = true;

            if (Foam::Pstream::master())
            {
                Info<< "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━" << Foam::nl

                    << "  COMPREHENSIVE INPUT PARAMETERS EXTRACTED FOR CSV LOGGING" << Foam::nl
                    << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━" << Foam::nl
                    << "  Laser: pulseEnergy=" << input_pulseEnergy << " J, "
                    << "pulseWidth=" << input_pulseWidth*1e15 << " fs" << Foam::nl
                    << "  Time: deltaT=" << input_deltaT*1e15 << " fs, "
                    << "endTime=" << input_endTime*1e12 << " ps" << Foam::nl
                    << "  Phase Change: Tvap=" << input_Tvap << " K, "
                    << "hf=" << input_hf << " J/kg" << Foam::nl
                    << "  Two-Temp: Cl=" << input_Cl << " J/m³/K, "
                    << "maxTl=" << input_maxTl << " K" << Foam::nl
                    << "  Mesh: totalCells=" << input_totalCells << ", "
                    << "domainVolume=" << input_domainVolume*1e18 << " µm³" << Foam::nl
                    << "  Total parameters logged: 48" << Foam::nl
                    << "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━" << Foam::endl;
            }

        }
        const Foam::scalar t = runTime.value();
        const Foam::volScalarField& Te = ttm.Te();
        const Foam::volScalarField& Tl = ttm.Tl();
        const Foam::volScalarField& QLaser = mixture.Q_laser();

        Foam::tmp<Foam::volScalarField> pTmp(p_rgh + rho*gh);
        const Foam::volScalarField& p = pTmp();

        const Foam::scalar maxTe = Foam::gMax(Te);
        const Foam::scalar maxTl = Foam::gMax(Tl);
        const Foam::scalar minTl = Foam::gMin(Tl);
        const Foam::scalar avgTl = Foam::gAverage(Tl);
        const Foam::scalar maxRecoil = recoilPressurePtr ? Foam::gMax(*recoilPressurePtr) : 0.0;
        const Foam::scalar minRecoil = recoilPressurePtr ? Foam::gMin(*recoilPressurePtr) : 0.0;
        const Foam::scalar peakQLaser = Foam::gMax(QLaser);
        const Foam::scalar laserPowerMetal =
            fvc::domainIntegrate(alpha1*QLaser).value();
        const Foam::scalar maxPressure = Foam::gMax(p);
        const Foam::scalar minPressure = Foam::gMin(p);
        const Foam::scalar avgPressure = Foam::gAverage(p);
        const Foam::scalar tempSpread = maxTl - minTl;

        auto scalarValue = [&](Foam::scalar val, const std::string& unit)
        {
            std::ostringstream valueStream;
            const Foam::scalar absVal = Foam::mag(val);

            if (absVal >= 1e4 || (absVal > Foam::SMALL && absVal <= 1e-3))
            {
                valueStream << std::scientific << std::setprecision(2) << val;
            }
            else
            {
                unsigned int precision = 2;

                if (absVal < 1.0)
                {
                    precision = (absVal < 0.01) ? 4 : 3;
                }

                valueStream << std::fixed << std::setprecision(precision) << val;
            }

            if (!unit.empty())
            {
                valueStream << ' ' << unit;
            }

            return valueStream.str();
        };
        
        const Foam::scalarField& cellVolumes = mesh.V();
        Foam::scalarField alphaVol(alpha1.primitiveField());
        forAll(alphaVol, cellI)
        {
            alphaVol[cellI] *= cellVolumes[cellI];
        }
        Foam::scalar metalVol = Foam::gSum(alphaVol)*1e18;

        static Foam::scalar initialMetalVol = -1.0;
        static Foam::scalar peakMetalVol = -1.0;
        static bool missingStartFieldWarned = false;

        if (initialMetalVol < 0)
        {
            Foam::IOobject alphaInitialIO
            (
                alpha1.name(),
                runTime.timeName(runTime.startTime().value()),
                mesh,
                Foam::IOobject::READ_IF_PRESENT,
                Foam::IOobject::NO_WRITE
            );

            if (alphaInitialIO.typeHeaderOk<Foam::volScalarField>())
            {
                Foam::volScalarField alphaInitial(alphaInitialIO, mesh);
                Foam::scalarField alphaInitialVol(alphaInitial.primitiveField());
                forAll(alphaInitialVol, cellI)
                {
                    alphaInitialVol[cellI] *= cellVolumes[cellI];
                }

                initialMetalVol = Foam::gSum(alphaInitialVol)*1e18;
                peakMetalVol = initialMetalVol;
            }
            else
            {
                // Regression: continue tracking when the start-time directory
                // was purged and the initial field is unavailable.
                initialMetalVol = metalVol;
                peakMetalVol = metalVol;

                if (!missingStartFieldWarned)
                {
                    missingStartFieldWarned = true;

                    if (Foam::Pstream::master())
                    {
                        WarningInFunction
                            << "Start-time field '" << alpha1.name() << "' not found in "
                            << runTime.timeName(runTime.startTime().value())
                            << "; using current field as initial state." << Foam::endl;
                    }
                }
            }
        }

        if (metalVol > peakMetalVol)
        {
            peakMetalVol = metalVol;
        }

        Foam::scalar metalLoss = 0.0;

        if (initialMetalVol > Foam::SMALL)
        {
            metalLoss = (initialMetalVol - metalVol)/initialMetalVol*100.0;
            metalLoss = Foam::max(metalLoss, Foam::scalar(0));
        }

        const Foam::scalarField& alphaInternal = alpha1.primitiveField();
        const Foam::vectorField& UInternal = U.primitiveField();
        const Foam::scalarField& rhoInternal = rho.primitiveField();

        Foam::scalar maxVel = 0.0;
        Foam::scalar weightedVelSum = 0.0;
        Foam::scalar metalVolumeWeight = 0.0;
        Foam::scalar metalMassWeight = 0.0;

        forAll(alphaInternal, cellI)
        {
            if (alphaInternal[cellI] > 0.01)
            {
                const Foam::scalar velMag = Foam::mag(UInternal[cellI]);
                maxVel = Foam::max(maxVel, velMag);
                const Foam::scalar weight = alphaInternal[cellI]*cellVolumes[cellI];
                weightedVelSum += velMag*weight;
                metalVolumeWeight += weight;
                metalMassWeight += weight*rhoInternal[cellI];
            }
        }

        Foam::reduce(maxVel, Foam::maxOp<Foam::scalar>());
        Foam::reduce(weightedVelSum, Foam::sumOp<Foam::scalar>());
        Foam::reduce(metalVolumeWeight, Foam::sumOp<Foam::scalar>());
        Foam::reduce(metalMassWeight, Foam::sumOp<Foam::scalar>());

        Foam::scalar avgVel = 0.0;
        if (metalVolumeWeight > Foam::VSMALL)
        {
            avgVel = weightedVelSum/metalVolumeWeight;
        }
                // ========== ADVANCED DIAGNOSTICS ==========
        // 1. Vapor plume tracking
        Foam::scalar vaporVolume = 0.0;
        Foam::scalar vaporMaxVel = 0.0;
        Foam::scalar vaporAvgVel = 0.0;
        Foam::scalar vaporWeightSum = 0.0;
        Foam::label vaporCells = 0;
        const Foam::scalar alpha2Threshold = 0.99; // Almost pure gas
        const Foam::scalar rhoGasThreshold = 10.0; // High-density gas (plume)

        forAll(alphaInternal, cellI)
        {
            if (alphaInternal[cellI] < (1.0 - alpha2Threshold)) // Gas phase
            {
                const Foam::scalar rhoCell = rho.primitiveField()[cellI];
                // gas temperature: the lattice temperature Tl is held at
                // ambient in gas cells, so it cannot detect a hot plume
                const Foam::scalar TCell = mixture.T().primitiveField()[cellI];

                // Detect high-density/high-temp gas (vapor plume, not ambient)
                if (rhoCell > rhoGasThreshold || TCell > 500.0)
                {
                    vaporCells++;
                    const Foam::scalar cellVol = cellVolumes[cellI];
                    vaporVolume += cellVol;

                    const Foam::scalar velMag = Foam::mag(UInternal[cellI]);
                    vaporMaxVel = Foam::max(vaporMaxVel, velMag);
                    const Foam::scalar weight = rhoCell * cellVol;
                    vaporWeightSum += velMag * weight;
                    vaporAvgVel += weight;
                }
            }
        }

        Foam::reduce(vaporVolume, Foam::sumOp<Foam::scalar>());
        Foam::reduce(vaporMaxVel, Foam::maxOp<Foam::scalar>());
        Foam::reduce(vaporWeightSum, Foam::sumOp<Foam::scalar>());
        Foam::reduce(vaporAvgVel, Foam::sumOp<Foam::scalar>());
        Foam::reduce(vaporCells, Foam::sumOp<Foam::label>());

        if (vaporAvgVel > Foam::VSMALL)
        {
            vaporAvgVel = vaporWeightSum / vaporAvgVel;
        }

        // 2. Interface topology analysis
        Foam::label interfaceCells = 0;
        Foam::scalar interfaceArea = 0.0;
        const Foam::scalar alphaInterfaceMin = 0.01;
        const Foam::scalar alphaInterfaceMax = 0.99;

        forAll(alphaInternal, cellI)
        {
            const Foam::scalar alpha = alphaInternal[cellI];
            if (alpha > alphaInterfaceMin && alpha < alphaInterfaceMax)
            {
                interfaceCells++;
                // Approximate interface area contribution
                interfaceArea += Foam::pow(cellVolumes[cellI], 2.0/3.0);
            }
        }
        Foam::reduce(interfaceCells, Foam::sumOp<Foam::label>());
        Foam::reduce(interfaceArea, Foam::sumOp<Foam::scalar>());

        // 3. Film separation detection
        static Foam::scalar prevMetalVol = metalVol;
        static Foam::scalar prevAvgVel = avgVel;
        static Foam::scalar prevRecoil = maxRecoil;
        static Foam::scalar maxVelSeen = 0.0;
        static Foam::scalar maxRecoilSeen = 0.0;
        static bool separationDetected = false;

        const Foam::scalar dt = runTime.deltaTValue();

        const Foam::scalar metalLossRate = dt > Foam::SMALL ?
            (prevMetalVol - metalVol) / dt : 0.0;

        const Foam::scalar velAccel = dt > Foam::SMALL ?
            (avgVel - prevAvgVel) / dt : 0.0;
            
        const Foam::scalar recoilDropRate = dt > Foam::SMALL ?
            (prevRecoil - maxRecoil) / dt : 0.0;
            
        maxVelSeen = Foam::max(maxVelSeen, avgVel);
        maxRecoilSeen = Foam::max(maxRecoilSeen, maxRecoil);

        // Detect separation: recoil dropping + velocity still high + material loss increasing
        const Foam::scalar recoilDropThreshold = 5e11; // Pa/s, femtosecond LIFT-scale collapse
        const Foam::scalar recoilDropFactor = 0.75;
        const bool recoilCollapsed =
            recoilDropRate > recoilDropThreshold ||
            (maxRecoil < recoilDropFactor * prevRecoil);

        if
        (
            !separationDetected
         && maxRecoilSeen > 1e7
         && maxRecoil < 0.5 * maxRecoilSeen
         && avgVel > 50.0
         && recoilCollapsed
        )
        {
            separationDetected = true;
            if (Foam::Pstream::master())
            {
                Info<< "\n"
                    << "╔═══════════════════════════════════════════════════════════════════╗\n"
                    << "║                                                                   ║\n"
                    << "║  🚀🚀🚀  FILM SEPARATION EVENT DETECTED!  🚀🚀🚀                  ║\n"
                    << "║                                                                   ║\n"
                    << "║  Time: " << t*1e12 << " ps                                             ║\n"
                    << "║  Film velocity: " << avgVel << " m/s                                     ║\n"
                    << "║  Recoil pressure drop: " << (1.0 - maxRecoil/maxRecoilSeen)*100.0 << " %                              ║\n"
                    << "║                                                                   ║\n"
                    << "║  Film has detached from donor substrate!                         ║\n"
                    << "║  Now tracking ballistic transfer phase...                        ║\n"
                    << "║                                                                   ║\n"
                    << "╚═══════════════════════════════════════════════════════════════════╝\n"
                    << Foam::endl;
            }
        }

        // 4. Velocity field decomposition
        Foam::scalar velocityStdDev = 0.0;
        Foam::scalar turbulentKE = 0.0;

        if (metalVolumeWeight > Foam::VSMALL)
        {
            // mass-weighted mean velocity vector of the metal
            Foam::vector Umean(Foam::Zero);
            Foam::scalar massSum = 0.0;
            forAll(alphaInternal, cellI)
            {
                if (alphaInternal[cellI] > 0.01)
                {
                    const Foam::scalar m =
                        rho.primitiveField()[cellI]*alphaInternal[cellI]*cellVolumes[cellI];
                    Umean += m*UInternal[cellI];
                    massSum += m;
                }
            }
            Foam::reduce(Umean, Foam::sumOp<Foam::vector>());
            Foam::reduce(massSum, Foam::sumOp<Foam::scalar>());
            Umean /= Foam::max(massSum, Foam::VSMALL);

            forAll(alphaInternal, cellI)
            {
                if (alphaInternal[cellI] > 0.01)
                {
                    const Foam::scalar velMag = Foam::mag(UInternal[cellI]);
                    const Foam::scalar weight = alphaInternal[cellI] * cellVolumes[cellI];
                    const Foam::scalar deviation = velMag - avgVel;
                    velocityStdDev += weight * deviation * deviation;

                    // kinetic energy of the deviation from the mean velocity
                    // (a fluctuation energy; not turbulence, the flow is laminar)
                    turbulentKE += 0.5 * rho.primitiveField()[cellI] *
                        alphaInternal[cellI] * cellVolumes[cellI] *
                        Foam::magSqr(UInternal[cellI] - Umean);
                }
            }

            Foam::reduce(velocityStdDev, Foam::sumOp<Foam::scalar>());
            Foam::reduce(turbulentKE, Foam::sumOp<Foam::scalar>());
            velocityStdDev = Foam::sqrt(velocityStdDev / metalVolumeWeight);
        }

        // 5. Time-to-ejection estimation
        Foam::scalar timeToEjection = -1.0;
        Foam::scalar predictedEjectionVel = -1.0;

        const Foam::scalar ejectionVelThreshold = 100.0; // m/s bulk velocity
        const Foam::scalar criticalRecoil = 1e7; // 10 MPa minimum for ejection

        if (!separationDetected && maxRecoil > criticalRecoil && velAccel > 1e10)
        {
            // Simple linear extrapolation
            const Foam::scalar velToGo = ejectionVelThreshold - avgVel;
            if (velToGo > 0 && velAccel > 0)
            {
                timeToEjection = velToGo / velAccel;
                predictedEjectionVel = avgVel + velAccel * timeToEjection;
            }
        }
        // 6. Energy partitioning
        // Kinetic energy uses the metal MASS (alpha*rho*V); the previous
        // volume-based weight was dimensionally wrong.  The absorbed laser
        // energy is integrated in time instead of the (power*t) shortcut.
        const Foam::scalar kineticEnergyMetal = 0.5*metalMassWeight*avgVel*avgVel;
        static Foam::scalar cumulativeAbsorbedLaserEnergy = 0.0;
        cumulativeAbsorbedLaserEnergy += laserPowerMetal*dt;
        const Foam::scalar totalLaserEnergy = cumulativeAbsorbedLaserEnergy;
        const Foam::scalar kineticEfficiency = totalLaserEnergy > Foam::SMALL ?
            (kineticEnergyMetal / totalLaserEnergy) * 100.0 : 0.0;

        // 7. Shock wave detection
        Foam::scalar maxPressureGradient = 0.0;
        const Foam::vectorField gradP = fvc::grad(p_rgh + rho*gh)().primitiveField();
        
        forAll(gradP, cellI)
        {
            maxPressureGradient = Foam::max(maxPressureGradient, Foam::mag(gradP[cellI]));
        }
        Foam::reduce(maxPressureGradient, Foam::maxOp<Foam::scalar>());
        const bool shockWavePresent = maxPressureGradient > 1e15; // Pa/m
        
        // 8. Event notifications
        static bool ejectionPhaseReported = false;
        static bool highVelocityReported = false;
        static bool shockReported = false;

        if (!ejectionPhaseReported && avgVel > ejectionVelThreshold && Foam::Pstream::master())
        {
            ejectionPhaseReported = true;
            Info<< "\n⚡ MILESTONE: Film velocity exceeds ejection threshold ("
                << ejectionVelThreshold << " m/s) at t=" << t*1e12 << " ps\n" << Foam::endl;
        }

        if (!highVelocityReported && avgVel > 500.0 && Foam::Pstream::master())
        {
            highVelocityReported = true;
            Info<< "\n⚡ MILESTONE: High-velocity regime reached (>500 m/s) at t="
                << t*1e12 << " ps\n" << Foam::endl;
        }
        if (!shockReported && shockWavePresent && Foam::Pstream::master())
        {
            shockReported = true;
            Info<< "\n⚡ ALERT: Shock wave detected (∇p = "
                << maxPressureGradient/1e9 << " GPa/m) at t=" << t*1e12 << " ps\n" << Foam::endl;
        }

        prevMetalVol = metalVol;
        prevAvgVel = avgVel;
        prevRecoil = maxRecoil;
        // ========== END ADVANCED DIAGNOSTICS ==========
        if (Foam::Pstream::master())
        {
            Info<< "══════ LIFT STATE SNAPSHOT ══════" << Foam::nl
                << "Time: " << t*1e12 << " ps" << Foam::nl
                << "Temperatures [K]:" << Foam::nl
                << "  max(Te): " << maxTe << Foam::nl
                << "  max(Tl): " << maxTl << Foam::nl
                << "  min(Tl): " << minTl << Foam::nl
                << "  avg(Tl): " << avgTl << Foam::nl
                << "Pressure [MPa]:" << Foam::nl
                << "  min(p): " << minPressure/1e6 << Foam::nl
                << "  avg(p): " << avgPressure/1e6 << Foam::nl
                << "  max(p): " << maxPressure/1e6 << Foam::nl
                << "Velocity [m/s]:" << Foam::nl
                << "  max(|U|): " << maxVel << Foam::nl
                << "  avg(|U|) (metal): " << avgVel << Foam::nl
                << "Recoil pressure [MPa]:" << Foam::nl
                << "  min: " << minRecoil/1e6 << Foam::nl
                << "  max: " << maxRecoil/1e6 << Foam::nl
                << "Laser coupling:" << Foam::nl
                << "  Peak volumetric source: " << peakQLaser << " W/m^3" << Foam::nl
                << "  Metal-absorbed power: " << laserPowerMetal << " W" << Foam::nl
                << "Metal volume: " << metalVol << " µm³" << Foam::nl
                << "Metal loss: " << metalLoss << " %" << Foam::nl
                << "════════════════════════════════" << Foam::endl;
        }
        static Foam::label currentPhase = 0;
        static bool phaseReported[17] = {};
        static bool initialised = false;
        static bool heatingObserved = false;
        static bool latticeExceededAmbient = false;

        // Thresholds of the progress labels below. They only choose the
        // text printed in the log and the "phase" column of the CSV file;
        // nothing in the solution depends on them.
        const Foam::scalar trkLaserOnQ = 1e6;       // [W/m3] laser counted as on
        const Foam::scalar trkHeatedT = 500;        // [K] "heated" / "near ambient"
        const Foam::scalar trkFirstHeatT = 320;     // [K] first sign of heating
        const Foam::scalar trkHotT = 5000;          // [K] "hot and high pressure"
        const Foam::scalar trkHighP = 1e7;          // [Pa] high pressure / recoil
        const Foam::scalar trkEjectU = 10;          // [m/s] "ejecting"
        const Foam::scalar trkAccelU = 100;         // [m/s] "accelerating"
        const Foam::scalar trkTransferLoss = 2.0;   // metal loss for "transfer"
        const Foam::scalar trkCoolT = 3000;         // [K] "cooling" below this ...
        const Foam::scalar trkCoolTime = 5e-11;     // [s] ... and after this time
        const Foam::scalar trkStableSpread = 200;   // [K] "thermally stable"

        const bool laserActive = (peakQLaser > trkLaserOnQ);
        const bool electronHeated = (maxTe > trkHeatedT);
        const bool latticeHeating = (maxTl > trkHeatedT);
        // "approaching melt": above 77 % of the melting temperature
        // (1500 K for the 1941 K of titanium, the former fixed value)
        const bool approachingMelt = (maxTl > 0.773*mixture.T_melt());
        // phase thresholds from the model inputs (were hard-coded 1941/3560 K)
        const Foam::scalar TmeltTrack = mixture.T_melt();
        const Foam::scalar TvapTrack = mixture.T_vapor();
        const bool melting = (maxTl > TmeltTrack);
        const bool vaporizing = (maxTl > TvapTrack);
        const bool plasmaConditions = (maxTl > trkHotT && maxPressure > trkHighP);
        const bool recoilSignificant = (maxRecoil > trkHighP);
        const bool ejecting = (maxVel > trkEjectU);
        const bool accelerating = (maxVel > trkAccelU);
        const bool significantTransfer = (metalLoss > trkTransferLoss);

        if (!heatingObserved && (electronHeated || maxTl > trkFirstHeatT))
        {
            heatingObserved = true;
        }

        if (!latticeExceededAmbient && maxTl > trkHeatedT)
        {
            latticeExceededAmbient = true;
        }

        const bool coolingStarted = (maxTl < trkCoolT && t > trkCoolTime);
        const bool belowVapor = (maxTl < TvapTrack);
        const bool belowMelt = (maxTl < TmeltTrack);
        const bool nearAmbient = (heatingObserved && latticeExceededAmbient && coolingStarted && maxTl < trkHeatedT);
        const bool thermallyStable = (nearAmbient && tempSpread < trkStableSpread);

        Foam::label detectedPhase = 0;

        if (laserActive) detectedPhase = Foam::max(detectedPhase, Foam::label(1));
        if (electronHeated) detectedPhase = Foam::max(detectedPhase, Foam::label(2));
        if (latticeHeating) detectedPhase = Foam::max(detectedPhase, Foam::label(3));
        if (approachingMelt) detectedPhase = Foam::max(detectedPhase, Foam::label(4));
        if (melting) detectedPhase = Foam::max(detectedPhase, Foam::label(5));
        if (vaporizing) detectedPhase = Foam::max(detectedPhase, Foam::label(6));
        if (plasmaConditions) detectedPhase = Foam::max(detectedPhase, Foam::label(7));
        if (recoilSignificant) detectedPhase = Foam::max(detectedPhase, Foam::label(8));
        if (ejecting) detectedPhase = Foam::max(detectedPhase, Foam::label(9));
        if (accelerating) detectedPhase = Foam::max(detectedPhase, Foam::label(10));
        if (significantTransfer) detectedPhase = Foam::max(detectedPhase, Foam::label(11));
        if (coolingStarted) detectedPhase = Foam::max(detectedPhase, Foam::label(12));
        if (belowVapor && coolingStarted) detectedPhase = Foam::max(detectedPhase, Foam::label(13));
        if (belowMelt && coolingStarted) detectedPhase = Foam::max(detectedPhase, Foam::label(14));
        if (nearAmbient) detectedPhase = Foam::max(detectedPhase, Foam::label(15));
        if (thermallyStable && nearAmbient) detectedPhase = Foam::max(detectedPhase, Foam::label(16));

        detectedPhase = Foam::max(detectedPhase, currentPhase);

        if (!initialised)
        {
            currentPhase = detectedPhase;
            for (Foam::label i = 0; i <= currentPhase && i < 17; ++i)
            {
                phaseReported[i] = true;
            }
            initialised = true;
        }

        if (detectedPhase > currentPhase)
        {
            for (Foam::label phase = currentPhase + 1; phase <= detectedPhase && phase < 17; ++phase)
            {
                currentPhase = phase;
                if (phaseReported[currentPhase])
                {
                    continue;
                }

                phaseReported[currentPhase] = true;

                if (Foam::Pstream::master())
                {
                    Info<< '\n' << std::string(70, '=') << Foam::nl;

                    switch (currentPhase)
                    {
                        case 1:
                            Info<< ">>> PHASE 1: LASER ACTIVATION" << Foam::nl
                                << "    Laser power: " << scalarValue(laserPowerMetal, "W") << Foam::nl
                                << "    Peak volumetric source: " << scalarValue(peakQLaser, "W/m³") << Foam::endl;
                            break;
                        case 2:
                            Info<< ">>> PHASE 2: ELECTRON ABSORPTION" << Foam::nl
                                << "    Electron temp: " << maxTe << " K" << Foam::nl
                                << "    Lattice temp: " << maxTl << " K" << Foam::endl;
                            break;
                        case 3:
                            Info<< ">>> PHASE 3: LATTICE HEATING" << Foam::nl
                                << "    Lattice temp: " << maxTl << " K" << Foam::nl
                                << "    Heating rate active" << Foam::endl;
                            break;
                        case 4:
                            Info<< ">>> PHASE 4: APPROACHING MELT" << Foam::nl
                                << "    Lattice temp: " << maxTl << " K" << Foam::nl
                                << "    Near melting point (" << TmeltTrack << " K)" << Foam::endl;
                            break;
                        case 5:
                            Info<< ">>> PHASE 5: MELTING" << Foam::nl
                                << "    Lattice temp: " << maxTl << " K" << Foam::nl
                                << "    Phase change: solid → liquid" << Foam::endl;
                            break;
                        case 6:
                            Info<< ">>> PHASE 6: VAPORIZATION" << Foam::nl
                                << "    Lattice temp: " << maxTl << " K" << Foam::nl
                                << "    Phase change: liquid → vapor" << Foam::endl;
                            break;
                        case 7:
                            Info<< ">>> PHASE 7: HOT AND HIGH PRESSURE (T > 5 kK, p > 10 MPa)" << Foam::nl
                                << "    Lattice temp: " << maxTl << " K" << Foam::nl
                                << "    Pressure: " << maxPressure/1e6 << " MPa" << Foam::nl
                                << "    (label only: the plasma model is not active)" << Foam::endl;
                            break;
                        case 8:
                            Info<< ">>> PHASE 8: RECOIL PRESSURE" << Foam::nl
                                << "    Recoil: " << maxRecoil/1e6 << " MPa" << Foam::nl
                                << "    Momentum transfer initiated" << Foam::endl;
                            break;
                        case 9:
                            Info<< ">>> PHASE 9: EJECTION START" << Foam::nl
                                << "    Max velocity: " << maxVel << " m/s" << Foam::nl
                                << "    Metal loss: " << metalLoss << "%" << Foam::endl;
                            break;
                        case 10:
                            Info<< ">>> PHASE 10: ACCELERATION" << Foam::nl
                                << "    Max velocity: " << maxVel << " m/s" << Foam::nl
                                << "    Rapid momentum transfer" << Foam::endl;
                            break;
                        case 11:
                            Info<< ">>> PHASE 11: MATERIAL TRANSFER" << Foam::nl
                                << "    Metal loss: " << metalLoss << "%" << Foam::nl
                                << "    Droplet formation" << Foam::endl;
                            break;
                        case 12:
                            Info<< ">>> PHASE 12: COOLING START" << Foam::nl
                                << "    Max temp: " << maxTl << " K" << Foam::nl
                                << "    Thermal decay initiated" << Foam::endl;
                            break;
                        case 13:
                            Info<< ">>> PHASE 13: BELOW VAPORIZATION" << Foam::nl
                                << "    Max temp: " << maxTl << " K" << Foam::nl
                                << "    Condensation occurring" << Foam::endl;
                            break;
                        case 14:
                            Info<< ">>> PHASE 14: BELOW THE MELTING TEMPERATURE" << Foam::nl
                                << "    Max temp: " << maxTl << " K" << Foam::nl
                                << "    (label only: the model has no solid phase)" << Foam::endl;
                            break;
                        case 15:
                            Info<< ">>> PHASE 15: NEAR AMBIENT" << Foam::nl
                                << "    Max temp: " << maxTl << " K" << Foam::nl
                                << "    Approaching equilibrium" << Foam::endl;
                            break;
                        case 16:
                            Info<< ">>> PHASE 16: THERMAL EQUILIBRIUM" << Foam::nl
                                << "    Temp spread: " << tempSpread << " K" << Foam::nl
                                << "    LIFT PROCESS COMPLETE" << Foam::endl;
                            break;
                        default:
                            break;
                    }

                    Info<< "    Time: " << t*1e12 << " ps" << Foam::nl;
                    Info<< std::string(70, '=') << "\n" << Foam::endl;
                }
            }
        }

        static Foam::label reportCounter = 0;
        ++reportCounter;

        if
        (
            (reportCounter == 1 || reportCounter % 10 == 0)
         && Foam::Pstream::master()
        )

        {
            Foam::word phaseName("UNKNOWN");
            switch (currentPhase)
            {
                case 0: phaseName = "IDLE"; break;
                case 1: phaseName = "LASER_ACTIVE"; break;
                case 2: phaseName = "ABSORPTION"; break;
                case 3: phaseName = "HEATING"; break;
                case 4: phaseName = "PRE-MELT"; break;
                case 5: phaseName = "MELTING"; break;
                case 6: phaseName = "VAPORIZING"; break;
                case 7: phaseName = "HOT_HIGH_PRESSURE"; break;
                case 8: phaseName = "RECOIL"; break;
                case 9: phaseName = "EJECTION"; break;
                case 10: phaseName = "ACCELERATION"; break;
                case 11: phaseName = "TRANSFER"; break;
                case 12: phaseName = "COOLING"; break;
                case 13: phaseName = "CONDENSING"; break;
                case 14: phaseName = "BELOW_MELT"; break;
                case 15: phaseName = "NEAR_AMBIENT"; break;
                case 16: phaseName = "EQUILIBRIUM"; break;
            }

            Foam::scalar progressIndex = Foam::scalar(currentPhase);

            if (currentPhase == 3)
            {
                const Foam::scalar heatingStart = 500.0;
                const Foam::scalar heatingTarget = 1500.0;

                if (heatingTarget > heatingStart)
                {
                    Foam::scalar heatingFraction = (maxTl - heatingStart)/(heatingTarget - heatingStart);
                    heatingFraction = Foam::max(Foam::scalar(0), Foam::min(heatingFraction, Foam::scalar(0.999)));
                    progressIndex = Foam::scalar(currentPhase) + heatingFraction;
                }
            }

             const Foam::scalar progress = Foam::min(progressIndex/16.0*100.0, Foam::scalar(100));

            const int frameWidth = 80;
            const int innerWidth = frameWidth - 2;
            const int labelWidth = 30;
            const int valueWidth = innerWidth - labelWidth - 2;

            auto centeredLine = [&](const std::string& text)
            {
                const std::size_t textLen = text.size();
                const int paddingTotal = innerWidth - static_cast<int>(textLen);
                const int paddingLeft = Foam::max(paddingTotal/2, 0);
                const int paddingRight = Foam::max(paddingTotal - paddingLeft, 0);
                Info<< "║" << std::string(paddingLeft, ' ')
                    << text
                    << std::string(paddingRight, ' ') << "║" << Foam::nl;
            };

            auto formattedRow = [&](const std::string& label, const std::string& value)
            {
                std::ostringstream rowStream;
                rowStream << "║ "
                          << std::left << std::setw(labelWidth) << label
                          << std::right << std::setw(valueWidth) << value
                          << " ║";
                Info<< rowStream.str() << Foam::nl;
            };

            // Enhanced progress bar
            auto progressBar = [&](Foam::scalar pct)
            {
                const int barWidth = 50;
                const int filled = static_cast<int>(pct / 100.0 * barWidth);
                std::string bar = "[";
                for (int i = 0; i < barWidth; ++i)
                {
                    if (i < filled) bar += "█";
                    else if (i == filled) bar += "▌";
                    else bar += "░";
                }
                bar += "]";
                // Format progress percentage
                std::ostringstream pctStr;
                pctStr << std::fixed << std::setprecision(1) << pct << "%";

                // Pad to ensure alignment
                while (bar.length() + pctStr.str().length() < 56)
                {
                    bar += " ";
                }
                bar += pctStr.str();
                return bar;
            };

            Info<< "\n╔════════════════════════════════════════════════════════════════════════════════╗" << Foam::nl;
            centeredLine("⚡ ADVANCED LIFT PROCESS STATUS ⚡");
            Info<< "╠════════════════════════════════════════════════════════════════════════════════╣" << Foam::nl;
            formattedRow("Phase:", std::string(phaseName));
            formattedRow("Time:", scalarValue(t*1e12, "ps"));
            Info<< "║ Progress: " << progressBar(progress) << " ║" << Foam::nl;
            // Separation status indicator
            if (separationDetected)
            {
                Info<< "║ " << std::string(76, ' ') << " ║" << Foam::nl;
                centeredLine("🚀 *** FILM SEPARATION DETECTED *** 🚀");
            }

            Info<< "╠════════════════════════════════════════════════════════════════════════════════╣" << Foam::nl;
            centeredLine("🌡️  THERMAL DIAGNOSTICS");
            formattedRow("Electron temp (max):", scalarValue(maxTe, "K"));
            formattedRow("Lattice temp (max):", scalarValue(maxTl, "K"));
            formattedRow("Lattice temp (avg):", scalarValue(avgTl, "K"));
            formattedRow("Temperature spread:", scalarValue(tempSpread, "K"));

            Info<< "╠════════════════════════════════════════════════════════════════════════════════╣" << Foam::nl;
            centeredLine("💨 PRESSURE & DYNAMICS");
            formattedRow("Max pressure:", scalarValue(maxPressure/1e6, "MPa"));
            formattedRow("Recoil pressure:", scalarValue(maxRecoil/1e6, "MPa"));
            formattedRow("Peak recoil seen:", scalarValue(maxRecoilSeen/1e6, "MPa"));
            formattedRow("Pressure gradient:", scalarValue(maxPressureGradient/1e9, "GPa/m"));
            if (shockWavePresent)
            {
                formattedRow("Shock wave:", "DETECTED");
            }

            Info<< "╠════════════════════════════════════════════════════════════════════════════════╣" << Foam::nl;
            centeredLine("🎯 METAL FILM STATUS");
            formattedRow("Volume:", scalarValue(metalVol, "µm³"));
            formattedRow("Volume loss:", scalarValue(metalLoss, "%"));
            formattedRow("Loss rate:", scalarValue(metalLossRate*1e18, "µm³/s"));
            formattedRow("Interface cells:", std::to_string(interfaceCells));
            formattedRow("Interface area:", scalarValue(interfaceArea*1e12, "µm²"));

            Info<< "╠════════════════════════════════════════════════════════════════════════════════╣" << Foam::nl;
            centeredLine("⚡ VELOCITY ANALYSIS");
            formattedRow("Film velocity (avg):", scalarValue(avgVel, "m/s"));
            formattedRow("Film velocity (max):", scalarValue(maxVel, "m/s"));
            formattedRow("Velocity std dev:", scalarValue(velocityStdDev, "m/s"));
            formattedRow("Acceleration:", scalarValue(velAccel/1e12, "km/s²"));
            formattedRow("Fluctuation KE:", scalarValue(turbulentKE*1e9, "nJ"));

            Info<< "╠════════════════════════════════════════════════════════════════════════════════╣" << Foam::nl;
            centeredLine("☁️  VAPOR PLUME TRACKING");
            formattedRow("Plume volume:", scalarValue(vaporVolume*1e18, "µm³"));
            formattedRow("Plume cells:", std::to_string(vaporCells));
            formattedRow("Plume velocity (avg):", scalarValue(vaporAvgVel, "m/s"));
            formattedRow("Plume velocity (max):", scalarValue(vaporMaxVel, "m/s"));

            Info<< "╠════════════════════════════════════════════════════════════════════════════════╣" << Foam::nl;
            centeredLine("⚡ ENERGY PARTITIONING");
            formattedRow("Laser power (current):", scalarValue(laserPowerMetal, "W"));
            formattedRow("Peak source:", scalarValue(peakQLaser/1e12, "TW/m³"));
            formattedRow("Metal kinetic energy:", scalarValue(kineticEnergyMetal*1e9, "nJ"));
            formattedRow("Laser→kinetic eff:", scalarValue(kineticEfficiency, "%"));

            if (timeToEjection > 0 && !separationDetected)
            {
                Info<< "╠════════════════════════════════════════════════════════════════════════════════╣" << Foam::nl;
                centeredLine("🔮 EJECTION PREDICTION");
                formattedRow("Est. time to ejection:", scalarValue(timeToEjection*1e12, "ps"));
                formattedRow("Predicted ejection vel:", scalarValue(predictedEjectionVel, "m/s"));
                formattedRow("Time at ejection:", scalarValue((t + timeToEjection)*1e12, "ps"));
            }
            Info<< "╚════════════════════════════════════════════════════════════════════════════════╝" << Foam::nl;

            if (maxTl > 15000)
            {
                Info<< "⚠  WARNING: Temperature exceeds physical limits!" << Foam::endl;
            }
            const Foam::dictionary solverCoeffs = compInterFoamCoeffsDict(mesh);
            Foam::scalar realismLimit = solverCoeffs.lookupOrDefault<Foam::scalar>
            (
                "maxReasonableVelocity",
                0.0
            );

            if (realismLimit <= Foam::SMALL)
            {
                realismLimit = 5000.0;
            }

            if (maxVel > realismLimit)
            {
                Info<< "⚠  WARNING: Velocity exceeds realistic LIFT range!" << Foam::nl
                    << "       Limit: " << realismLimit << " m/s" << Foam::nl
                    << "       Observed: " << maxVel << " m/s" << Foam::nl;

                const Foam::scalar rhoLiquid = mixture.rho1().value();
                Foam::scalar recoilDrivenSpeed = 0.0;

                if (rhoLiquid > Foam::SMALL && maxRecoil > 0)
                {
                    recoilDrivenSpeed = Foam::sqrt(2.0*maxRecoil/rhoLiquid);
                }

                Info<< "       Max recoil pressure: " << maxRecoil/1e6 << " MPa" << Foam::nl;

                if (recoilDrivenSpeed > 0)
                {
                    Info<< "       Ideal recoil jet speed sqrt(2*deltaP/rho): "
                        << recoilDrivenSpeed << " m/s" << Foam::nl;
                }

                Info<< "       Time step: " << runTime.deltaTValue() << " s" << Foam::nl
                    << "       Tl spread: " << tempSpread << " K" << Foam::endl;
            }
            if (metalLoss > 50)
            {
                Info<< "⚠  WARNING: Excessive material loss!" << Foam::endl;
            }
            if (currentPhase < 5 && t > 1e-10)
            {
                Info<< "⚠  WARNING: Process too slow - check laser parameters!" << Foam::endl;
            }

            Info<< Foam::endl;
        }

        static Foam::label csvCounter = 0;
        ++csvCounter;

        // Log every timestep for complete simulation data
        if (Foam::Pstream::master())
        {
            // write the header only into a new file (a restart appends)
            // in the case directory (was relative to the directory the
            // solver was started from, which differs with -case)
            const Foam::fileName csvPath
            (
                runTime.globalPath()/"liftProcessTracking.csv"
            );
            static bool headerWritten = Foam::isFile(csvPath);

            Foam::OFstream csvFile
            (
                csvPath,
                Foam::IOstreamOption::ASCII,
                Foam::IOstreamOption::UNCOMPRESSED,
                Foam::IOstreamOption::APPEND
            );

            if (!headerWritten)
            {
               // Output data columns (32)

                csvFile << "time_ps,phase,phase_num,progress_pct,"
                        << "Te_max_K,Tl_max_K,Tl_avg_K,Tl_spread_K,"
                        << "P_max_MPa,recoil_MPa,recoil_max_seen_MPa,"
                        << "metal_vol_um3,metal_loss_pct,metal_loss_rate_um3s,"
                        << "vel_max_ms,vel_avg_ms,vel_stddev_ms,accel_kms2,"
                        << "interface_cells,interface_area_um2,"
                        << "vapor_vol_um3,vapor_cells,vapor_vel_avg_ms,vapor_vel_max_ms,"
                        << "fluctuation_KE_nJ,kinetic_eff_pct,"
                        << "pressure_grad_GPam,shock_present,"
                        << "separation_detected,time_to_ejection_ps,"
                        << "laserPower_W,peakQLaser_TWm3,"
                        // Laser properties (9)
                        << "input_pulseEnergy_J,input_pulseWidth_s,input_wavelength_m,"
                        << "input_spotSize_m,input_absorptionCoeff_per_m,input_reflectivity,"
                        << "input_focus_x_m,input_focus_y_m,input_focus_z_m,"
                        // Solver settings (6)
                        << "input_maxCo,input_maxAlphaCo,input_maxThermalCourant,"
                        << "input_maxDi,input_thermalFluxRelax,input_adjustTimeStep,"
                        // Time stepping (4)
                        << "input_deltaT_s,input_maxDeltaT_s,input_minDeltaT_s,input_endTime_s,"
                        // Laser timing (2)
                        << "input_laserStartTime_s,input_laserEndTime_s,"
                        // Phase change (10)
                        << "input_Tvap_K,input_Tsol_K,input_evaporationCoeff,"
                        << "input_hf_Jkg,input_gasConstant_JkgK,input_p_ref_Pa,"
                        << "input_relaxationTime_s,input_maxSource_Wm3,"
                        << "input_alphaMin,input_metalFractionCutoff,"
                        // Two-temperature (6)
                        << "input_Cl_Jm3K,input_De_m2s,input_Ce_coeff_Jm3K2,"
                        << "input_maxTe_K,input_maxTl_K,input_minTe_K,"
                        // Advanced interface (3)
                        << "input_momentumAccommodationCoeff,input_stickingCoeff,input_recoilMax_Pa,"
                        // Material properties (4)
                        << "input_metal_Cp_JkgK,input_metal_mu_Pas,"
                        << "input_metal_molWeight_kgkmol,input_metal_rho0_kgm3,"
                        // Mesh/Domain (4)
                        << "input_totalCells,input_domainVolume_m3,"
                        << "input_minCellVolume_m3,input_maxCellVolume_m3"
                        << Foam::endl;
                headerWritten = true;
            }

            Foam::word phaseName("UNKNOWN");
            switch (currentPhase)
            {
                case 0: phaseName = "IDLE"; break;
                case 1: phaseName = "LASER_ACTIVE"; break;
                case 2: phaseName = "ABSORPTION"; break;
                case 3: phaseName = "HEATING"; break;
                case 4: phaseName = "PRE_MELT"; break;
                case 5: phaseName = "MELTING"; break;
                case 6: phaseName = "VAPORIZING"; break;
                case 7: phaseName = "HOT_HIGH_PRESSURE"; break;
                case 8: phaseName = "RECOIL"; break;
                case 9: phaseName = "EJECTION"; break;
                case 10: phaseName = "ACCELERATION"; break;
                case 11: phaseName = "TRANSFER"; break;
                case 12: phaseName = "COOLING"; break;
                case 13: phaseName = "CONDENSING"; break;
                case 14: phaseName = "BELOW_MELT"; break;
                case 15: phaseName = "NEAR_AMBIENT"; break;
                case 16: phaseName = "EQUILIBRIUM"; break;
            }

            Foam::scalar progressIndex = Foam::scalar(currentPhase);

            if (currentPhase == 3)
            {
                const Foam::scalar heatingStart = 500.0;
                const Foam::scalar heatingTarget = 1500.0;

                if (heatingTarget > heatingStart)
                {
                    Foam::scalar heatingFraction = (maxTl - heatingStart)/(heatingTarget - heatingStart);
                    heatingFraction = Foam::max(Foam::scalar(0), Foam::min(heatingFraction, Foam::scalar(0.999)));
                    progressIndex = Foam::scalar(currentPhase) + heatingFraction;
                }
            }

            const Foam::scalar progress = Foam::min(progressIndex/16.0*100.0, Foam::scalar(100));

            csvFile << t*1e12 << ","
                    << phaseName << ","
                    << currentPhase << ","
                    << progress << ","
                    << maxTe << ","
                    << maxTl << ","
                    << avgTl << ","
                    << tempSpread << ","
                    << maxPressure/1e6 << ","
                    << maxRecoil/1e6 << ","
                    << maxRecoilSeen/1e6 << ","
                    << metalVol << ","
                    << metalLoss << ","
                    << metalLossRate*1e18 << ","
                    << maxVel << ","
                    << avgVel << ","
                    << velocityStdDev << ","
                    << velAccel/1e12 << ","
                    << interfaceCells << ","
                    << interfaceArea*1e12 << ","
                    << vaporVolume*1e18 << ","
                    << vaporCells << ","
                    << vaporAvgVel << ","
                    << vaporMaxVel << ","
                    << turbulentKE*1e9 << ","
                    << kineticEfficiency << ","
                    << maxPressureGradient/1e9 << ","
                    << (shockWavePresent ? 1 : 0) << ","
                    << (separationDetected ? 1 : 0) << ","
                    << (timeToEjection > 0 ? timeToEjection*1e12 : -1) << ","
                    << laserPowerMetal << ","
                    << peakQLaser/1e12 << ","
                    // Laser properties (9)
                    << input_pulseEnergy << ","
                    << input_pulseWidth << ","
                    << input_wavelength << ","
                    << input_spotSize << ","
                    << input_absorptionCoeff << ","
                    << input_reflectivity << ","
                    << input_focus_x << ","
                    << input_focus_y << ","
                    << input_focus_z << ","
                    // Solver settings (6)
                    << input_maxCo << ","
                    << input_maxAlphaCo << ","
                    << input_maxThermalCourant << ","
                    << input_maxDi << ","
                    << input_thermalFluxRelax << ","
                    << input_adjustTimeStep << ","
                    // Time stepping (4)
                    << input_deltaT << ","
                    << input_maxDeltaT << ","
                    << input_minDeltaT << ","
                    << input_endTime << ","
                    // Laser timing (2)
                    << input_laserStartTime << ","
                    << input_laserEndTime << ","
                    // Phase change (10)
                    << input_Tvap << ","
                    << input_Tsol << ","
                    << input_evaporationCoeff << ","
                    << input_hf << ","
                    << input_gasConstant << ","
                    << input_p_ref << ","
                    << input_relaxationTime << ","
                    << input_maxSource << ","
                    << input_alphaMin << ","
                    << input_metalFractionCutoff << ","
                    // Two-temperature (6)
                    << input_Cl << ","
                    << input_De << ","
                    << input_Ce_coeff << ","
                    << input_maxTe << ","
                    << input_maxTl << ","
                    << input_minTe << ","
                    // Advanced interface (3)
                    << input_momentumAccommodationCoeff << ","
                    << input_stickingCoeff << ","
                    << input_recoilMax << ","
                    // Material properties (4)
                    << input_metal_Cp << ","
                    << input_metal_mu << ","
                    << input_metal_molWeight << ","
                    << input_metal_rho0 << ","
                    // Mesh/Domain (4)
                    << input_totalCells << ","
                    << input_domainVolume << ","
                    << input_minCellVolume << ","
                    << input_maxCellVolume << Foam::endl;
        }
        pTmp.clear();
    }
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Solver for two compressible, non-isothermal immiscible fluids"
        " using VOF phase-fraction based interface capturing."
        " Extended with LIFT (Laser-Induced Forward Transfer) models."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createTimeControls.H" 
    #ifndef CREATE_FIELDS_DONE
    #include "createFields.H"
    #define CREATE_FIELDS_DONE
    #endif

    const volScalarField& phaseChangeSource = mixture.phaseChangeSource();

    // Explosive boiling of the superheated glass-side layer: marking (field
    // explosiveLayer) and conversion into vapour of the trapped-vapour
    // pocket, with its latent heat (field explosiveBoilingMassSource). Needs
    // the glass-side surface test of the advanced interface capturing.
    explosiveBoiling explosive(mesh, runTime.controlDict());
    if (explosive.enabled() && !pInterfaceCapturing.valid())
    {
        FatalErrorInFunction
            << "explosiveBoiling.enabled needs the advanced interface "
            << "capturing (useAdvancedInterfaceCapturing true): the layer "
            << "starts at its glass-side surface cells" << exit(FatalError);
    }
    if (explosive.enabled())
    {
        // the latent heat L(T) needs T_c: stop now, not at the first layer
        (void)mixture.criticalTemperature();
    }
    
    // Reference to psi fields (needed for compressibility)
    #ifndef NDEBUG
    const volScalarField& psi1 = mixture.thermo1().psi();
    const volScalarField& psi2 = mixture.thermo2().psi();
    // Silence unused variable warnings in debug mode
    (void)psi1;
    (void)psi2;
    #endif

    #include "readTimeControls.H"
    #include "CourantNo.H"
    #include "setInitialDeltaT.H"
    // Instantiate PIMPLE control for pressure-velocity coupling
    pimpleControl pimple(mesh);

    const Foam::Switch enableLiftProcessTracker
    (
        runTime.controlDict().lookupOrDefault<Foam::Switch>
        (
            "enableLiftProcessTracker",
            true
        )
    );

    if (Foam::Pstream::master())
    {
        Info<< "Lift process tracker "
            << (enableLiftProcessTracker ? "enabled" : "disabled")
            << " (enableLiftProcessTracker in controlDict)" << Foam::endl;
    }

    // Function objects are started and executed automatically by
    // Time::operator++ / Time::run(); manual start()/execute() calls here
    // ran every function object two to three times per step (duplicated
    // sampling, probes, and surface output).
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        const bool master = Foam::Pstream::master();
        const polyMesh::readUpdateState meshState = mesh.readUpdate();

        if (meshState != polyMesh::UNCHANGED)
        {
            gh = (g & mesh.C()) - ghRef;
            ghf = (g & mesh.Cf()) - ghRef;
            p_rgh = p - rho*gh;
            p_rgh.correctBoundaryConditions();

            if (meshState == polyMesh::TOPO_CHANGE)
            {
                phi = fvc::flux(U);
                rhoPhi = fvc::interpolate(rho)*phi;
                alphaPhi10 = phi*fvc::interpolate(alpha1);
            }
        }
        #include "readTimeControls.H"

        // (localEuler/LTS is rejected in createFields.H, so only the
        // time-accurate branch exists here.)
        {
            // Standard Courant number calculation
            #include "CourantNo.H"
        
            // Interface Courant number, over cells near the interface
            // (0.01 < alpha < 0.99), as in the stock VoF solvers. It used to be
            // computed over all cells and only logged; maxAlphaCo now limits
            // the time step together with maxCo.
            scalar alphaCoNum = 0.0;
            if (mesh.nInternalFaces())
            {
                const scalarField sumPhi
                (
                    fvc::surfaceSum(mag(phi))().primitiveField()
                );
                const scalarField& a1 = alpha1.primitiveField();
                scalarField nearInterface(a1.size(), 0.0);
                forAll(a1, celli)
                {
                    nearInterface[celli] =
                        (a1[celli] > 0.01 && a1[celli] < 0.99) ? 1.0 : 0.0;
                }
                alphaCoNum =
                    0.5*gMax(nearInterface*sumPhi/mesh.V().field())
                   *runTime.deltaTValue();
            }
            const scalar maxAlphaCoStep =
                runTime.controlDict().getOrDefault<scalar>("maxAlphaCo", maxCo);

            if (verbose && master)
            {
                Info<< "Interface Courant Number max: " << alphaCoNum << endl;
            }

            // setDeltaT.H with both limits (the stock VoF form)
            if (adjustTimeStep)
            {
                const scalar maxDeltaTFact =
                    Foam::min
                    (
                        maxCo/(CoNum + SMALL),
                        maxAlphaCoStep/(alphaCoNum + SMALL)
                    );
                const scalar deltaTFact =
                    Foam::min
                    (
                        Foam::min(maxDeltaTFact, 1.0 + 0.1*maxDeltaTFact),
                        1.2
                    );
                runTime.setDeltaT
                (
                    Foam::min(deltaTFact*runTime.deltaTValue(), maxDeltaT)
                );
                Info<< "deltaT = " << runTime.deltaTValue() << endl;
            }
        }

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // Update laser model
        laser.update();
        laser.correct();
        const tmp<volScalarField> tLaserSource = laser.source();
        mixture.setQLaser(tLaserSource());
        const volScalarField& QLaser = mixture.Q_laser();
        if (verbose && master)
        {
            Info<< "debug: max(Q_laser) now = " << gMax(QLaser) << nl;
        }
        // Refresh cached two-temperature properties in case the model updated
        mixture.setClTTM(ttm.Cl());

        // Explosive boiling: mark the layer from the state at the START of
        // the step (alpha1 and Tl are still those of the end of the last
        // step) and set the conversion rate m_dot of this step, before the
        // phase change of the first outer iteration. The mass and energy
        // sinks of the step (twoPhaseMixtureThermo::correct(), alphaSuSp.H,
        // the pocket) act on this layer.
        scalar explosiveLatent = 0;   // latent heat of the final lattice solve [J]
        // metal-side balance (alphaSuSp.H, explosiveBoiling::report()):
        // metal mass sum(alpha rho V) after the final alpha solve [kg] and
        // the nominal metal source of the other alpha terms [kg]
        scalar explosiveMetalAfter = 0;
        scalar explosiveOtherSource = 0;
        if (explosive.enabled())
        {
            explosive.update
            (
                alpha1, ttm.Tl(), pInterfaceCapturing(), rho1,
                ttm.Cl().value(), mixture.latentHeat().value(),
                mixture.T_vapor(), mixture.criticalTemperature()
            );
        }

    // --- Pressure-velocity PIMPLE corrector loop

while (pimple.loop())
{
    // Refresh transport properties and phase-change source terms ahead of
    // the alpha sub-cycle below (alpha1/alpha2 themselves are updated by
    // compressibleAlphaEqnSubCycle.H, not by mixture.correct()).
    mixture.correct();

    #include "compressibleAlphaEqnSubCycle.H"
    if (explosive.enabled() && pimple.finalIter())
    {
        explosiveMetalAfter =
            gSum(alpha1.primitiveField()*rho1.primitiveField()*mesh.V().field());
    }
    transportModel.correctPhasePhi();
    mixture.correct();

    // ✅ UPDATE TEMPERATURES FIRST
    const label nThermalCouplingIter =
        runTime.controlDict().lookupOrDefault<label>("nThermalCouplingIter", 1);

    for (label thermalIter = 0; thermalIter < nThermalCouplingIter; ++thermalIter)
    {
        #include "TEqn.H"

        ttm.solve
        (
            QLaser,
            phaseChangeSource,
            gasMetalHeatFlux
        );
        
        mixture.setClTTM(ttm.Cl());
    }
    // Latent heat of explosive boiling (latent-heat iteration). The sink
    // L(T_l) m_dot is explicit: phaseChangeSource was set (mixture.correct()
    // at the end of TEqn.H) with the T_l from before the lattice solve.
    // Why: with the 3 outer correctors of the cases, that T_l is not
    // converged where the sink is strong (tau = 0.1 ps: about 1000 K per
    // step before the energy limit) or where dL/dT is large (a few K below
    // T_c), and the latent heat differed by up to 3 % from L at the step's
    // final T_l (tools/benchmarks/check_explosive_balance.py, limit 1 %).
    // So, in the final outer iteration of a step that converts metal, the
    // thermal update (TEqn.H + lattice solve) is repeated until the latent
    // heat changes by less than explosiveBoiling.latentTolerance (default
    // 1e-4, relative), at most explosiveBoiling.latentCorrectors (default
    // 20) times; the count and the last change are in the balance line.
    // The latent heat of the step is the one of the last lattice solve (the
    // solves start from the old time, so only the last one counts).
    if (explosive.enabled() && pimple.finalIter())
    {
        scalar latentUsed = mixture.explosiveLatentPower();
        if (explosive.nMarked() > 0)
        {
            label nCorr = 0;
            scalar change = 0;
            while (true)
            {
                latentUsed = mixture.explosiveLatentPower();
                mixture.correct();   // L at the T_l of the last solve
                const scalar latentNow = mixture.explosiveLatentPower();
                change =
                    mag(latentNow - latentUsed)
                   /Foam::max
                    (
                        Foam::max(mag(latentNow), mag(latentUsed)),
                        VSMALL
                    );
                if
                (
                    change <= explosive.latentTolerance()
                 || nCorr >= explosive.latentCorrectors()
                )
                {
                    break;
                }
                ++nCorr;
                #include "TEqn.H"
                ttm.solve(QLaser, phaseChangeSource, gasMetalHeatFlux);
                mixture.setClTTM(ttm.Cl());
            }
            explosive.setLatentCorrection(nCorr, change);
        }
        explosiveLatent = latentUsed*runTime.deltaTValue();
    }
        // NOTE: T is intentionally NOT overwritten with Tl here.  TEqn.H
        // already projects T -> Tl in metal-dominated cells (alpha1 > 0.9).
        // Overwriting the whole field discarded the solved gas/vapour
        // temperature every outer iteration, pinned the plume at ambient
        // conditions through the gas EOS, and thereby removed the
        // thermal-expansion driver of the LIFT transfer.
    // Update enhanced LIFT physics (all three models updated in one call)
    if (liftPhysics.valid())
    {
        liftPhysics->updateAll(ttm.Tl(), alpha1, rho, U);

        if (verbose && master && runTime.timeIndex() % 100 == 0)
        {
            Info<< "Enhanced physics updated:" << nl;
            if (liftPhysics->phaseExplosionEnabled())
                Info<< "    Phase explosion active" << nl;
            if (liftPhysics->plasmaEnabled())
                Info<< "    Plasma ionization active" << nl;
            if (liftPhysics->breakupEnabled())
                Info<< "    Droplet breakup active" << nl;
        }
    }
    
    mixture.correct();

    if (useAdvancedCapturing && pInterfaceCapturing.valid())
    {
        pInterfaceCapturing->calculateRecoilPressure();
        
        if (verbose && master && runTime.timeIndex() % 10 == 0)
        {
            Info<< "    Max recoil pressure: "
                << max(pInterfaceCapturing->recoilPressure()).value()/1e6
                << " MPa" << endl;
        }
    }
    else if (legacyRecoilPressure.valid())
    {
        // get() keeps ownership with the autoPtr; the previous ptr() call
        // released it on the first pass, so the field was never refreshed
        // nor written afterwards.
        refreshLegacyRecoilPressure(legacyRecoilPressure.get());
    }

    // ✅ NOW SOLVE MOMENTUM WITH CORRECT RECOIL
    #include "UEqn.H"

    // Pressure-velocity coupling
    while (pimple.correct())
    {
    if (useAdvancedCapturing && pInterfaceCapturing.valid())
    {
        pInterfaceCapturing->calculateRecoilPressure();
    }
        #include "pEqn.H"
    }

    if (pimple.turbCorr())
    {
        transportModel.correct();
    }
}
// Apply droplet breakup to alpha field (interface remapping)
if (liftPhysics.valid() && liftPhysics->breakupEnabled())
{
    liftPhysics->applyBreakup(alpha1, U);
    alpha1.correctBoundaryConditions();
    alpha2 = 1.0 - alpha1;
    alpha2.correctBoundaryConditions();

    // Breakup mutates alpha1 outside the PIMPLE loop; refresh the mixture
    // density and thermo state before the energy diagnostic and write-out
    // below read them, so they are not briefly inconsistent with the
    // remapped interface.
    rho = alpha1*rho1 + alpha2*rho2;
    rho.correctBoundaryConditions();
    mixture.correct();
}
        dimensionedScalar Ek = fvc::domainIntegrate(0.5*rho*magSqr(U));
        const volScalarField& TlField = ttm.Tl();
        const dimensionedScalar& Cl_ = ttm.Cl();

        // Electron energy density is the integral of Ce(T') dT' up to Te;
        // for the linear Ce = gamma*Te model, Ce(Te)*Te overestimates the
        // energy by a factor of two.
        tmp<volScalarField> tEe = ttm.electronInternalEnergy(ttm.Te());
        dimensionedScalar Ee = fvc::domainIntegrate(alpha1*tEe());
        tEe.clear();
        dimensionedScalar Elattice = fvc::domainIntegrate(alpha1*Cl_*TlField);
        // Energy that entered (laser) or left (latent heat of evaporation)
        // the metal during this step, with the same alpha weighting as the
        // two-temperature model. The check below used to compare the change of
        // Etot without these sources, and added ttm.cumulativePhaseChangeEnergy()
        // to Etot, which is only accumulated when energyDiagnostics is on (0
        // otherwise), so its warning fired during every heating step.
        const dimensionedScalar sourceEnergyThisStep =
            fvc::domainIntegrate
            (
                alpha1*QLaser + alpha1*Cl_*phaseChangeSource
            )*runTime.deltaT();
        const volScalarField& he2 = mixture.thermo2().he();
        dimensionedScalar Egas =
            fvc::domainIntegrate(alpha2*rho2*he2 - alpha2*p);

        dimensionedScalar Etot = Ek + Ee + Elattice + Egas;

        // Track cumulative boundary energy flux to account for energy leaving domain
        static dimensionedScalar cumulativeBoundaryFlux
        (
            "cumulativeBoundaryFlux",
            dimEnergy,
            0.0
        );
        // Calculate energy flux through boundaries this timestep
        // Energy flux = (kinetic + enthalpy) * mass flux = (0.5*U^2 + he) * rho * phi
        tmp<volScalarField> tSpecificEnergy(0.5*magSqr(U) + he2);
        const volScalarField& specificEnergy = tSpecificEnergy();
        surfaceScalarField energyFlux
        (
            "energyFlux",
            fvc::interpolate(rho*specificEnergy)*phi
        );
        // Integrate boundary fluxes (positive = leaving domain)
        dimensionedScalar boundaryEnergyThisStep
        (
            "boundaryEnergyThisStep",
            dimPower,
            0.0
        );
        forAll(mesh.boundary(), patchI)
        {
            const fvPatch& patch = mesh.boundary()[patchI];
            // Only account for patches where material can leave domain
            // Skip walls, symmetry, empty, and processor boundaries
            const word& patchType = patch.type();
            const bool isFlowBoundary =
                (patchType != "wall" && patchType != "symmetryPlane"
                 && patchType != "empty" && patchType != "processor"
                 && patchType != "cyclic");

            if (isFlowBoundary)
            {
                const scalarField& patchFlux = energyFlux.boundaryField()[patchI];
                boundaryEnergyThisStep.value() +=
                    gSum(patchFlux);
            }
        }
        cumulativeBoundaryFlux += boundaryEnergyThisStep*dimensionedScalar("dt", dimTime, runTime.deltaT().value());
        static scalar prevEtot = Etot.value();
        const scalar minEnergyForCheck =
            runTime.controlDict().lookupOrDefault<scalar>
            (
                "energyCheckMinEnergy",
                1e-6
            );

        const scalar prevEtotMag = mag(prevEtot);
        const scalar currEtotMag = mag(Etot.value());

        const scalar denom = max(max(prevEtotMag, currEtotMag), minEnergyForCheck);
        // Account for boundary losses in the PER-STEP energy change; the
        // cumulative flux belongs to the whole history and comparing it
        // against a single-step change made this warning meaningless.
        const scalar boundaryLossThisStep =
            boundaryEnergyThisStep.value()*runTime.deltaTValue();

        const scalar energyChangeWithFlux =
            mag
            (
                Etot.value() - prevEtot + boundaryLossThisStep
              - sourceEnergyThisStep.value()
            );

        const scalar relChange = energyChangeWithFlux/denom;
        const bool accountForBoundaryFlux =

            runTime.controlDict().lookupOrDefault<Switch>
            (
                "energyCheckIncludeBoundaryFlux",
                true
            );
        if
        (
            prevEtotMag > minEnergyForCheck
         && relChange > energyTolerance.value()
         && accountForBoundaryFlux
        )
        {
            WarningInFunction
                << "Relative energy change " << relChange
                << " exceeds energyTolerance (" << energyTolerance.value() << ")" << nl
                << "Domain energy: " << Etot.value() << " J" << nl
                << "Previous: " << prevEtot << " J" << nl
                << "Cumulative boundary loss: " << cumulativeBoundaryFlux.value() << " J" << nl
                << "Energy change (with boundary): " << energyChangeWithFlux << " J"
                << endl;
        }
        else if
        (
            prevEtotMag > minEnergyForCheck
         && mag(Etot.value() - prevEtot - sourceEnergyThisStep.value())/denom
          > energyTolerance.value()
         && !accountForBoundaryFlux
        )
        {
            WarningInFunction
                << "Relative energy change "
                << mag(Etot.value() - prevEtot - sourceEnergyThisStep.value())/denom
                << " exceeds energyTolerance (" << energyTolerance.value() << ")" << nl
                << "(Boundary flux accounting disabled)" << endl;
        }
            if (verbose && master)
        {
            Info<< "Energy totals [J]: Ek=" << Ek.value()
                << " Ee=" << Ee.value()
                << " Elattice=" << Elattice.value()
                << " sources(laser+latent, this step)="
                << sourceEnergyThisStep.value()
                << " Egas=" << Egas.value()
                << " Etot=" << Etot.value() << nl
                << " Boundary flux [J]: This step=" << boundaryEnergyThisStep.value()
                << " Cumulative=" << cumulativeBoundaryFlux.value() << endl;
        }

        prevEtot = Etot.value();

        liftProcessTracker
        (
            runTime,
            mesh,
            ttm,
            alpha1,
            rho,
            p_rgh,
            gh,
            mixture,
            U,
            recoilPressurePtr,
            enableLiftProcessTracker,
            laser
        );

        // Explosive boiling: balance line of the step. At a write time the
        // layer is marked once more from the final state of the step, so
        // the written explosiveLayer belongs to the written alpha.metal and
        // Tl (it is the layer the next step converts); the written
        // explosiveBoilingMassSource is the source of the step that ends
        // here, i.e. of the layer marked at its start.
        if (explosive.enabled())
        {
            explosive.report
            (
                explosiveLatent,
                pInterfaceCapturing->takeExplosivePocketGain(),
                alpha1,
                ttm.Tl(),
                explosiveMetalAfter,
                explosiveOtherSource
            );
            if (runTime.writeTime())
            {
                explosive.markLayer(alpha1, ttm.Tl(), pInterfaceCapturing());
            }
        }

        // Write additional model fields and data
        if (runTime.write())
        {
            laser.write();
            ttm.write();
            if (useAdvancedCapturing && pInterfaceCapturing.valid())
            {
                pInterfaceCapturing->write();
            }
            else if (legacyRecoilPressure.valid())
            {
                legacyRecoilPressure->write();
            }
        }

        runTime.printExecutionTime(Info);
    }
    
    // Clean up dynamically allocated interface capturing object
    if (useAdvancedCapturing && pInterfaceCapturing.valid())
    {
        if (verbose && Foam::Pstream::master())
        {
            Info<< "Interface capturing object will be automatically cleaned up" << endl;
        }
        pInterfaceCapturing->clearInternalFields();
    }

    Info<< "End\n" << endl;

    return 0;
}
