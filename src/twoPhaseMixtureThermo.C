/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2013-2017 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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
#include "twoPhaseMixtureThermo.H"
#include "gaussGrad.H"
#include "surfaceInterpolate.H"
#include "interfaceProperties.H"
#include "gradientEnergyFvPatchScalarField.H"
#include "mixedEnergyFvPatchScalarField.H"
#include "collatedFileOperation.H"
#include "autoPtr.H"
#include "fvcGrad.H"

#include "Pstream.H"
#include "Switch.H"
#include "Tuple2.H"
#include "OStringStream.H"
#include "Time.H"
#include "nearCriticalClosure.H"
#include <cmath>
#include <string>
// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //
namespace Foam { defineTypeNameAndDebug(twoPhaseMixtureThermo, 0); }
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
Foam::twoPhaseMixtureThermo::twoPhaseMixtureThermo
(
    const volVectorField& U,
    const surfaceScalarField& phi
)
:
    psiThermo(U.mesh(), word::null),
    twoPhaseMixture(U.mesh(), *this),
    interfaceProperties(alpha1(), U, *this),
    thermo1_(nullptr),
    thermo2_(nullptr),  // Initialise phase-change properties; values populated from metal dictionary
    latentHeat_(0.0),
    T_melt_(0.0),
    T_vapor_(0.0),
    p_ref_(101325.0),
    maxPhaseChangeTemperature_(GREAT),
    criticalEndpoint_(false),
    Tcritical_(0.0),
    pcritical_(0.0),
    writeSaturationPressure_(false),
    gasConstant_(0.0),  // Populated from controlDict.phaseChangeCoeffs (required)
    evaporationCoeff_(0.18),
    relaxationTime_(1e-12),
    maxPhaseChangeSource_
    (
        "maxPhaseChangeSource",
        dimPower/dimVolume,
        GREAT
    ),
    alphaMin_(0.01),
    alphaMax_(1.0),
    interfaceGradientCutoff_(1e-3),
    onlyAboveVapor_(false),
    activationWindows_(),
    Q_laser_
    (
        IOobject("Q_laser", U.mesh().time().timeName(), U.mesh(), IOobject::READ_IF_PRESENT, IOobject::AUTO_WRITE),
        U.mesh(),
        dimensionedScalar("Q0", dimPower/dimVolume, 0.0)  // [W/m³]
    ),
    phaseChangeSource_
    (
        IOobject("phaseChangeSource", U.mesh().time().timeName(), U.mesh(), IOobject::NO_READ, IOobject::AUTO_WRITE),
        U.mesh(),
        dimensionedScalar("source", dimTemperature/dimTime, 0.0)  // [K/s]
    ),
    dgdt_
    (
        IOobject("dgdt", U.mesh().time().timeName(), U.mesh(), IOobject::NO_READ, IOobject::AUTO_WRITE),
        U.mesh(),
        dimensionedScalar("dgdt", dimless/dimTime, 0.0)
    ),
    phaseChangeMassFlux_
    (
        IOobject
        (
            "phaseChangeMassFlux",
            U.mesh().time().timeName(),
            U.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        U.mesh(),
        dimensionedScalar
        (
            "massFlux",
            dimensionSet(1, -2, -1, 0, 0, 0, 0),
            0.0
        )
    ),
    phaseChangeVolumetricRate_
    (
        IOobject
        (
            "phaseChangeVolumetricRate",
            U.mesh().time().timeName(),
            U.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        U.mesh(),
        dimensionedScalar("phaseChangeVolumetricRate", dimless/dimTime, 0.0)
    ),
    nu1_("nu1", dimViscosity, 0.0),
    nu2_("nu2", dimViscosity, 0.0),
    rho1_("rho1", dimDensity, 0.0),
    rho2_("rho2", dimDensity, 0.0),
    ClTTM_("ClTTM", dimEnergy/dimVolume/dimTemperature, 0.0),
    sigmaModel_(nullptr),
    explosiveRate_(),
    explosiveLatentPower_(0),
    explosiveActive_(false)
{
    const dictionary& transportDict =
        U.mesh().lookupObject<dictionary>("transportProperties");
    const dictionary& controlDict = U.mesh().time().controlDict();

    auto tryLookup =
        [&](const dictionary& dict, const word& entryName, const char* location, scalar& value) -> bool
        {
            if (!dict.found(entryName))
            {
                return false;
            }

            dimensionedScalar dimValue(entryName, dict);
            value = dimValue.value();

            if (!std::isfinite(value))
            {
                FatalIOErrorInFunction(dict)
                    << "Entry '" << entryName
                    << "' in " << location << " is not finite"
                    << exit(FatalIOError);
            }

            return true;
        };

    const dictionary* phaseChangeDictPtr = nullptr;
    std::string phaseChangeDictLocation;
    if (controlDict.found("phaseChangeCoeffs"))
    {
        phaseChangeDictPtr = &controlDict.subDict("phaseChangeCoeffs");
        phaseChangeDictLocation = "controlDict.phaseChangeCoeffs";
    }
    else
    {
        FatalIOErrorInFunction(controlDict)
            << "Missing required dictionary 'phaseChangeCoeffs' in controlDict"
            << " (controlDict.phaseChangeCoeffs)"
            << exit(FatalIOError);
    }

    const std::string phaseChangeDictDisplay =
        phaseChangeDictLocation.empty()
            ? "controlDict.phaseChangeCoeffs"
            : phaseChangeDictLocation;
    const std::string controlDictDisplay = "controlDict";

    auto isPhaseChangeCoeffsLocation =
        [&](const std::string& location) -> bool
        {
            return !location.empty()
                && location.find(phaseChangeDictDisplay) == 0;
        };

    auto isControlDictLocation =
        [&](const std::string& location) -> bool
        {
            return !location.empty()
                && location.find(controlDictDisplay) == 0
                && !isPhaseChangeCoeffsLocation(location);
        };

    auto alternateDictionary =
        [&](const std::string& location) -> const std::string&
        {
            return isControlDictLocation(location)
                ? phaseChangeDictDisplay
                : controlDictDisplay;
        };

    auto combinedAlternateDictionary =
        [&](const std::string& a, const std::string& b) -> std::string
        {
            const bool aIsPhase = isPhaseChangeCoeffsLocation(a);
            const bool bIsPhase = isPhaseChangeCoeffsLocation(b);
            const bool aIsControl = isControlDictLocation(a);
            const bool bIsControl = isControlDictLocation(b);

            if ((aIsPhase || bIsPhase) && (aIsControl || bIsControl))
            {
                return phaseChangeDictDisplay + " and " + controlDictDisplay;
            }

            if (aIsPhase || bIsPhase)
            {
                return controlDictDisplay;
            }

            return phaseChangeDictDisplay;
        };

    auto lookupOptionalScalar =
        [&](const word& entryName, scalar& value, std::string& location) -> bool
        {
            auto tryNameInAllLocations =
                [&](const word& name, const bool legacyAlias) -> bool
                {
                    if
                    (
                        phaseChangeDictPtr
                     && tryLookup
                        (
                            *phaseChangeDictPtr,
                            name,
                            phaseChangeDictDisplay.c_str(),
                            value
                        )
                    )
                    {
                        location = phaseChangeDictDisplay;
                        if (legacyAlias)
                        {
                            location += " (legacy entry '" + name + "')";
                        }
                        return true;
                    }

                    if
                    (
                        tryLookup
                        (
                            controlDict,
                            name,
                            "controlDict",
                            value
                        )
                    )
                    {
                        location = "controlDict";
                        if (legacyAlias)
                        {
                            location += " (legacy entry '" + name + "')";
                        }
                        return true;
                    }

                    return false;
                };

            if (tryNameInAllLocations(entryName, false))
            {
                return true;
            }

            // aliases of the vaporisation temperature, tried in this order
            static const wordList vaporAliases({"Tvapor", "T_vapor", "Tvap"});
            if (vaporAliases.found(entryName))
            {
                for (const word& alias : vaporAliases)
                {
                    if (alias != entryName && tryNameInAllLocations(alias, true))
                    {
                        return true;
                    }
                }
            }

            return false;
        };

    auto lookupRequiredScalar =
        [&](const word& primaryName, const word& legacyName, std::string& location) -> scalar
        {
            scalar value = 0.0;

            if
            (
                !primaryName.empty()
             && lookupOptionalScalar(primaryName, value, location)
            )
            {
                return value;
            }

            if
            (
                !legacyName.empty()
             && lookupOptionalScalar(legacyName, value, location)
            )
            {
                location += " (legacy entry '" + legacyName + "')";
                return value;
            }

            FatalIOErrorInFunction(controlDict)
                << "Missing required entry '" << primaryName
                << "' (or legacy '" << legacyName
                << "') in " << phaseChangeDictDisplay << " or controlDict"
                << exit(FatalIOError);

            return 0.0;
        };

    std::string latentHeatLocation;
    std::string TmeltLocation;
    std::string TvaporLocation;

    latentHeat_ = lookupRequiredScalar("latentHeat", "hf", latentHeatLocation);
    T_melt_ = lookupRequiredScalar("T_melt", "Tsol", TmeltLocation);
    T_vapor_ = lookupRequiredScalar("T_vapor", "Tvap", TvaporLocation);

    if (latentHeat_ <= SMALL)
    {
        FatalIOErrorInFunction(controlDict)
            << "Phase-change latent heat ('latentHeat' or legacy 'hf') in "
            << latentHeatLocation
            << " must be positive (also checked "
            << alternateDictionary(latentHeatLocation)
            << ")"
            << exit(FatalIOError);
    }

    if (T_melt_ <= 0 || T_vapor_ <= 0)
    {
        FatalIOErrorInFunction(controlDict)
            << "Phase change temperatures ('T_melt'/'T_vapor' or legacy 'Tsol'/'Tvap')"
            << " in " << TmeltLocation << " and " << TvaporLocation
            << " must be positive (also checked "
            << combinedAlternateDictionary(TmeltLocation, TvaporLocation)
            << ")"
            << exit(FatalIOError);
    }

    if (T_melt_ >= T_vapor_)
    {
        FatalIOErrorInFunction(controlDict)
            << "Expected T_melt < T_vapor (legacy Tsol < Tvap) with values from "
            << TmeltLocation << " and " << TvaporLocation
            << " (also checked "
            << combinedAlternateDictionary(TmeltLocation, TvaporLocation)
            << ")"
            << exit(FatalIOError);
    }
    const dictionary& aicDict =
        controlDict.subOrEmptyDict("advancedInterfaceCapturing");

    if (aicDict.found("maxPhysicalTemperature"))
    {
        scalar tempLimit = aicDict.lookupOrDefault<scalar>
        (
            "maxPhysicalTemperature",
            maxPhaseChangeTemperature_
        );

        if (!std::isfinite(tempLimit))
        {
            FatalIOErrorInFunction(aicDict)
                << "Entry 'maxPhysicalTemperature' in controlDict.advancedInterfaceCapturing"
                << " must be finite"
                << exit(FatalIOError);
        }

        if (tempLimit < T_vapor_)
        {
            WarningInFunction
                << "maxPhysicalTemperature (" << tempLimit
                << " K) below vapor temperature (" << T_vapor_ << " K);"
                << " clamping to T_vapor" << endl;

            tempLimit = T_vapor_;
        }

        maxPhaseChangeTemperature_ = tempLimit;
    }
    const dictionary& phaseChangeDict = *phaseChangeDictPtr;
    
    auto checkDimensions =
        [&](const word& entryName,
            const dimensionedScalar& value,
            const dimensionSet& expected) -> void
        {
            if (value.dimensions() != expected)
            {
                FatalIOErrorInFunction(phaseChangeDict)
                    << "Entry '" << entryName << "' in "
                    << phaseChangeDictDisplay
                    << " has dimensions " << value.dimensions()
                    << " but expected " << expected
                    << exit(FatalIOError);
            }
        };

    auto ensureFinite =
        [&](const word& entryName, const scalar value) -> void
        {
            if (!std::isfinite(value))
            {
                FatalIOErrorInFunction(phaseChangeDict)
                    << "Entry '" << entryName << "' in "
                    << phaseChangeDictDisplay
                    << " must be finite"
                    << exit(FatalIOError);
            }
        };
        
    if (phaseChangeDict.found("p_ref"))
    {
        const dimensionedScalar value("p_ref", phaseChangeDict);
        checkDimensions("p_ref", value, dimPressure);
        const scalar val = value.value();
        ensureFinite("p_ref", val);

        if (val <= SMALL)
        {
            FatalIOErrorInFunction(phaseChangeDict)
                << "Entry 'p_ref' in " << phaseChangeDictDisplay
                << " must be positive"
                << exit(FatalIOError);
        }

        p_ref_ = val;
    }
    else if (Pstream::master())
    {
        WarningInFunction
            << "No reference saturation pressure 'p_ref' found in "
            << phaseChangeDictDisplay
            << "; defaulting to atmospheric pressure (" << p_ref_
            << " Pa)." << endl;
    }
    dimensionedScalar defaultMaxSource
    (
        "phaseChangeMaxSourceDefault",
        dimPower/dimVolume,
        1e7
    );

    if (transportDict.found("phaseChangeMaxSourceDefault"))
    {
        defaultMaxSource = transportDict.lookupOrDefault<dimensionedScalar>
        (
            "phaseChangeMaxSourceDefault",
            defaultMaxSource
        );

        if (defaultMaxSource.dimensions() != dimPower/dimVolume)
        {
            FatalIOErrorInFunction(transportDict)
                << "Entry 'phaseChangeMaxSourceDefault' in transportProperties"
                << " has dimensions " << defaultMaxSource.dimensions()
                << ", expected " << dimPower/dimVolume
                << exit(FatalIOError);
        }

        const scalar defaultVal = defaultMaxSource.value();

        if (!std::isfinite(defaultVal))
        {
            FatalIOErrorInFunction(transportDict)
                << "Entry 'phaseChangeMaxSourceDefault' in transportProperties"
                << " must be finite"
                << exit(FatalIOError);
        }
    }

    auto readPhaseChangeLimit =
        [&](const word& entryName) -> scalar
        {
            const dimensionedScalar value(entryName, phaseChangeDict);
            checkDimensions(entryName, value, dimPower/dimVolume);
            const scalar val = value.value();
            ensureFinite(entryName, val);
            return val;
        };

    scalar maxSourceValue = defaultMaxSource.value();

    if (phaseChangeDict.found("maxSource"))
    {
        maxSourceValue = readPhaseChangeLimit("maxSource");
    }
    else if (phaseChangeDict.found("minCoefficient"))
    {
        maxSourceValue = readPhaseChangeLimit("minCoefficient");
    }

    maxPhaseChangeSource_ = dimensionedScalar
    (
        "maxPhaseChangeSource",
        dimPower/dimVolume,
        maxSourceValue
    );

    onlyAboveVapor_ = phaseChangeDict.lookupOrDefault<Switch>
    (
        "onlyAboveVapor",
        false
    );

    if (phaseChangeDict.found("tStart") || phaseChangeDict.found("tEnd"))
    {
        if (!(phaseChangeDict.found("tStart") && phaseChangeDict.found("tEnd")))
        {
            FatalIOErrorInFunction(phaseChangeDict)
                << "Both 'tStart' and 'tEnd' must be provided in "
                << phaseChangeDictDisplay
                << " to configure activation windows"
                << exit(FatalIOError);
        }

        List<scalar> tStart;
        List<scalar> tEnd;
        phaseChangeDict.lookup("tStart") >> tStart;
        phaseChangeDict.lookup("tEnd") >> tEnd;

        if (tStart.size() != tEnd.size())
        {
            FatalIOErrorInFunction(phaseChangeDict)
                << "Entries 'tStart' and 'tEnd' in " << phaseChangeDictDisplay
                << " must have the same number of values"
                << exit(FatalIOError);
        }

        activationWindows_.setSize(tStart.size());
        scalar previousEnd = -GREAT;
        forAll(tStart, i)
        {
            const scalar start = tStart[i];
            const scalar end = tEnd[i];

            if (!std::isfinite(start) || !std::isfinite(end))
            {
                FatalIOErrorInFunction(phaseChangeDict)
                    << "Entries 'tStart'/'tEnd' in " << phaseChangeDictDisplay
                    << " must contain finite values"
                    << exit(FatalIOError);
            }

            if (end <= start)
            {
                FatalIOErrorInFunction(phaseChangeDict)
                    << "Activation window requires tEnd > tStart in "
                    << phaseChangeDictDisplay << " (window " << i << ')'
                    << exit(FatalIOError);
            }

            if (i > 0 && start < previousEnd)
            {
                FatalIOErrorInFunction(phaseChangeDict)
                    << "Activation windows in " << phaseChangeDictDisplay
                    << " must be ordered and non-overlapping"
                    << exit(FatalIOError);
            }

            activationWindows_[i] = Tuple2<scalar, scalar>(start, end);
            previousEnd = end;
        }
    }

    if (phaseChangeDict.found("gasConstant"))
    {
        const dimensionedScalar value("gasConstant", phaseChangeDict);
        checkDimensions("gasConstant", value, dimEnergy/dimMass/dimTemperature);
        const scalar val = value.value();
        ensureFinite("gasConstant", val);

        if (val <= SMALL)
        {
            FatalIOErrorInFunction(phaseChangeDict)
                << "Entry 'gasConstant' in " << phaseChangeDictDisplay
                << " must be positive"
                << exit(FatalIOError);
        }

        gasConstant_ = val;
    }
    else
    {
        FatalIOErrorInFunction(phaseChangeDict)
            << "Missing required entry 'gasConstant' in "
            << phaseChangeDictDisplay
            << ". Specify a material-appropriate value as a dimensioned scalar"
            << exit(FatalIOError);
    }

    // Saturation model. clausiusClapeyron (default): constant-L
    // Clausius-Clapeyron through (T_vapor, p_ref), evaluated at
    // min(T, maxPhysicalTemperature). criticalEndpoint: two-point
    // Clausius-Clapeyron through (T_vapor, p_ref) and (Tcritical, pcritical),
    // p_sat = pcritical from Tcritical up; the evaporation flux and the
    // recoil then use min(T, Tcritical), and the trapped-vapour pocket
    // receives this p_sat.
    {
        const word saturationModel =
            phaseChangeDict.getOrDefault<word>
            (
                "saturationModel",
                "clausiusClapeyron"
            );
        if (saturationModel == "criticalEndpoint")
        {
            criticalEndpoint_ = true;
        }
        else if (saturationModel != "clausiusClapeyron")
        {
            FatalIOErrorInFunction(phaseChangeDict)
                << "Unknown saturationModel '" << saturationModel << "' in "
                << phaseChangeDictDisplay
                << "; valid: clausiusClapeyron (default), criticalEndpoint"
                << exit(FatalIOError);
        }

        // Tcritical [K], pcritical [Pa]: plain numbers or dimensioned
        auto readCritical =
            [&](const word& entryName, const dimensionSet& expected) -> scalar
            {
                const dimensionedScalar value(entryName, phaseChangeDict);
                if (value.dimensions() != dimless)
                {
                    checkDimensions(entryName, value, expected);
                }
                ensureFinite(entryName, value.value());
                return value.value();
            };

        if (phaseChangeDict.found("Tcritical"))
        {
            Tcritical_ = readCritical("Tcritical", dimTemperature);
            if (Tcritical_ <= T_vapor_)
            {
                FatalIOErrorInFunction(phaseChangeDict)
                    << "Entry 'Tcritical' (" << Tcritical_ << " K) in "
                    << phaseChangeDictDisplay
                    << " must be above the vaporisation temperature T_vapor ("
                    << T_vapor_ << " K)"
                    << exit(FatalIOError);
            }
        }
        if (phaseChangeDict.found("pcritical"))
        {
            pcritical_ = readCritical("pcritical", dimPressure);
            if (pcritical_ <= 0)
            {
                FatalIOErrorInFunction(phaseChangeDict)
                    << "Entry 'pcritical' (" << pcritical_ << " Pa) in "
                    << phaseChangeDictDisplay << " must be positive"
                    << exit(FatalIOError);
            }
        }
        if
        (
            criticalEndpoint_
         && !(phaseChangeDict.found("Tcritical") && phaseChangeDict.found("pcritical"))
        )
        {
            FatalIOErrorInFunction(phaseChangeDict)
                << "saturationModel criticalEndpoint in "
                << phaseChangeDictDisplay
                << " requires the entries 'Tcritical' [K] and 'pcritical' [Pa]"
                << exit(FatalIOError);
        }

        writeSaturationPressure_ =
            phaseChangeDict.getOrDefault<Switch>
            (
                "writeSaturationPressure",
                false
            );

        if (criticalEndpoint_)
        {
            Info<< "phaseChangeCoeffs: saturationModel criticalEndpoint"
                << " (Tcritical = " << Tcritical_ << " K, pcritical = "
                << pcritical_ << " Pa); advancedInterfaceCapturing"
                << ".maxPhysicalTemperature is ignored by the saturation"
                << " pressure, the evaporation flux and the recoil, which use"
                << " min(T, Tcritical)" << endl;
        }
    }

    auto readAccommodationCoeff =
        [&](const word& keyword, const char* prettyName) -> bool
        {
            if (!phaseChangeDict.found(keyword))
            {
                return false;
            }

            const dimensionedScalar value(keyword, phaseChangeDict);
            checkDimensions(keyword, value, dimless);
            const scalar val = value.value();
            ensureFinite(keyword, val);

            if (val <= SMALL)
            {
                FatalIOErrorInFunction(phaseChangeDict)
                    << "Entry '" << keyword << "' (" << prettyName
                    << ") in " << phaseChangeDictDisplay
                    << " must be positive"
                    << exit(FatalIOError);
            }

            evaporationCoeff_ = val;

            if (keyword != "evaporationCoeff" && Pstream::master())
            {
                WarningInFunction
                    << "Deprecated keyword '" << keyword
                    << "' detected in " << phaseChangeDictDisplay
                    << "; please rename it to 'evaporationCoeff'." << endl;
            }

            return true;
        };

    if
    (
        !readAccommodationCoeff("evaporationCoeff", "evaporation coefficient")
     && !readAccommodationCoeff("stickingCoeff", "sticking coefficient")
    )
    {
        if (Pstream::master())
        {
            WarningInFunction
                << "No evaporation accommodation coefficient specified in "
                << phaseChangeDictDisplay
                << "; using default value " << evaporationCoeff_ << '.' << endl;
        }
    }

    if (phaseChangeDict.found("evapRelaxationTime"))
    {
        const dimensionedScalar value("evapRelaxationTime", phaseChangeDict);
        checkDimensions("evapRelaxationTime", value, dimTime);
        const scalar val = value.value();
        ensureFinite("evapRelaxationTime", val);

        if (val <= SMALL)
        {
            FatalIOErrorInFunction(phaseChangeDict)
                << "Entry 'evapRelaxationTime' in " << phaseChangeDictDisplay
                << " must be positive"
                << exit(FatalIOError);
        }

        relaxationTime_ = val;
    }

    if (phaseChangeDict.found("dtFloor"))
    {
        // dtFloor only limited the relaxation coefficient of the lattice
        // relaxation term, which was removed; the key does nothing now.
        if (Pstream::master())
        {
            WarningInFunction
                << "Entry 'dtFloor' in " << phaseChangeDictDisplay
                << " is no longer used and is ignored." << endl;
        }
    }

    if (phaseChangeDict.found("alphaMin"))
    {
        const dimensionedScalar value("alphaMin", phaseChangeDict);
        checkDimensions("alphaMin", value, dimless);
        const scalar val = value.value();
        ensureFinite("alphaMin", val);

        if (val < 0 || val >= 1)
        {
            FatalIOErrorInFunction(phaseChangeDict)
                << "Entry 'alphaMin' in " << phaseChangeDictDisplay
                << " must satisfy 0 <= alphaMin < 1"
                << exit(FatalIOError);
        }

        alphaMin_ = val;
    }

    if (phaseChangeDict.found("alphaMax"))
    {
        const dimensionedScalar value("alphaMax", phaseChangeDict);
        checkDimensions("alphaMax", value, dimless);
        const scalar val = value.value();
        ensureFinite("alphaMax", val);

        if (val <= 0 || val > 1)
        {
            FatalIOErrorInFunction(phaseChangeDict)
                << "Entry 'alphaMax' in " << phaseChangeDictDisplay
                << " must satisfy 0 < alphaMax <= 1"
                << exit(FatalIOError);
        }

        alphaMax_ = val;
    }

    if (alphaMin_ >= alphaMax_)
    {
        FatalIOErrorInFunction(phaseChangeDict)
            << "Expected alphaMin < alphaMax in " << phaseChangeDictDisplay
            << ". Received alphaMin=" << alphaMin_
            << " and alphaMax=" << alphaMax_
            << exit(FatalIOError);
    }

    interfaceGradientCutoff_ = phaseChangeDict.lookupOrDefault<scalar>
    (
        "interfaceGradientCutoff",
        interfaceGradientCutoff_
    );

    if (interfaceGradientCutoff_ < 0 || !std::isfinite(interfaceGradientCutoff_))
    {
        FatalIOErrorInFunction(phaseChangeDict)
            << "Entry 'interfaceGradientCutoff' in " << phaseChangeDictDisplay
            << " must be finite and non-negative"
            << exit(FatalIOError);
    }

    if (debug)
    {
        const Switch writePhaseTemperatures =
            U.mesh().time().controlDict().lookupOrDefault<Switch>
            (
                "writePhaseTemperatures",
                false
            );

        if (writePhaseTemperatures)
        {
            T_.write();
            fileHandler().flush();
        }
    }

    auto readDimensionedScalar =
        [&](const dictionary& dict,
            const word& entryName,
            const std::string& location) -> dimensionedScalar
        {
            if (!dict.found(entryName))
            {
                FatalIOErrorInFunction(dict)
                    << "Missing required entry '" << entryName
                    << "' in " << location
                    << exit(FatalIOError);
            }

            dimensionedScalar value(entryName, dict);
            const scalar val = value.value();

            if (!std::isfinite(val) || val <= 0)
            {
                FatalIOErrorInFunction(dict)
                    << "Entry '" << entryName << "' in " << location
                    << " must be finite and positive"
                    << exit(FatalIOError);
            }

            return value;
        };

    if
    (
        transportDict.found(phase1Name())
     && transportDict.found(phase2Name())
     && transportDict.isDict(phase1Name())
     && transportDict.isDict(phase2Name())
    )
    {
        const dictionary& phase1Dict = transportDict.subDict(phase1Name());
        const dictionary& phase2Dict = transportDict.subDict(phase2Name());

        nu1_ = readDimensionedScalar
        (
            phase1Dict,
            "nu",
            std::string("transportProperties.") + phase1Name()
        );
        nu2_ = readDimensionedScalar
        (
            phase2Dict,
            "nu",
            std::string("transportProperties.") + phase2Name()
        );
        rho1_ = readDimensionedScalar
        (
            phase1Dict,
            "rho",
            std::string("transportProperties.") + phase1Name()
        );
        rho2_ = readDimensionedScalar
        (
            phase2Dict,
            "rho",
            std::string("transportProperties.") + phase2Name()
        );
    }
    else
    {
        nu1_ = readDimensionedScalar
        (
            transportDict,
            "nu1",
            "transportProperties"
        );
        nu2_ = readDimensionedScalar
        (
            transportDict,
            "nu2",
            "transportProperties"
        );
        rho1_ = readDimensionedScalar
        (
            transportDict,
            "rho1",
            "transportProperties"
        );
        rho2_ = readDimensionedScalar
        (
            transportDict,
            "rho2",
            "transportProperties"
        );
    }
    if (Pstream::master())
    {
        Info<< "Transport properties:" << nl
            << "    " << phase1Name() << ": nu=" << nu1_.value()
            << ", rho=" << rho1_.value() << nl
            << "    " << phase2Name() << ": nu=" << nu2_.value()
            << ", rho=" << rho2_.value() << endl;
    }
    updateTwoTemperatureCache();
    // rhoThermo::New reports a missing or wrong
    // thermophysicalProperties.<phase> itself (FatalIOError). The former
    // try/catch blocks around these calls could never catch anything,
    // because OpenFOAM errors are not thrown as exceptions by default.
    thermo1_ = rhoThermo::New(U.mesh(), phase1Name());
    thermo2_ = rhoThermo::New(U.mesh(), phase2Name());
    correct();
}
// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //
Foam::twoPhaseMixtureThermo::~twoPhaseMixtureThermo()
{}
// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //
void Foam::twoPhaseMixtureThermo::correctThermo()
{
    thermo1_->he() = thermo1_->he(p_, T_);
    thermo1_->correct();
    thermo2_->he() = thermo2_->he(p_, T_);
    thermo2_->correct();
}
void Foam::twoPhaseMixtureThermo::correct()
{
    sigmaModel_.reset(nullptr);
    psi_ = alpha1()*thermo1_->psi() + alpha2()*thermo2_->psi();
    mu_ = alpha1()*thermo1_->mu() + alpha2()*thermo2_->mu();
    alpha_ = alpha1()*thermo1_->alpha() + alpha2()*thermo2_->alpha();
    interfaceProperties::correct();
    // Laser heating is now supplied externally via setQLaser()
    computePhaseChange();
    phaseChangeSource_.correctBoundaryConditions();
    phaseChangeMassFlux_.correctBoundaryConditions();
    // Compute mass-transfer rate [1/s]
    dgdt_ = computeMassTransfer()();
    // explosive boiling of the glass-side layer (after computeMassTransfer:
    // its latent heat must not be converted back into mass there)
    addExplosiveBoiling();
    dgdt_.correctBoundaryConditions();
   if (debug)
    {
        const fvMesh& mesh = T_.mesh();
        const label nCells = mesh.nCells();
        const label nSamples = Foam::min(label(5), nCells);
        if (nSamples > 0)
        {
            labelList sampleCells(nSamples);
            for (label i = 0; i < nSamples; ++i)
            {
                sampleCells[i] = i;
            }
            scalarField pSamples(nSamples, 0.0);
            scalarField tSamples(nSamples, 0.0);
            const scalarField& pInternal = p_.internalField();
            const scalarField& tInternal = T_.internalField();
            forAll(sampleCells, i)
            {
                const label celli = sampleCells[i];
                pSamples[i] = pInternal[celli];
                tSamples[i] = tInternal[celli];
            }
            tmp<scalarField> hSamplesTmp = he(pSamples, tSamples, sampleCells);
            const scalarField& hSamples = hSamplesTmp();
            tmp<scalarField> recoveredTmp = THE(hSamples, pSamples, tSamples, sampleCells);
            const scalarField& recovered = recoveredTmp();
            scalar maxError = 0.0;
            forAll(recovered, i)
            {
                maxError = Foam::max
                (
                    maxError,
                    Foam::mag(recovered[i] - tSamples[i])
                );
            }
            const scalar tolerance = 1e-6;
            if (maxError > tolerance)
            {
                FatalErrorInFunction
                    << "Regression check failed: THE(he(...)) deviates from"
                    << " the supplied temperature by " << maxError << " K"
                    << nl << "    tolerance = " << tolerance << " K" << nl
                    << exit(FatalError);
            }
        }
    }
}
void Foam::twoPhaseMixtureThermo::setQLaser(const volScalarField& src)
{
    Q_laser_ = src;
    Q_laser_.correctBoundaryConditions();
}
void Foam::twoPhaseMixtureThermo::updateTwoTemperatureCache()
{
    const Time& time = T_.mesh().time();
    const bool master = Pstream::master();
    if (time.controlDict().found("twoTemperatureProperties"))
    {
        const dictionary& twoTempDict =
            time.controlDict().subDict("twoTemperatureProperties");
        ClTTM_ = twoTempDict.lookupOrDefault<dimensionedScalar>("Cl", ClTTM_);
    }
    else
    {
        static bool warnedMissingTwoTemp = false;
        const scalar fallbackCl = 2.5e6;
        if (!warnedMissingTwoTemp)
        {
            if (master)
            {
                WarningInFunction
                    << "twoTemperatureProperties not found in controlDict; using"
                    << " fallback lattice heat capacity ClTTM=" << fallbackCl
                    << " J/m^3/K." << endl;
            }
            warnedMissingTwoTemp = true;
        }
        ClTTM_ = dimensionedScalar
        (
            "ClTTM",
            dimEnergy/dimVolume/dimTemperature,
            fallbackCl
        );
    }
}
void Foam::twoPhaseMixtureThermo::setClTTM(const dimensionedScalar& Cl)
{
    ClTTM_ = Cl;
}
Foam::word Foam::twoPhaseMixtureThermo::thermoName() const
{
    return thermo1_->thermoName() + ',' + thermo2_->thermoName();
}
bool Foam::twoPhaseMixtureThermo::incompressible() const
{
    return thermo1_->incompressible() && thermo2_->incompressible();
}
Foam::dimensionedScalar Foam::twoPhaseMixtureThermo::latentHeat() const
{
    return Foam::dimensionedScalar
    (
        "latentHeat",
        dimEnergy/dimMass,
        latentHeat_
    );
}
Foam::scalar Foam::twoPhaseMixtureThermo::gasConstant() const
{
    return gasConstant_;
}
Foam::scalar Foam::twoPhaseMixtureThermo::phaseChangeAlphaMin() const
{
    return alphaMin_;
}

Foam::scalar Foam::twoPhaseMixtureThermo::evaporationCoeff() const
{
    return evaporationCoeff_;
}
Foam::scalar Foam::twoPhaseMixtureThermo::criticalTemperature() const
{
    if (Tcritical_ <= 0)
    {
        FatalErrorInFunction
            << "The critical temperature was requested, but"
            << " controlDict.phaseChangeCoeffs has no entry 'Tcritical'"
            << exit(FatalError);
    }
    return Tcritical_;
}
Foam::scalar Foam::twoPhaseMixtureThermo::criticalPressure() const
{
    if (pcritical_ <= 0)
    {
        FatalErrorInFunction
            << "The critical pressure was requested, but"
            << " controlDict.phaseChangeCoeffs has no entry 'pcritical'"
            << exit(FatalError);
    }
    return pcritical_;
}
Foam::tmp<Foam::volScalarField>
Foam::twoPhaseMixtureThermo::sigma() const
{
    if (!sigmaModel_.valid())
    {
        sigmaModel_ = surfaceTensionModel::New(*this, alpha1().mesh());
    }

    Foam::tmp<Foam::volScalarField> tsigma
    (
        sigmaModel_->sigma()
    );
    if
    (
        tsigma.valid()
     && tsigma().dimensions() != dimForce/dimLength
    )
    {
        FatalErrorInFunction
            << "Surface tension field has dimensions "
            << tsigma().dimensions()
            << ", expected " << dimForce/dimLength << nl
            << exit(FatalError);
    }
    return tsigma;
}
void Foam::twoPhaseMixtureThermo::computePhaseChange()
{
    phaseChangeSource_.primitiveFieldRef() = 0.0;
    phaseChangeMassFlux_.primitiveFieldRef() = 0.0;
    phaseChangeMassFlux_.boundaryFieldRef() = 0.0;
    phaseChangeVolumetricRate_.primitiveFieldRef() = 0.0;
    phaseChangeVolumetricRate_.boundaryFieldRef() = 0.0;

    const fvMesh& mesh = T_.mesh();
    // Unmodified saturation pressure p_sat(T) of every cell that evaluates
    // Hertz-Knudsen (0 elsewhere), published for the confined-vapour pocket.
    // The stored mass flux may be scaled (phase explosion) or capped
    // (maxSource), so p_sat must not be inferred from it.
    if (!mesh.foundObject<volScalarField>("phaseChangeSaturationPressure"))
    {
        volScalarField* psatPtr = new volScalarField
        (
            IOobject
            (
                "phaseChangeSaturationPressure",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                writeSaturationPressure_
                  ? IOobject::AUTO_WRITE
                  : IOobject::NO_WRITE,
                IOobject::REGISTER
            ),
            mesh,
            dimensionedScalar(dimPressure, Zero)
        );
        psatPtr->store();
    }
    volScalarField& pSatPublished =
        mesh.lookupObjectRef<volScalarField>("phaseChangeSaturationPressure");
    pSatPublished.primitiveFieldRef() = 0.0;
    const Time& time = mesh.time();
    const scalar currentTime = time.value();
    const scalar laserEnd =
        time.controlDict().lookupOrDefault<scalar>("laserEndTime", GREAT);
    const scalar phaseChangeGrace = 10.0*relaxationTime_;

    bool withinWindow = activationWindows_.empty();
    forAll(activationWindows_, windowI)
    {
        const Tuple2<scalar, scalar>& window = activationWindows_[windowI];
        if
        (
            currentTime >= window.first()
         && currentTime <= window.second()
        )
        {
            withinWindow = true;
            break;
        }
    }

    static bool loggedInactivePhaseChange = false;

    if (!withinWindow)
    {
        if (!loggedInactivePhaseChange && Pstream::master())
        {
            Info<< "Phase-change source inactive outside configured window at t="
                << currentTime << endl;
        }
        loggedInactivePhaseChange = true;
        return;
    }

    if (loggedInactivePhaseChange)
    {
        loggedInactivePhaseChange = false;
    }

    if (currentTime > laserEnd + phaseChangeGrace)
    {
        return;
    }
    
    const volScalarField* TlPtr = mesh.foundObject<volScalarField>("Tl")
        ? &mesh.lookupObject<volScalarField>("Tl")
        : nullptr;

    if (!TlPtr)
    {
        return;
    }

    const volScalarField& Tl = *TlPtr;
    const volScalarField* pMetalVaporPtr =
        mesh.foundObject<volScalarField>("pMetalVapor")
            ? &mesh.lookupObject<volScalarField>("pMetalVapor")
            : nullptr;

    const scalar L = latentHeat_;
    const scalar R = gasConstant_;
    const scalar T_vap = T_vapor_;
    const scalar p_ref = p_ref_;

    const scalarField& alpha1Field = alpha1().primitiveField();
    const scalarField& TlField = Tl.primitiveField();
    const scalarField* pMetalVaporFieldPtr =
        pMetalVaporPtr ? &pMetalVaporPtr->primitiveField() : nullptr;

    const bool enforceUpper = alphaMax_ < (scalar(1) - Foam::SMALL);

    const scalarField& cellVolumes = mesh.V();
    const bool restrictToVapor = onlyAboveVapor_;

    // Interface area density |grad(alpha)| [1/m]: the Hertz-Knudsen flux is
    // a SURFACE mechanism, so the volumetric source must vanish in bulk
    // metal (uniform alpha) and act only across the resolved free surface.
    // The previous cell-thickness heuristic applied full-surface evaporation
    // to every hot cell in the alpha window, i.e. through the whole film.
    //
    // Fix: the area density is computed geometrically from face jumps,
    //     A_cell = sum of |S_f| over faces that cross alpha = 0.5 (assigned to
    //     the metal-side cell), areaDensity = A_cell/V.
    // The previous mag(fvc::grad(alpha1)) used the case's grad(alpha.metal)
    // scheme, typically cellLimited Gauss linear 1. At a sharp metal/gas step
    // that limiter clips the gradient to ~0 (measured 3.7e-17 vs ~0.5-1), so
    // every surface cell failed the interface gate and evaporation and recoil
    // never switched on for a sharp film surface. This form gives exactly
    // 1/dz for a sharp step and sums to the interface area for a smeared one.
    scalarField interfaceAreaDensity(mesh.nCells(), 0.0);
    {
        const scalarField& a1 = alpha1().primitiveField();
        const labelUList& own = mesh.owner();   // fvMesh: internal faces only
        const labelUList& nei = mesh.neighbour();
        const scalarField& magSfI = mesh.magSf().primitiveField();
        const vectorField& SfI = mesh.Sf().primitiveField();
        // project each crossed face onto the interface normal, so
        // an oblique front is not counted sqrt(2) (2-D) too large. The normal
        // comes from an UNLIMITED Gauss-linear gradient (a cell-limited one
        // is ~0 at a sharp step, see above), interpolated to the face. For a
        // mesh-aligned interface the projection is exactly |Sf|.
        const tmp<volVectorField> tgradA
        (
            fv::gaussGrad<scalar>(mesh).calcGrad(alpha1(), "interfaceAreaGrad")
        );
        const surfaceVectorField gradAf(fvc::interpolate(tgradA()));
        auto projArea = [](const vector& Sf, const vector& g, const scalar magSf)
        {
            const scalar mg = Foam::mag(g);
            return mg > VSMALL ? Foam::mag(Sf & g)/mg : magSf;
        };
        // put the crossing area in a cell that can pass the
        // phase-change alpha window (normally the metal-side cell)
        const bool enforceUpperA = alphaMax_ < (scalar(1) - Foam::SMALL);
        auto inWindow = [&](const scalar a)
        {
            return a >= alphaMin_ && (!enforceUpperA || a <= alphaMax_);
        };
        forAll(own, facei)
        {
            const label o = own[facei];
            const label n = nei[facei];
            // Fix: count only faces that CROSS alpha = 0.5 (a real
            // metal/gas surface), with their full area. Counting every
            // |alpha jump| also turned small internal alpha dips (0.96-0.99)
            // into "surfaces", which drove evaporation and recoil inside the
            // bulk film: a self-amplifying local velocity growth.
            // half-open test, as on coupled patches below: a cell at exactly
            // alpha = 0.5 between 0.8 and 0.2 still yields one crossing face
            if ((a1[o] >= 0.5) != (a1[n] >= 0.5))
            {
                const label hi = (a1[o] >= a1[n]) ? o : n;
                const label lo = (hi == o) ? n : o;
                const label target =
                    (inWindow(a1[hi]) || !inWindow(a1[lo])) ? hi : lo;
                interfaceAreaDensity[target] +=
                    projArea(SfI[facei], gradAf[facei], magSfI[facei]);
            }
        }
        forAll(alpha1().boundaryField(), patchi)
        {
            const fvPatchScalarField& ap = alpha1().boundaryField()[patchi];
            if (!ap.coupled())
            {
                continue;
            }
            const scalarField aNbr(ap.patchNeighbourField());
            const labelUList& fc = ap.patch().faceCells();
            const scalarField& magSfP = mesh.magSf().boundaryField()[patchi];
            const vectorField& SfP = mesh.Sf().boundaryField()[patchi];
            const vectorField& gP = gradAf.boundaryField()[patchi];
            forAll(fc, i)
            {
                const scalar aOwn = a1[fc[i]];
                // only alpha = 0.5 crossings, counted once (on the side
                // that can pass the alpha window, normally the metal side)
                const bool ownHi = (aOwn >= 0.5 && aNbr[i] < 0.5);
                const bool ownLo = (aOwn < 0.5 && aNbr[i] >= 0.5);
                if
                (
                    (ownHi && (inWindow(aOwn) || !inWindow(aNbr[i])))
                 || (ownLo && !inWindow(aNbr[i]) && inWindow(aOwn))
                )
                {
                    interfaceAreaDensity[fc[i]] +=
                        projArea(SfP[i], gP[i], magSfP[i]);
                }
            }
        }
        interfaceAreaDensity /= mesh.V().field();
    }

    // maxPhysicalTemperature, or Tcritical under criticalEndpoint; also the
    // T_eff of the Hertz-Knudsen flux below
    const scalar Tmax = closureTemperatureLimit();
    const scalar saturationTmin = Foam::max(T_melt_, SMALL);

    static bool warnedSatRange = false;
    static bool warnedPvapClamp = false;

    auto saturationPressure =
        [&](const scalar temperature, bool& clamped) -> scalar
        {
            scalar Teval = Foam::max(temperature, saturationTmin);

            if (std::isfinite(Tmax) && Teval > Tmax)
            {
                Teval = Tmax;
                clamped = true;
            }
            else
            {
                clamped = (Teval != temperature);
            }

            if (clamped && !warnedSatRange && Pstream::master())
            {
                OStringStream rangeStream;
                rangeStream << saturationTmin << ", ";

                if (std::isfinite(Tmax))
                {
                    rangeStream << Tmax;
                }
                else
                {
                    rangeStream << "inf";
                }

                WarningInFunction
                    << "Local lattice temperature " << temperature
                    << " K lies outside the calibrated saturation range ["
                    << rangeStream.str()
                    << "] K. Using the clamped value " << Teval
                    << " K for vapor pressure evaluation." << endl;
                warnedSatRange = true;
            }

            const scalar psat =
                criticalEndpoint_
              ? nearCritical::p_sat_endpoint
                (
                    Teval, Tcritical_, pcritical_, T_vap, p_ref
                )
              : nearCritical::p_sat_cc(Teval, L, R, T_vap, p_ref);

            return Foam::max(psat, scalar(0));
        };


    // looked up once, not in every cell
    const volScalarField* explosionIndPtr =
        mesh.foundObject<volScalarField>("explosionIndicator")
      ? &mesh.lookupObject<volScalarField>("explosionIndicator")
      : nullptr;
    // same key and default as enhancedLIFTPhysics (the factor was a fixed
    // 100 here, so the input had no effect)
    const scalar explosionMultiplier =
        time.controlDict()
       .subOrEmptyDict("enhancedLIFTPhysics")
       .subOrEmptyDict("phaseExplosionCoeffs")
       .getOrDefault<scalar>("explosionMultiplier", 100.0);
    forAll(TlField, cellI)
    {
        const scalar T_local = TlField[cellI];
        const scalar T_eff = Foam::min(Foam::max(T_local, scalar(0)), Tmax);
        const scalar p_metalVapor =
            pMetalVaporFieldPtr ? (*pMetalVaporFieldPtr)[cellI] : 0.0;
        const scalar alpha = alpha1Field[cellI];

        if (T_local + SMALL < T_melt_)
        {
            continue;
        }
        
        if (alpha < alphaMin_ || (enforceUpper && alpha > alphaMax_))
        {
            continue;
        }

        if (restrictToVapor && T_eff < T_vap)
        {
            continue;
        }

        const scalar cellVolume = cellVolumes[cellI];

        if (cellVolume <= VSMALL || alpha <= VSMALL)
        {
            continue;
        }

        // Interface gate: skip cells without a resolved free surface.
        const scalar gradMag = interfaceAreaDensity[cellI];   // Fix: geometric |grad alpha|
        const scalar cellLength = Foam::cbrt(cellVolume);

        if (gradMag*cellLength < interfaceGradientCutoff_)
        {
            continue;
        }

        bool satClamped = false;
        scalar p_vapor = saturationPressure(T_eff, satClamped);
        pSatPublished[cellI] = p_vapor;

        if (satClamped && !warnedPvapClamp && Pstream::master())
        {
            WarningInFunction
                << "Temperature clamp enforced p_vapor = " << p_vapor
                << " Pa (reference " << p_ref
                << " Pa)." << endl;
            warnedPvapClamp = true;
        }

        const scalar sqrt_T = std::sqrt(Foam::max(T_eff, 1.0));
        const scalar sqrt_2piR = std::sqrt(constant::mathematical::twoPi*R);

        const scalar j_evap = evaporationCoeff_*p_vapor/(sqrt_2piR*sqrt_T);
        const scalar j_cond = evaporationCoeff_*p_metalVapor/(sqrt_2piR*sqrt_T);

        scalar j_net = j_evap - j_cond;
        
        // Apply phase explosion enhancement if active
        if (explosionIndPtr)
        {
            const volScalarField& explosionInd = *explosionIndPtr;

            if (explosionInd[cellI] > 0.01)
            {
                // Enhanced mass flux: 1 to explosionMultiplier times,
                // linear in the superheat indicator
                j_net *=
                    1.0 + (explosionMultiplier - 1.0)*explosionInd[cellI];
            }
        }
        const scalar Cl = ClTTM_.value();

        if (Cl <= SMALL)
        {
            continue;
        }

        const scalar heatFlux = j_net*L;  // [W/m^2] at the interface

        // Convert the surface flux to a volumetric source with the
        // interface area density: q_vol = q_surf*|grad(alpha)| [W/m^3]
        // (Hardt & Wondra, J. Comput. Phys. 227, 2008).
        scalar volumetricHeat = heatFlux*gradMag;
        const scalar maxSource = maxPhaseChangeSource_.value();

        if (maxSource > SMALL && Foam::mag(volumetricHeat) > maxSource)
        {
            volumetricHeat = Foam::sign(volumetricHeat)*maxSource;
            j_net = volumetricHeat/(L*Foam::max(gradMag, VSMALL));
        }

        // A positive mass flux (evaporation) must *remove* lattice energy.
        // Store the volumetric temperature rate with a sign convention where
        // evaporation yields a negative contribution and condensation positive.
        const scalar rate = volumetricHeat/Cl;
        phaseChangeSource_[cellI] = -rate;
        phaseChangeMassFlux_[cellI] = j_net;

        // Volumetric mass-transfer rate [1/s] matching the volumetric energy
        // sink above (same j_net, same interface area density), so alpha1
        // depletes in lockstep with the latent heat removed from the
        // lattice. Positive for evaporation, consistent with dgdt's sign
        // convention (see alphaSuSp.H).
        phaseChangeVolumetricRate_[cellI] = j_net*gradMag/rho1_.value();
    }
}
void Foam::twoPhaseMixtureThermo::addExplosiveBoiling()
{
    const fvMesh& mesh = T_.mesh();
    const volScalarField* SPtr =
        mesh.findObject<volScalarField>("explosiveBoilingMassSource");
    if (!SPtr)
    {
        explosiveRate_.clear();
        explosiveLatentPower_ = 0;
        explosiveActive_ = false;
        return;
    }
    const volScalarField* TlPtr = mesh.findObject<volScalarField>("Tl");
    if (!TlPtr)
    {
        FatalErrorInFunction
            << "explosive boiling needs the lattice temperature Tl of the"
            << " two-temperature model" << exit(FatalError);
    }

    // m_dot [kg/(m3 s)], set by explosiveBoiling::update() at the start of
    // the step and held for the whole step
    const scalarField& S = SPtr->primitiveField();
    const scalarField& Tl = TlPtr->primitiveField();
    const scalarField& a1 = alpha1().primitiveField();
    const tmp<volScalarField> tRhoMetal(thermo1_->rho());
    const scalarField& rhoMetal = tRhoMetal().primitiveField();
    const scalarField& V = mesh.V().field();
    const scalar Tc = criticalTemperature();
    const scalar Cl = ClTTM_.value();

    explosiveActive_ = true;
    explosiveRate_.setSize(S.size());
    explosiveRate_ = 0;
    scalar latentPower = 0;
    forAll(S, celli)
    {
        if (S[celli] <= 0)
        {
            continue;
        }
        // mass: volumetric rate m_dot/rho_metal [1/s] (alpha sink, pressure
        // volume source if phaseChangeVolumeSource is on, pocket inflow)
        const scalar r = S[celli]/Foam::max(rhoMetal[celli], SMALL);
        explosiveRate_[celli] = r;
        phaseChangeVolumetricRate_[celli] += r;
        dgdt_[celli] += r;

        // energy: latent heat L(T_l) m_dot [W/m3]. The two-temperature model
        // removes alpha*Cl*phaseChangeSource per unit cell volume, so the
        // temperature rate is divided by alpha here: the lattice loses
        // exactly L m_dot V per cell.
        const scalar a =
            Foam::min(Foam::max(a1[celli], scalar(0)), scalar(1));
        if (a > VSMALL && Cl > SMALL)
        {
            const scalar q =
                nearCritical::latent_heat_watson
                (
                    Tl[celli], latentHeat_, T_vapor_, Tc
                )*S[celli];
            phaseChangeSource_[celli] -= q/(Cl*a);
            latentPower += q*V[celli];
        }
    }
    phaseChangeSource_.correctBoundaryConditions();
    explosiveLatentPower_ = returnReduce(latentPower, sumOp<scalar>());
}
Foam::tmp<Foam::volScalarField>
Foam::twoPhaseMixtureThermo::computeMassTransfer() const
{
    tmp<volScalarField> tDgdt
    (
        new volScalarField
        (
            IOobject
            (
                "dgdt",
                T_.time().timeName(),
                T_.mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            T_.mesh(),
            dimensionedScalar("dgdt", dimless/dimTime, 0.0)
        )
    );
    volScalarField& dgdt = tDgdt.ref();
    const dictionary& transportDict =
        T_.mesh().lookupObject<dictionary>("transportProperties");
    const dictionary& controlDict = T_.mesh().time().controlDict();
    const bool master = Pstream::master();
    const dictionary* mtPtr = nullptr;
    word mtLocation("massTransferCoeffs");
    if (controlDict.found("massTransferCoeffs"))
    {
        mtPtr = &controlDict.subDict("massTransferCoeffs");
        mtLocation = "controlDict.massTransferCoeffs";
    }
    else if (transportDict.found("massTransferCoeffs"))
    {
        mtPtr = &transportDict.subDict("massTransferCoeffs");
        mtLocation = "transportProperties.massTransferCoeffs";
    }

    if (!mtPtr)
    {
        // No optional dict-driven rate model configured: fall back to the
        // volumetric rate already implied by the unconditional
        // Hertz-Knudsen phaseChangeSource_/phaseChangeMassFlux_ computed in
        // computePhaseChange(), instead of leaving dgdt at zero. Otherwise
        // latent heat is removed from the lattice every step with no
        // compensating mass leaving alpha1, breaking mass/energy
        // conservation whenever massTransferCoeffs is omitted.
        static bool loggedDefault = false;   // report once, not every step
        if (master && !loggedDefault)
        {
            Info<< "massTransferCoeffs not found - using Hertz-Knudsen"
                << " phase-change flux as the default mass-transfer rate"
                << nl;
            loggedDefault = true;
        }
        dgdt = phaseChangeVolumetricRate_;
        return tDgdt;
    }
    const dictionary& mt = *mtPtr;
    const scalar rateMax = mt.lookupOrDefault<scalar>("rateMax", -1.0);
    // lattice heat capacity [J/m^3/K] from two-temperature properties
    const scalar ClVal = ClTTM_.value();
    const scalar LVal = latentHeat().value();
    List<scalar> tStart, tEnd;
    if (mt.found("tStart"))
    {
        mt.lookup("tStart") >> tStart;
    }
    if (mt.found("tEnd"))
    {
        mt.lookup("tEnd") >> tEnd;
    }
    static bool loggedMassTransfer = false;
    if (!loggedMassTransfer)
    {
        if (master)
        {
            Info<< mtLocation << ':' << nl;
            if (rateMax > 0)
            {
                Info<< "    rateMax   " << rateMax << nl;
            }
            else
            {
                Info<< "    rateMax   none" << nl;
            }
            if (tStart.size() && tEnd.size())
            {
                Info<< "    activationTime";
                const label nWin = min(tStart.size(), tEnd.size());
                for (label i = 0; i < nWin; ++i)
                {
                    Info<< " (" << tStart[i] << ' ' << tEnd[i] << ')';
                }
                Info<< nl;
            }
            else
            {
                Info<< "    activationTime none" << nl;
            }
        }
        loggedMassTransfer = true;
    }
    if (ClVal <= SMALL)
    {
        if (master)
        {
            WarningInFunction
                << "Cached lattice heat capacity ClTTM=" << ClVal
                << " J/m^3/K is non-positive; skipping mass transfer computation."
                << endl;
        }
        return tDgdt;
    }
    bool active = true;
    if (tStart.size() && tEnd.size())
    {
        active = false;
        const scalar timeVal = T_.time().value();
        const label n = min(tStart.size(), tEnd.size());
        for (label i = 0; i < n; ++i)
        {
            if (timeVal >= tStart[i] && timeVal <= tEnd[i])
            {
                active = true;
                break;
            }
        }
        if (!active)
        {
            if (master)
            {
                Info<< "massTransferCoeffs inactive at time " << timeVal << nl;
            }
            return tDgdt;
        }
    }
    // Retrieve phase-1 density field and store temporary to avoid referencing
    // destroyed objects
    const tmp<volScalarField> rho1Tmp = thermo1_->rho();
    const volScalarField& rho1Field = rho1Tmp();
    const scalarField& rho1Internal = rho1Field.internalField();
    scalar rho1Ref = rho1_.value();
    if (rho1Ref <= SMALL)
    {
        rho1Ref = Foam::gMax(rho1Internal);
    }
    forAll(dgdt, cellI)
    {
        const scalar source = phaseChangeSource_[cellI];
        if (Foam::mag(source) <= SMALL)
        {
            dgdt[cellI] = 0.0;
            continue;
        }
        scalar rhoCell = rho1Internal[cellI];
        if (rhoCell <= SMALL)
        {
            rhoCell = max(rho1Ref, Foam::SMALL);
        }
        rhoCell = max(rhoCell, Foam::SMALL);
        scalar localRate = -(ClVal*source)/(LVal*rhoCell);
        if (rateMax > 0)
        {
            localRate = max(min(localRate, rateMax), -rateMax);
        }
        dgdt[cellI] = localRate;
    }
    return tDgdt;
}
bool Foam::twoPhaseMixtureThermo::isochoric() const
{
    return thermo1_->isochoric() && thermo2_->isochoric();
}
namespace
{
    inline Foam::scalar massWeighted
    (
        const Foam::scalar alpha1,
        const Foam::scalar rho1,
        const Foam::scalar value1,
        const Foam::scalar alpha2,
        const Foam::scalar rho2,
        const Foam::scalar value2
    )
    {
        const Foam::scalar rhoMix =
            Foam::max(alpha1*rho1 + alpha2*rho2, Foam::SMALL);
        return
            (alpha1*rho1*value1 + alpha2*rho2*value2)
           /rhoMix;
    }

    // mass-weighted mixture value (alpha_1 rho_1 f_1 + alpha_2 rho_2 f_2)/rho
    template<class GetField>
    Foam::tmp<Foam::volScalarField> massWeightedVol
    (
        const Foam::volScalarField& a1,
        const Foam::volScalarField& a2,
        const Foam::rhoThermo& t1,
        const Foam::rhoThermo& t2,
        const GetField& get
    )
    {
        using namespace Foam;
        tmp<volScalarField> trho1 = t1.rho();
        tmp<volScalarField> trho2 = t2.rho();
        return
            (a1*trho1()*get(t1) + a2*trho2()*get(t2))
           /(a1*trho1() + a2*trho2() + dimensionedScalar("rhoMin", dimDensity, SMALL));
    }

    template<class GetField>
    Foam::tmp<Foam::scalarField> massWeightedPatch
    (
        const Foam::fvPatchScalarField& a1,
        const Foam::fvPatchScalarField& a2,
        const Foam::rhoThermo& t1,
        const Foam::rhoThermo& t2,
        const Foam::label patchi,
        const GetField& get
    )
    {
        using namespace Foam;
        tmp<scalarField> v1 = get(t1);
        tmp<scalarField> v2 = get(t2);
        tmp<scalarField> r1 = t1.rho(patchi);
        tmp<scalarField> r2 = t2.rho(patchi);
        scalarField result(v1().size(), 0.0);
        forAll(result, i)
        {
            result[i] =
                massWeighted(a1[i], r1()[i], v1()[i], a2[i], r2()[i], v2()[i]);
        }
        return tmp<scalarField>(new scalarField(std::move(result)));
    }

    template<class GetField>
    Foam::tmp<Foam::scalarField> massWeightedCells
    (
        const Foam::volScalarField& a1,
        const Foam::volScalarField& a2,
        const Foam::rhoThermo& t1,
        const Foam::rhoThermo& t2,
        const Foam::scalarField& p,
        const Foam::scalarField& T,
        const Foam::labelList& cells,
        const GetField& get
    )
    {
        using namespace Foam;
        tmp<scalarField> v1 = get(t1);
        tmp<scalarField> v2 = get(t2);
        tmp<scalarField> r1 = t1.rhoEoS(p, T, cells);
        tmp<scalarField> r2 = t2.rhoEoS(p, T, cells);
        scalarField result(cells.size(), 0.0);
        forAll(cells, i)
        {
            const label celli = cells[i];
            result[i] = massWeighted
            (
                a1[celli], r1()[i], v1()[i], a2[celli], r2()[i], v2()[i]
            );
        }
        return tmp<scalarField>(new scalarField(std::move(result)));
    }
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::he
(
    const volScalarField& p,
    const volScalarField& T
) const
{
    const volScalarField& alpha1Field = alpha1();
    const volScalarField& alpha2Field = alpha2();
    tmp<volScalarField> the1 = thermo1_->he(p, T);
    tmp<volScalarField> the2 = thermo2_->he(p, T);
    tmp<volScalarField> trho1 = thermo1_->rho();
    tmp<volScalarField> trho2 = thermo2_->rho();
    tmp<volScalarField> numerator =
        alpha1Field*trho1()*the1()
      + alpha2Field*trho2()*the2();
    tmp<volScalarField> denominator =
        alpha1Field*trho1()
      + alpha2Field*trho2();
    return numerator
       /
        (
            denominator
          + dimensionedScalar("rhoMin", dimDensity, Foam::SMALL)
        );
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::he
(
    const scalarField& p,
    const scalarField& T,
    const labelList& cells
) const
{
    const label nCells = cells.size();
    scalarField alpha1Field(nCells, 0.0);
    scalarField alpha2Field(nCells, 0.0);
    forAll(cells, i)
    {
        const label celli = cells[i];
        alpha1Field[i] = alpha1()[celli];
        alpha2Field[i] = alpha2()[celli];
    }
    tmp<scalarField> the1 = thermo1_->he(p, T, cells);
    tmp<scalarField> the2 = thermo2_->he(p, T, cells);
    tmp<scalarField> trho1 = thermo1_->rhoEoS(p, T, cells);
    tmp<scalarField> trho2 = thermo2_->rhoEoS(p, T, cells);
    scalarField result(nCells, 0.0);
    forAll(result, i)
    {
        result[i] = massWeighted
        (
            alpha1Field[i],
            trho1()[i],
            the1()[i],
            alpha2Field[i],
            trho2()[i],
            the2()[i]
        );
    }
    return tmp<scalarField>(new scalarField(std::move(result)));
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::he
(
    const scalarField& p,
    const scalarField& T,
    const label patchi
) const
{
    const fvPatchScalarField& alpha1Patch = alpha1().boundaryField()[patchi];
    const fvPatchScalarField& alpha2Patch = alpha2().boundaryField()[patchi];
    tmp<scalarField> the1 = thermo1_->he(p, T, patchi);
    tmp<scalarField> the2 = thermo2_->he(p, T, patchi);
    tmp<scalarField> trho1 = thermo1_->rho(patchi);
    tmp<scalarField> trho2 = thermo2_->rho(patchi);
    scalarField result(the1().size(), 0.0);
    forAll(result, facei)
    {
        result[facei] = massWeighted
        (
            alpha1Patch[facei],
            trho1()[facei],
            the1()[facei],
            alpha2Patch[facei],
            trho2()[facei],
            the2()[facei]
        );
    }
    return tmp<scalarField>(new scalarField(std::move(result)));
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::hc() const
{
    return alpha1()*thermo1_->hc() + alpha2()*thermo2_->hc();
}
namespace
{
    template<class RhoEval1, class RhoEval2, class HeEval1, class HeEval2, class CpEval1, class CpEval2>
    Foam::scalarField invertMassWeightedEnthalpy
    (
        const Foam::scalarField& h,
        const Foam::scalarField& p,
        const Foam::scalarField& T0,
        const Foam::scalarField& alpha1,
        const Foam::scalarField& alpha2,
        const RhoEval1& rhoEval1,
        const RhoEval2& rhoEval2,
        const HeEval1& heEval1,
        const HeEval2& heEval2,
        const CpEval1& cpEval1,
        const CpEval2& cpEval2
    )
    {
        Foam::scalarField T(T0);
        const Foam::scalar minAllowedT = Foam::SMALL;
        if (Foam::min(T) <= minAllowedT)
        {
            WarningInFunction
                << "Received non-positive initial temperature guess."
                << " Clamping to " << minAllowedT << " K to avoid"
                << " thermo inversion failure." << Foam::endl;

            forAll(T, i)
            {
                T[i] = Foam::max(T[i], minAllowedT);
            }
        }
        const Foam::label maxIter = 50;
        const Foam::scalar tol = 1e-6;
        bool converged = false;
        for (Foam::label iter = 0; iter < maxIter; ++iter)
        {
            Foam::tmp<Foam::scalarField> trho1 = rhoEval1(p, T);
            Foam::tmp<Foam::scalarField> trho2 = rhoEval2(p, T);
            Foam::tmp<Foam::scalarField> the1 = heEval1(p, T);
            Foam::tmp<Foam::scalarField> the2 = heEval2(p, T);
            Foam::tmp<Foam::scalarField> tcp1 = cpEval1(p, T);
            Foam::tmp<Foam::scalarField> tcp2 = cpEval2(p, T);
            Foam::scalar maxDeltaT = 0.0;
            forAll(T, i)
            {
                const Foam::scalar rho1 = trho1()[i];
                const Foam::scalar rho2 = trho2()[i];
                const Foam::scalar he1 = the1()[i];
                const Foam::scalar he2 = the2()[i];
                const Foam::scalar cp1 = tcp1()[i];
                const Foam::scalar cp2 = tcp2()[i];
                const Foam::scalar a1 = alpha1[i];
                const Foam::scalar a2 = alpha2[i];
                const Foam::scalar rhoMix = Foam::max(a1*rho1 + a2*rho2, Foam::SMALL);
                const Foam::scalar mixtureHe =
                    (a1*rho1*he1 + a2*rho2*he2)/rhoMix;
                const Foam::scalar mixtureCp =
                    (a1*rho1*cp1 + a2*rho2*cp2)/rhoMix;
                const Foam::scalar deltaT =
                    (mixtureHe - h[i])
                   /Foam::max(mixtureCp, Foam::SMALL);
                T[i] -= deltaT;
                maxDeltaT = Foam::max(maxDeltaT, Foam::mag(deltaT));
            }
            if (maxDeltaT < tol)
            {
                converged = true;
                break;
            }
        }
        if (!converged)
        {
            WarningInFunction
                << "THE() iteration reached the maximum number of iterations"
                << " without achieving the requested tolerance." << Foam::endl;
        }
        return T;
    }
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::THE
(
    const scalarField& h,
    const scalarField& p,
    const scalarField& T0,
    const labelList& cells
) const
{
    const label nCells = cells.size();
    scalarField alpha1Field(nCells, 0.0);
    scalarField alpha2Field(nCells, 0.0);
    forAll(cells, i)
    {
        const label celli = cells[i];
        alpha1Field[i] = alpha1()[celli];
        alpha2Field[i] = alpha2()[celli];
    }
    auto rhoEval1 = [&](const scalarField& pVals, const scalarField& TVals)
    {
        return thermo1_->rhoEoS(pVals, TVals, cells);
    };
    auto rhoEval2 = [&](const scalarField& pVals, const scalarField& TVals)
    {
        return thermo2_->rhoEoS(pVals, TVals, cells);
    };
    auto heEval1 = [&](const scalarField& pVals, const scalarField& TVals)
    {
        return thermo1_->he(pVals, TVals, cells);
    };
    auto heEval2 = [&](const scalarField& pVals, const scalarField& TVals)
    {
        return thermo2_->he(pVals, TVals, cells);
    };
    auto cpEval1 = [&](const scalarField& pVals, const scalarField& TVals)
    {
        return thermo1_->Cp(pVals, TVals, cells);
    };
    auto cpEval2 = [&](const scalarField& pVals, const scalarField& TVals)
    {
        return thermo2_->Cp(pVals, TVals, cells);
    };
    scalarField result = invertMassWeightedEnthalpy
    (
        h,
        p,
        T0,
        alpha1Field,
        alpha2Field,
        rhoEval1,
        rhoEval2,
        heEval1,
        heEval2,
        cpEval1,
        cpEval2
    );
    return tmp<scalarField>(new scalarField(std::move(result)));
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::THE
(
    const scalarField& h,
    const scalarField& p,
    const scalarField& T0,
    const label patchi
) const
{
    const fvPatchScalarField& alpha1Patch = alpha1().boundaryField()[patchi];
    const fvPatchScalarField& alpha2Patch = alpha2().boundaryField()[patchi];
    scalarField alpha1Field(alpha1Patch.size(), 0.0);
    scalarField alpha2Field(alpha2Patch.size(), 0.0);
    forAll(alpha1Field, facei)
    {
        alpha1Field[facei] = alpha1Patch[facei];
        alpha2Field[facei] = alpha2Patch[facei];
    }
    auto rhoEval1 = [&](const scalarField&, const scalarField&)
    {
        return thermo1_->rho(patchi);
    };
    auto rhoEval2 = [&](const scalarField&, const scalarField&)
    {
        return thermo2_->rho(patchi);
    };
    auto heEval1 = [&](const scalarField& pVals, const scalarField& TVals)
    {
        return thermo1_->he(pVals, TVals, patchi);
    };
    auto heEval2 = [&](const scalarField& pVals, const scalarField& TVals)
    {
        return thermo2_->he(pVals, TVals, patchi);
    };
    auto cpEval1 = [&](const scalarField& pVals, const scalarField& TVals)
    {
        return thermo1_->Cp(pVals, TVals, patchi);
    };
    auto cpEval2 = [&](const scalarField& pVals, const scalarField& TVals)
    {
        return thermo2_->Cp(pVals, TVals, patchi);
    };
    scalarField result = invertMassWeightedEnthalpy
    (
        h,
        p,
        T0,
        alpha1Field,
        alpha2Field,
        rhoEval1,
        rhoEval2,
        heEval1,
        heEval2,
        cpEval1,
        cpEval2
    );
    return tmp<scalarField>(new scalarField(std::move(result)));
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::Cp() const
{
    return massWeightedVol(alpha1(), alpha2(), *thermo1_, *thermo2_, [&](const rhoThermo& t) { return t.Cp(); });
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::Cp
(
    const scalarField& p,
    const scalarField& T,
    const label patchi
) const
{
    return massWeightedPatch
    (
        alpha1().boundaryField()[patchi], alpha2().boundaryField()[patchi],
        *thermo1_, *thermo2_, patchi,
        [&](const rhoThermo& t) { return t.Cp(p, T, patchi); }
    );
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::Cp
(
    const scalarField& p,
    const scalarField& T,
    const labelList& cells
) const
{
    return massWeightedCells
    (
        alpha1(), alpha2(), *thermo1_, *thermo2_, p, T, cells,
        [&](const rhoThermo& t) { return t.Cp(p, T, cells); }
    );
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::Cv() const
{
    return massWeightedVol(alpha1(), alpha2(), *thermo1_, *thermo2_, [&](const rhoThermo& t) { return t.Cv(); });
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::Cv
(
    const scalarField& p,
    const scalarField& T,
    const label patchi
) const
{
    return massWeightedPatch
    (
        alpha1().boundaryField()[patchi], alpha2().boundaryField()[patchi],
        *thermo1_, *thermo2_, patchi,
        [&](const rhoThermo& t) { return t.Cv(p, T, patchi); }
    );
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::rhoEoS
(
    const scalarField& p,
    const scalarField& T,
    const labelList& cells
) const
{
    return
        scalarField(alpha1(), cells)*thermo1_->rhoEoS(p, T, cells)
      + scalarField(alpha2(), cells)*thermo2_->rhoEoS(p, T, cells);
}
// Mixture gamma = Cp/Cv of the mass-weighted mixture (gamma is not a
// mass-additive quantity, so it is not mass-weighted itself).
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::gamma() const
{
    return Cp()/Cv();
}
// Mixture gamma = Cp/Cv of the mass-weighted mixture (gamma is not a
// mass-additive quantity, so it is not mass-weighted itself).
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::gamma
(
    const scalarField& p,
    const scalarField& T,
    const label patchi
) const
{
    return Cp(p, T, patchi)/Cv(p, T, patchi);
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::Cpv() const
{
    return massWeightedVol(alpha1(), alpha2(), *thermo1_, *thermo2_, [&](const rhoThermo& t) { return t.Cpv(); });
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::Cpv
(
    const scalarField& p,
    const scalarField& T,
    const label patchi
) const
{
    return massWeightedPatch
    (
        alpha1().boundaryField()[patchi], alpha2().boundaryField()[patchi],
        *thermo1_, *thermo2_, patchi,
        [&](const rhoThermo& t) { return t.Cpv(p, T, patchi); }
    );
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::CpByCpv() const
{
    // ratio of the mixture values (not mass-additive itself)
    return Cp()/Cpv();
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::CpByCpv
(
    const scalarField& p,
    const scalarField& T,
    const label patchi
) const
{
    return Cp(p, T, patchi)/Cpv(p, T, patchi);
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::W() const
{
    // 1/W = sum(Y_i/W_i) with the mass fractions Y_i = alpha_i rho_i / rho
    // (W is not mass-additive).
    tmp<volScalarField> trho1 = thermo1_->rho();
    tmp<volScalarField> trho2 = thermo2_->rho();
    const volScalarField m1(alpha1()*trho1());
    const volScalarField m2(alpha2()*trho2());
    return
        (m1 + m2 + dimensionedScalar("rhoMin", dimDensity, Foam::SMALL))
       /(m1/thermo1_->W() + m2/thermo2_->W());
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::nu() const
{
    return mu()/(alpha1()*thermo1_->rho() + alpha2()*thermo2_->rho());
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::nu
(
    const label patchi
) const
{
    return
        mu(patchi)
       /(
            alpha1().boundaryField()[patchi]*thermo1_->rho(patchi)
          + alpha2().boundaryField()[patchi]*thermo2_->rho(patchi)
        );
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::kappa() const
{
    return alpha1()*thermo1_->kappa() + alpha2()*thermo2_->kappa();
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::kappa
(
    const label patchi
) const
{
    return
        alpha1().boundaryField()[patchi]*thermo1_->kappa(patchi)
      + alpha2().boundaryField()[patchi]*thermo2_->kappa(patchi);
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::alphahe() const
{
    return
        alpha1()*thermo1_->alphahe()
      + alpha2()*thermo2_->alphahe();
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::alphahe
(
    const label patchi
) const
{
    return
        alpha1().boundaryField()[patchi]*thermo1_->alphahe(patchi)
      + alpha2().boundaryField()[patchi]*thermo2_->alphahe(patchi);
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::kappaEff
(
    const volScalarField& alphat
) const
{
    return
        alpha1()*thermo1_->kappaEff(alphat)
      + alpha2()*thermo2_->kappaEff(alphat);
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::kappaEff
(
    const scalarField& alphat,
    const label patchi
) const
{
    return
        alpha1().boundaryField()[patchi]*thermo1_->kappaEff(alphat, patchi)
      + alpha2().boundaryField()[patchi]*thermo2_->kappaEff(alphat, patchi);
}
Foam::tmp<Foam::volScalarField> Foam::twoPhaseMixtureThermo::alphaEff
(
    const volScalarField& alphat
) const
{
    return
        alpha1()*thermo1_->alphaEff(alphat)
      + alpha2()*thermo2_->alphaEff(alphat);
}
Foam::tmp<Foam::scalarField> Foam::twoPhaseMixtureThermo::alphaEff
(
    const scalarField& alphat,
    const label patchi
) const
{
    return
        alpha1().boundaryField()[patchi]*thermo1_->alphaEff(alphat, patchi)
      + alpha2().boundaryField()[patchi]*thermo2_->alphaEff(alphat, patchi);
}
bool Foam::twoPhaseMixtureThermo::read()
{
    if (psiThermo::read())
    {
        updateTwoTemperatureCache();        
        return interfaceProperties::read();
    }
    return false;
}
// ************************************************************************* //
