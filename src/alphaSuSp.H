// Helper for assembling implicit/explicit source terms in the alpha equation
// using the same constructs as the upstream compressibleInterFoam solver.

tmp<volScalarField::Internal> Sp
(
    volScalarField::Internal::New
    (
        "Sp",
        mesh,
        dimensionedScalar("zeroSp", dimless/dimTime, 0)
    )
);

tmp<volScalarField::Internal> Su
(
    volScalarField::Internal::New
    (
        "Su",
        mesh,
        dimensionedScalar("zeroSu", dimless/dimTime, 0)
    )
);

scalar sourceMaxMag = alphaControls.lookupOrDefault<scalar>("sourceMaxMag", GREAT);

scalarField& SpField = Sp.ref();
scalarField& SuField = Su.ref();

const scalarField& alpha1Field = alpha1.internalField();
const scalarField& dgdtField = dgdt.internalField();

// Explosive boiling (explosiveBoiling): the part of dgdt that converts the
// superheated glass-side layer is applied as an explicit sink, so that the
// metal removed in the step is ~ m_dot V dt, the mass the pocket receives
// (exact for Sp = 0, before clipping: MULES divides the explicit source by
// 1/dt - Sp, so evaporation in the same cell, Sp < 0, removes
// r dt/(1 + |Sp| dt), and alpha is clipped to [0, 1] after the solve).
// Through the implicit form below it would be m_dot V dt/(1 + dt/tau)
// (sink rate alpha/tau, i.e. Sp = -1/tau). explosiveBoiling limits m_dot dt
// to the metal present (alpha rho). The metal actually lost is logged and
// checked (tools/benchmarks/check_explosive_balance.py, metal side).
const scalarField& explosiveRate = mixture.explosiveVolumetricRate();
const bool explosiveActive = mixture.explosiveActive();
// explicit source of the other phase change (condensation), recorded for
// the metal-side balance below (independent of the explosive sink)
scalarField suPhaseChange(explosiveActive ? SpField.size() : 0, Zero);

forAll(SpField, celli)
{
    scalar dgdtPhaseChange = dgdtField[celli];
    if (explosiveActive)
    {
        dgdtPhaseChange -= explosiveRate[celli];
        SuField[celli] -= explosiveRate[celli];
    }

    // Phase change (dgdt > 0 removes alpha1) combined with the compressibility
    // dilatation (dgdtComp > 0 adds alpha1, stock sign convention): fix.
    scalar rate = dgdtPhaseChange - dgdtComp[celli];

    if (sourceMaxMag < GREAT)
    {
        rate = Foam::max(Foam::min(rate, sourceMaxMag), -sourceMaxMag);
    }

    // dgdt > 0: evaporation (metal -> gas) removes alpha1 at rate dgdt;
    // dgdt < 0: condensation restores it.  Written in the bounded Weller
    // form used by upstream compressibleInterFoam: the implicit
    // coefficient must be NEGATIVE for MULES boundedness (the previous
    // positive "stabilizing" diagonal weakened the bound and injected a
    // spurious 2*Sp*alpha1 source).
    if (rate > 0.0)
    {
        // Sink proportional to alpha1: equals -rate at the current value
        // and shuts off smoothly as alpha1 -> 0.
        SpField[celli] -= rate/Foam::max(alpha1Field[celli], scalar(1e-4));
    }
    else if (rate < 0.0)
    {
        const scalar coeff =
            rate/Foam::max(1.0 - alpha1Field[celli], scalar(1e-4));

        SpField[celli] += coeff;   // negative (rate < 0)
        SuField[celli] -= coeff;   // positive source, bounded as alpha1 -> 1
        if (explosiveActive)
        {
            suPhaseChange[celli] -= coeff;
        }
    }
}

tmp<volScalarField> divU
(
    mesh.moving()
  ? fvc::div(phiCN() + mesh.phi())
  : fvc::div(phiCN())
);

// Explosive boiling, metal-side balance: the nominal metal-mass source of
// all the other terms of this alpha solve, (Sp + divU) alpha + the
// condensation part of Su (recorded separately, so an error in the
// explosive sink is not hidden), times rho_metal V dt (dt of this sub-cycle),
// accumulated over the sub-cycles of the final outer iteration. The metal
// lost in the step minus (-this) is the metal-side converted mass that
// explosiveBoiling::report() logs next to the converted mass.
if (explosiveActive && pimple.finalIter())
{
    const scalarField& divUField = divU().primitiveField();
    const scalarField& rhoMetalField = rho1.primitiveField();
    const scalarField& cellV = mesh.V().field();
    scalar otherSource = 0;
    forAll(SpField, celli)
    {
        otherSource +=
        (
            (SpField[celli] + divUField[celli])*alpha1Field[celli]
          + suPhaseChange[celli]
        )*rhoMetalField[celli]*cellV[celli];
    }
    explosiveOtherSource +=
        returnReduce(otherSource, sumOp<scalar>())*runTime.deltaTValue();
}
