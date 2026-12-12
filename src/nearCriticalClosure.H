/*---------------------------------------------------------------------------*\
Description
    Near-critical closures of the evaporating metal, header only.

    C++ mirror of tools/closures/near_critical.py (the tested reference,
    tests/test_near_critical.py): the same function names and argument
    order, SI units, per unit mass where a gas constant enters.

      p_sat_cc        Clausius-Clapeyron with constant L through (T_b, p_b):
                          p = p_b exp[(L/R_s)(1/T_b - 1/T)]
      p_sat_endpoint  two-point Clausius-Clapeyron through (T_b, p_b) and the
                      critical point (T_c, p_c):
                          p = p_b exp[ln(p_c/p_b) (1/T_b - 1/T)/(1/T_b - 1/T_c)]
                      for T < T_c, and p = p_c for T >= T_c (no liquid-vapour
                      coexistence above T_c)
      latent_heat_watson  L(T) = L_b ((T_c - T)/(T_c - T_b))^n, 0 for T >= T_c
      vdw_constants   a = 27 R_s^2 T_c^2/(64 p_c), b = R_s T_c/(8 p_c)
      vdw_pressure    p = rho R_s T/(1 - b rho) - a rho^2

    The Python functions default the material constants to titanium's; here
    they have no defaults, so the solver always passes the case's values.
    Only the Watson exponent n = 0.38 keeps its default.

\*---------------------------------------------------------------------------*/

#ifndef nearCriticalClosure_H
#define nearCriticalClosure_H

#include "scalar.H"
#include "Pair.H"

namespace Foam
{
namespace nearCritical
{

//- Clausius-Clapeyron saturation pressure [Pa], constant L [J/kg]
inline scalar p_sat_cc
(
    const scalar T,
    const scalar L,
    const scalar Rs,
    const scalar Tb,
    const scalar pb
)
{
    return pb*Foam::exp(L/Rs*(1.0/Tb - 1.0/T));
}


//- Two-point Clausius-Clapeyron through (Tb, pb) and (Tc, pc) [Pa];
//  pc for T >= Tc
inline scalar p_sat_endpoint
(
    const scalar T,
    const scalar Tc,
    const scalar pc,
    const scalar Tb,
    const scalar pb
)
{
    if (T >= Tc)
    {
        return pc;
    }
    return
        pb*Foam::exp
        (
            Foam::log(pc/pb)*(1.0/Tb - 1.0/T)/(1.0/Tb - 1.0/Tc)
        );
}


//- Watson latent heat [J/kg]; 0 for T >= Tc
inline scalar latent_heat_watson
(
    const scalar T,
    const scalar L_b,
    const scalar Tb,
    const scalar Tc,
    const scalar n = 0.38
)
{
    if (T >= Tc)
    {
        return 0.0;
    }
    return L_b*Foam::pow((Tc - T)/(Tc - Tb), n);
}


//- van der Waals constants per unit mass from the critical point:
//  first() = a [Pa m^6/kg^2], second() = b [m^3/kg]
inline Pair<scalar> vdw_constants
(
    const scalar Tc,
    const scalar pc,
    const scalar Rs
)
{
    return Pair<scalar>
    (
        27.0*Rs*Rs*Tc*Tc/(64.0*pc),
        Rs*Tc/(8.0*pc)
    );
}


//- van der Waals pressure [Pa] at density rho [kg/m^3] and temperature T [K]
inline scalar vdw_pressure
(
    const scalar rho,
    const scalar T,
    const scalar Tc,
    const scalar pc,
    const scalar Rs
)
{
    const Pair<scalar> ab = vdw_constants(Tc, pc, Rs);
    return rho*Rs*T/(1.0 - ab.second()*rho) - ab.first()*rho*rho;
}

} // End namespace nearCritical
} // End namespace Foam

#endif

// ************************************************************************* //
