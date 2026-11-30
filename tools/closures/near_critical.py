"""Reference implementation of the near-critical closures (docs/superpowers/plans/2026-11-30-near-critical-closure.md).
The solver's src/nearCriticalClosure.H mirrors these functions; tests/test_near_critical.py pins them.
SI units throughout; per unit mass where a gas constant enters (R_s = 174 J/(kg K) for Ti vapour).

p_sat_cc        Clausius-Clapeyron with constant L, through (T_b, p_b):  p = p_b exp[(L/R_s)(1/T_b - 1/T)]
p_sat_endpoint  two-point Clausius-Clapeyron through (T_b, p_b) and the critical point (T_c, p_c):
                    p = p_b exp[ln(p_c/p_b) (1/T_b - 1/T)/(1/T_b - 1/T_c)]   for T < T_c,   p = p_c for T >= T_c
                (no liquid-vapour coexistence above T_c). With p_c = p_sat_cc(T_c) it equals p_sat_cc below T_c.
latent_heat_watson  L(T) = L_b ((T_c - T)/(T_c - T_b))^n, n = 0.38 (Watson), 0 for T >= T_c
vdw_constants   van der Waals constants per unit mass from (T_c, p_c): a = 27 R_s^2 T_c^2/(64 p_c), b = R_s T_c/(8 p_c)
vdw_pressure    p = rho R_s T/(1 - b rho) - a rho^2
"""
import math


def p_sat_cc(T, L=9.1e6, Rs=174.0, Tb=3560.0, pb=101325.0):
    return pb * math.exp(L / Rs * (1 / Tb - 1 / T))


def p_sat_endpoint(T, Tc, pc, Tb=3560.0, pb=101325.0):
    if T >= Tc:
        return pc
    return pb * math.exp(math.log(pc / pb) * (1 / Tb - 1 / T) / (1 / Tb - 1 / Tc))


def latent_heat_watson(T, L_b=9.1e6, Tb=3560.0, Tc=8980.0, n=0.38):
    if T >= Tc:
        return 0.0
    return L_b * ((Tc - T) / (Tc - Tb)) ** n


def vdw_constants(Tc, pc, Rs=174.0):
    return 27 * Rs * Rs * Tc * Tc / (64 * pc), Rs * Tc / (8 * pc)


def vdw_pressure(rho, T, Tc, pc, Rs=174.0):
    a, b = vdw_constants(Tc, pc, Rs)
    return rho * Rs * T / (1 - b * rho) - a * rho * rho
