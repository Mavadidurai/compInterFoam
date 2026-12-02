"""Reference values of the near-critical closures (plan docs/superpowers/plans/2026-11-30-near-critical-closure.md,
Task 2). Constants of the mesh-study case: L = 9.1e6 J/kg, R_s = 174 J/(kg K), 1 atm at T_b = 3560 K; T_c = 8980 K."""
from closures.near_critical import (p_sat_cc, p_sat_endpoint, latent_heat_watson, vdw_pressure, vdw_constants)

PC_BRACKET = (3.59313e8, 7.18626e8, 1.43725e9)   # 0.5, 1, 2 x p_CC(T_c)


def test_cc_regression():
    assert abs(p_sat_cc(10000) / 1.30164e9 - 1) < 1e-5
    assert abs(p_sat_cc(8980) / 7.18626e8 - 1) < 1e-5


def test_endpoint_through_both_points():
    for pc in PC_BRACKET:
        assert abs(p_sat_endpoint(3560, 8980, pc) / 101325 - 1) < 1e-12
        assert abs(p_sat_endpoint(8980, 8980, pc) / pc - 1) < 1e-12
        assert p_sat_endpoint(12000, 8980, pc) == pc


def test_endpoint_continuous_at_Tc():
    for pc in PC_BRACKET:
        assert abs(p_sat_endpoint(8980 - 1e-6, 8980, pc) / pc - 1) < 1e-9


def test_endpoint_equals_cc_when_pc_is_cc_value():
    for T in (1941, 5000, 8082):
        assert abs(p_sat_endpoint(T, 8980, p_sat_cc(8980)) / p_sat_cc(T) - 1) < 1e-12


def test_endpoint_values():
    assert abs(p_sat_endpoint(8082, 8980, 3.59313e8) / 1.97883e8 - 1) < 1e-4
    assert abs(p_sat_endpoint(8082, 8980, 1.43725e9) / 7.15369e8 - 1) < 1e-4


def test_endpoint_increases_with_T_below_Tc():
    for pc in PC_BRACKET:
        ps = [p_sat_endpoint(T, 8980, pc) for T in range(1941, 8980, 250)]
        assert all(b > a for a, b in zip(ps, ps[1:]))


def test_watson():
    assert latent_heat_watson(3560) == 9.1e6 and latent_heat_watson(8980) == 0.0
    assert latent_heat_watson(10000) == 0.0
    assert 0 < latent_heat_watson(8082) < 9.1e6


def test_vdw():
    a, b = vdw_constants(8980, 7.18626e8)
    assert abs(b / 2.718e-4 - 1) < 1e-3 and abs(a / 1433 - 1) < 1e-3
    rc = 1 / (3 * b)
    assert abs(vdw_pressure(rc, 8980, 8980, 7.18626e8) / 7.18626e8 - 1) < 1e-12
