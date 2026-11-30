"""Regression of the optical inputs of the mesh-study case (constant/laserProperties): n = 1.7283, k = 2.8242
for Ti at 343 nm, glass index 1.5463 -> reflectivity 0.42832 and absorptionCoeff 1.03469e8 1/m."""
from optics.ti_optics import fresnel_R, absorption_coeff, absorbed_fraction


def test_case_reflectivity():
    assert abs(fresnel_R(1.7283, 2.8242, 1.5463) - 0.42832) < 1e-5


def test_case_absorption():
    assert abs(absorption_coeff(2.8242, 343e-9) / 1.03469e8 - 1) < 1e-5


def test_absorbed_fraction_is_one_minus_R():
    assert abs(absorbed_fraction(1.7283, 2.8242, 1.5463) - (1 - 0.42832)) < 1e-5


def test_case_nk_is_johnson_christy_at_343nm():
    from optics.ti_optics import nk_johnson_christy
    n, k = nk_johnson_christy(0.343)
    assert abs(n - 1.7283) < 1e-4 and abs(k - 2.8242) < 1e-4


def test_johnson_christy_on_a_data_row():
    from optics.ti_optics import nk_johnson_christy
    assert nk_johnson_christy(0.354) == (1.82, 2.87)
