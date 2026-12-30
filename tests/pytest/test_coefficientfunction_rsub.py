from ngsolve import CoefficientFunction, x


def test_complex_scalar_rsub():
    gamma = 1.0 + 0.2j
    phi = x
    result = gamma - phi
    expected = -phi + gamma
    point = result(0.25, 0.0, 0.0)
    expected_point = expected(0.25, 0.0, 0.0)
    assert abs(point - expected_point) < 1.0e-14
