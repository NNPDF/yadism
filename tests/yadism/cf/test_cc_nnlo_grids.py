import numpy as np
import pytest
from eko import constants

from yadism.coefficient_functions.heavy import cc_nnlo

KINDS = ["2", "L", "3"]
CHANNELS = ["q", "qbar", "ps", "g"]

# Regular parts (C2, CL, C3) at points between the nodes, from direct calls to the code
# ccdis-massive-nnlo v1.3.0 used to produce the grids (n_h = 1, mu = Q, a_s = alpha_s/(4 pi)).
# keys: (z, xi, channel)
REGULAR = {
    (0.013, 1.7, "q"): [-235.62532041, -115.76139336, -135.94452183],
    (0.013, 1.7, "qbar"): [-27.444864375, -16.910208662, 1.8894913872],
    (0.013, 1.7, "ps"): [577.79422979, 295.655332, -32.433063773],
    (0.013, 1.7, "g"): [1244.0921787, 585.6483528, -94.44368344],
    (0.3, 4.4, "q"): [-258.80577904, -70.029965305, -185.41279144],
    (0.3, 4.4, "qbar"): [-0.75686040015, -0.57951834789, 0.25179654629],
    (0.3, 4.4, "ps"): [-19.133365785, -12.596913479, 6.1902535164],
    (0.3, 4.4, "g"): [-31.775874721, -40.91957343, -0.99947576641],
    (0.77, 25.0, "q"): [-78.961474947, 62.665459435, -159.25563447],
    (0.77, 25.0, "qbar"): [-0.077458307954, -0.023906264664, 0.15059376776],
    (0.77, 25.0, "ps"): [-0.17248864994, -1.479398853, 5.110794645],
    (0.77, 25.0, "g"): [177.08531587, 75.028608331, -15.833178661],
    (0.05, 310.0, "q"): [-1229.5011951, 12.205174649, -1224.5204429],
    (0.05, 310.0, "qbar"): [-8.1359089458, -5.1569472888, -3.469900029],
    (0.05, 310.0, "ps"): [-692.53032701, -95.354271421, 560.30163959],
    (0.05, 310.0, "g"): [-1350.7779519, -189.50124914, 1079.5187581],
    (0.95, 2300.0, "q"): [-16239.01674, 231.73069336, -16478.818299],
    (0.95, 2300.0, "qbar"): [-0.0084823937423, -0.0015308993774, 0.037564161047],
    (0.95, 2300.0, "ps"): [-1.1216265085, -0.13810067713, 4.2181778863],
    (0.95, 2300.0, "g"): [538.54885708, 59.763126632, -614.89644858],
    (0.0002, 31000.0, "q"): [-9430.8194476, 119.15262511, -9847.9733258],
    (0.0002, 31000.0, "qbar"): [-215.65297872, -24.93430896, 123.96518798],
    (0.0002, 31000.0, "ps"): [-648280.74744, -11997.106228, 671584.91556],
    (0.0002, 31000.0, "g"): [-1455161.5829, -26857.796393, 1508589.1684],
}

# Quark channel, same source: singular part at z and local part, each for (C2, CL, C3).
# keys: (z, xi)
QUARK = {
    (0.013, 1.7): (
        [197.84609126, 70.998527344, 126.84756392],
        [-77.533044186, -63.582423214, -13.950620972],
    ),
    (0.3, 4.4): (
        [328.68702433, 59.739539276, 268.94748506],
        [26.812749125, -31.327746971, 58.140496096],
    ),
    (0.77, 25.0): (
        [1100.8522666, 47.315421767, 1053.5368448],
        [514.77832316, -3.1484800576, 517.92680322],
    ),
    (0.05, 310.0): (
        [1173.253016, 2.4903713023, 1170.7626447],
        [3496.3345615, 4.634334539, 3491.700227],
    ),
    (0.95, 2300.0): (
        [9914.6215643, 3.5910624298, 9911.0305018],
        [11089.745784, 2.9200115554, 11086.825772],
    ),
    (0.0002, 31000.0): (
        [10382.983966, 0.29059536097, 10382.69337],
        [35557.565449, 0.84003717284, 35556.725412],
    ),
}

XIS = np.geomspace(0.1, 5e4, 30)


def singular(kind, z, xi):
    return (
        cc_nnlo.singular_coefficients(kind)(xi)
        @ np.log1p(-z) ** np.arange(4)
        / (1.0 - z)
    )


def test_grid_files():
    nz, nxi = len(cc_nnlo.logit_z_grid), len(cc_nnlo.log_xi_grid)
    nfine = len(cc_nnlo.log_xi_fine_grid)
    # the coarse nodes in xi are a subset of the fine ones
    np.testing.assert_allclose(
        cc_nnlo.log_xi_fine_grid[::4], cc_nnlo.log_xi_grid, rtol=0, atol=1e-12
    )
    for kind in KINDS:
        for channel in CHANNELS:
            grid = np.load(cc_nnlo.grid_path / f"C{kind}{channel}_reg.npy")
            assert grid.shape == (nxi, nz)
            assert np.all(np.isfinite(grid))
        sing = np.load(cc_nnlo.grid_path / f"C{kind}q_sing.npy")
        loc = np.load(cc_nnlo.grid_path / f"C{kind}q_loc.npy")
        assert sing.shape == (nfine, 4)
        assert loc.shape == (nfine,)
        assert np.all(np.isfinite(sing)) and np.all(np.isfinite(loc))


def test_regular_reference():
    for (z, xi, channel), ref in REGULAR.items():
        res = [cc_nnlo.interpolator(f"C{kind}{channel}")(z, xi) for kind in KINDS]
        np.testing.assert_allclose(res, ref, rtol=1e-3)


def test_regular_at_nodes():
    # at a node the interpolation returns the tabulated value
    for coeff in ["C2q", "CLg", "C3ps", "C2qbar"]:
        grid = np.load(cc_nnlo.grid_path / f"{coeff}_reg.npy")
        for ixi, iz in [(0, 0), (10, 40), (33, 92), (65, 184), (50, 150)]:
            z = 1.0 / (1.0 + np.exp(-cc_nnlo.logit_z_grid[iz]))
            xi = np.exp(cc_nnlo.log_xi_grid[ixi])
            np.testing.assert_allclose(
                cc_nnlo.interpolator(coeff)(z, xi) * z * (1.0 - z),
                grid[ixi, iz],
                rtol=1e-9,
                atol=1e-9 * np.abs(grid).max(),
            )


def test_quark_reference():
    for (z, xi), (sing, loc) in QUARK.items():
        np.testing.assert_allclose(
            [singular(kind, z, xi) for kind in KINDS], sing, rtol=1e-6
        )
        np.testing.assert_allclose(
            [cc_nnlo.local(kind)(xi) for kind in KINDS], loc, rtol=1e-6
        )


def test_leading_threshold_logarithm():
    # the coefficient of [ln^3(1-z)/(1-z)]_+ is half the square of the NLO one, 8 CF: it does not
    # depend on the mass for F2, and is shared between FL and xF3 like the LO coefficient functions
    for xi in XIS:
        a3 = [cc_nnlo.singular_coefficients(kind)(xi)[3] for kind in KINDS]
        np.testing.assert_allclose(a3[0], 32.0 * constants.CF**2, rtol=1e-8)
        np.testing.assert_allclose(a3[1], a3[0] / (1.0 + xi), rtol=1e-6)
        np.testing.assert_allclose(a3[2], a3[0] * xi / (1.0 + xi), rtol=1e-6)


def test_endpoint_sum():
    # singular and local parts: C2 = CL + C3
    for xi in XIS:
        a = [cc_nnlo.singular_coefficients(kind)(xi) for kind in KINDS]
        np.testing.assert_allclose(a[0], a[1] + a[2], rtol=1e-7, atol=1e-6)
        loc = [cc_nnlo.local(kind)(xi) for kind in KINDS]
        np.testing.assert_allclose(loc[0], loc[1] + loc[2], rtol=1e-7, atol=1e-6)


def test_edges_of_tabulated_region():
    for xi in [0.1, 5e4]:
        for z in [1e-6, 1.0 - 1e-10]:
            assert np.isfinite(cc_nnlo.interpolator("C2g")(z, xi))
        assert np.all(np.isfinite(cc_nnlo.singular_coefficients("2")(xi)))
        assert np.isfinite(cc_nnlo.local("2")(xi))


def test_outside_tabulated_region():
    for xi in [0.09, 5.1e4, 1e6]:
        with pytest.raises(ValueError, match="xi"):
            cc_nnlo.interpolator("C2q")(0.1, xi)
        with pytest.raises(ValueError, match="xi"):
            cc_nnlo.singular_coefficients("L")(xi)
        with pytest.raises(ValueError, match="xi"):
            cc_nnlo.local("3")(xi)
    for z in [1e-7, 1.0 - 1e-11]:
        with pytest.raises(ValueError, match="z ="):
            cc_nnlo.interpolator("C2q")(z, 10.0)
