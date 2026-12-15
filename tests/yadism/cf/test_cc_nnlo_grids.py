import numpy as np
import pytest
from eko import constants

from yadism.coefficient_functions.heavy import cc_nnlo

KINDS = ["2", "L", "3"]
NF = 3
CHANNELS = ["ns_even", "ns_odd", "s", "g"]

# Regular parts (C2, CL, C3) at points between the nodes, from direct calls to the code
# ccdis-massive-nnlo v1.3.0 used to produce the grids, in the scheme and basis of the grids
# (mu = Q, a_s = alpha_s/(4 pi) with n_f flavors). keys: (z, xi, channel)
REGULAR = {
    (0.013, 1.7, "ns_even"): [-258.60795156, -131.44992317, -131.40355481],
    (0.013, 1.7, "ns_odd"): [-203.71822281, -97.62950585, -135.18253758],
    (0.013, 1.7, "s"): [577.79422979, 295.655332, -32.433063773],
    (0.013, 1.7, "g"): [1247.2298527, 586.99725778, -94.579087587],
    (0.3, 4.4, "ns_even"): [-254.81242486, -69.604619718, -183.02844485],
    (0.3, 4.4, "ns_odd"): [-253.29870406, -68.445583023, -183.53203795],
    (0.3, 4.4, "s"): [-19.133365785, -12.596913479, 6.1902535164],
    (0.3, 4.4, "g"): [-28.390453181, -39.057002494, -1.8498485264],
    (0.77, 25.0, "ns_even"): [-114.58932527, 67.973160351, -201.39694623],
    (0.77, 25.0, "ns_odd"): [-114.43440866, 68.02097288, -201.69813377],
    (0.77, 25.0, "s"): [-0.17248864994, -1.479398853, 5.110794645],
    (0.77, 25.0, "g"): [179.45241362, 77.322312379, -20.118182967],
    (0.05, 310.0, "ns_even"): [-1290.1076668, 7.8256311017, -1290.8972243],
    (0.05, 310.0, "ns_odd"): [-1273.8358489, 18.139525679, -1283.9574242],
    (0.05, 310.0, "s"): [-692.53032701, -95.354271421, 560.30163959],
    (0.05, 310.0, "g"): [-1315.1990448, -187.89185162, 1059.7099452],
    (0.95, 2300.0, "ns_even"): [-18545.723747, 256.61877597, -18811.062266],
    (0.95, 2300.0, "ns_odd"): [-18545.706782, 256.62183777, -18811.137394],
    (0.95, 2300.0, "s"): [-1.1216265085, -0.13810067713, 4.2181778863],
    (0.95, 2300.0, "g"): [540.77691069, 61.652117879, -651.07072501],
    (0.0002, 31000.0, "ns_even"): [-9805.8324512, 94.219343134, -9901.7502398],
    (0.0002, 31000.0, "ns_odd"): [-9374.5264938, 144.08796105, -10149.680616],
    (0.0002, 31000.0, "s"): [-648280.74744, -11997.106228, 671584.91556],
    (0.0002, 31000.0, "g"): [-1454986.6825, -26857.779273, 1508517.8981],
}

# Non-singlet channels, same source: singular part at z and local part, each for (C2, CL, C3).
# keys: (z, xi)
NON_SINGLET = {
    (0.013, 1.7): (
        [198.66748409, 71.302746909, 127.36473718],
        [-81.833604988, -65.522250639, -16.311354349],
    ),
    (0.3, 4.4): (
        [330.02540506, 59.987387558, 270.0380175],
        [19.511686356, -33.502372207, 53.014058563],
    ),
    (0.77, 25.0): (
        [1068.9043642, 46.086656289, 1022.8177079],
        [541.7409459, -2.8285438449, 544.56948974],
    ),
    (0.05, 310.0): (
        [1272.8839666, 2.8107280568, 1270.0732385],
        [3761.8664681, 5.2999148774, 3756.5665532],
    ),
    (0.95, 2300.0): (
        [10327.495107, 3.7704946518, 10323.724612],
        [11805.975609, 3.1849846793, 11802.790624],
    ),
    (0.0002, 31000.0): (
        [10726.542189, 0.30167752682, 10726.240512],
        [37355.295533, 0.89189334669, 37354.403639],
    ),
}

XIS = np.geomspace(0.1, 5e4, 30)


def singular(kind, z, xi):
    return (
        cc_nnlo.singular_coefficients(kind, NF)(xi)
        @ np.log1p(-z) ** np.arange(4)
        / (1.0 - z)
    )


def test_grid_files():
    nz, nxi = len(cc_nnlo.z_grid), len(cc_nnlo.xi_grid)
    for kind in KINDS:
        for channel in CHANNELS:
            grid = np.load(cc_nnlo.grid_path / f"C{kind}{channel}_nf{NF}_reg.npy")
            assert grid.shape == (nxi, nz)
            assert np.all(np.isfinite(grid))
        sing = np.load(cc_nnlo.grid_path / f"C{kind}ns_nf{NF}_sing.npy")
        loc = np.load(cc_nnlo.grid_path / f"C{kind}ns_nf{NF}_loc.npy")
        assert sing.shape == (nxi, 4)
        assert loc.shape == (nxi,)
        assert np.all(np.isfinite(sing)) and np.all(np.isfinite(loc))


def test_regular_reference():
    for (z, xi, channel), ref in REGULAR.items():
        res = [cc_nnlo.interpolator(f"C{kind}{channel}", NF)(xi, z) for kind in KINDS]
        np.testing.assert_allclose(res, ref, rtol=1e-3)


def test_regular_at_nodes():
    # at a node the interpolation returns the tabulated value
    for coeff in ["C2ns_even", "CLg", "C3s", "C2ns_odd"]:
        grid = np.load(cc_nnlo.grid_path / f"{coeff}_nf{NF}_reg.npy")
        for ixi, iz in [(0, 0), (10, 40), (33, 92), (65, 184), (50, 150)]:
            z = cc_nnlo.z_grid[iz]
            xi = cc_nnlo.xi_grid[ixi]
            np.testing.assert_allclose(
                cc_nnlo.interpolator(coeff, NF)(xi, z) * z * (1.0 - z),
                grid[ixi, iz],
                rtol=1e-10,
                atol=1e-12 * np.abs(grid).max(),
            )


def test_non_singlet_reference():
    for (z, xi), (sing, loc) in NON_SINGLET.items():
        np.testing.assert_allclose(
            [singular(kind, z, xi) for kind in KINDS], sing, rtol=5e-5
        )
        np.testing.assert_allclose(
            [cc_nnlo.local(kind, NF)(xi) for kind in KINDS], loc, rtol=5e-5
        )


def test_leading_threshold_logarithm():
    # the coefficient of [ln^3(1-z)/(1-z)]_+ is half the square of the NLO one, 8 CF: it does not
    # depend on the mass for F2, and is shared between FL and xF3 like the LO coefficient functions
    for xi in XIS:
        a3 = [cc_nnlo.singular_coefficients(kind, NF)(xi)[3] for kind in KINDS]
        np.testing.assert_allclose(a3[0], 32.0 * constants.CF**2, rtol=1e-8)
        # these two are interpolated in xi
        np.testing.assert_allclose(a3[1], a3[0] / (1.0 + xi), rtol=0, atol=1e-5 * a3[0])
        np.testing.assert_allclose(
            a3[2], a3[0] * xi / (1.0 + xi), rtol=0, atol=1e-5 * a3[0]
        )


def test_endpoint_sum():
    # singular and local parts: C2 = CL + C3
    for xi in XIS:
        a = [cc_nnlo.singular_coefficients(kind, NF)(xi) for kind in KINDS]
        np.testing.assert_allclose(a[0], a[1] + a[2], rtol=1e-7, atol=1e-6)
        loc = [cc_nnlo.local(kind, NF)(xi) for kind in KINDS]
        np.testing.assert_allclose(loc[0], loc[1] + loc[2], rtol=1e-7, atol=1e-6)


def test_edges_of_tabulated_region():
    for xi in [0.1, 5e4]:
        for z in [1e-6, 1.0 - 1e-10]:
            assert np.isfinite(cc_nnlo.interpolator("C2g", NF)(xi, z))
        assert np.all(np.isfinite(cc_nnlo.singular_coefficients("2", NF)(xi)))
        assert np.isfinite(cc_nnlo.local("2", NF)(xi))


def test_outside_tabulated_region():
    for xi in [0.09, 5.1e4, 1e6]:
        with pytest.raises(ValueError, match="xi"):
            cc_nnlo.interpolator("C2ns_even", NF)(xi, 0.1)
        with pytest.raises(ValueError, match="xi"):
            cc_nnlo.singular_coefficients("L", NF)(xi)
        with pytest.raises(ValueError, match="xi"):
            cc_nnlo.local("3", NF)(xi)
    for z in [1e-7, 1.0 - 1e-11]:
        with pytest.raises(ValueError, match="z ="):
            cc_nnlo.interpolator("C2ns_even", NF)(10.0, z)


def test_other_nf_not_available():
    # only the grids for three light flavors exist so far
    with pytest.raises(FileNotFoundError):
        cc_nnlo.interpolator("C2g", 4)
    with pytest.raises(FileNotFoundError):
        cc_nnlo.local("2", 5)
