"""Heavy charged-current channels against the code of :cite:`Caola:2026kvl`, order by order."""

import numpy as np
import pytest
import scipy.integrate

from yadism import observable_name as on
from yadism.coefficient_functions.heavy import f2_cc, f3_cc, fl_cc
from yadism.coefficient_functions.heavy import kernels as hker
from yadism.esf import conv

M2HQ = 1.51**2
MODULES = [f2_cc, fl_cc, f3_cc]
NAMES = ["F2_charm", "FL_charm", "F3_charm"]
CLASSES = {
    "ns_even": "NonSingletEven",
    "ns_odd": "NonSingletOdd",
    "s": "Singlet",
    "g": "Gluon",
}

# Convolution of the coefficient function at O(a_s^order) with the test function f below, for (F2, FL, F3),
# keyed by (channel, order, x, xi). From direct calls to ccdis-massive-nnlo v1.3.0, written by
# extras/heavy_cc_nnlo_cgl_grids/produce_test_reference.py.
REFERENCE = {
    ("ns_even", 0, 0.02, 2.0): [2.0581272742, 0.686042424733, 1.37208484947],
    ("ns_even", 0, 0.1, 10.0): [1.1553871373, 0.1050351943, 1.050351943],
    ("ns_even", 0, 0.4, 300.0): [0.25944287774, 0.000861936470897, 0.258580941269],
    ("ns_even", 1, 0.02, 2.0): [-2.01104748184, -4.32265155425, -2.04281850179],
    ("ns_even", 1, 0.1, 10.0): [-5.12411009779, 0.415661417261, -6.68732745808],
    ("ns_even", 1, 0.4, 300.0): [0.342505496786, 0.290501616615, 0.0160943001039],
    ("ns_even", 2, 0.02, 2.0): [-168.827951296, -199.956255151, 21.2972984505],
    ("ns_even", 2, 0.1, 10.0): [-50.3017546956, -14.226791318, -48.6132463532],
    ("ns_even", 2, 0.4, 300.0): [-19.457110669, 9.67541424717, -30.1472161302],
    ("ns_odd", 2, 0.02, 2.0): [-159.799965672, -192.601611236, 21.8054156266],
    ("ns_odd", 2, 0.1, 10.0): [-49.4691616543, -13.6850613508, -48.9931932609],
    ("ns_odd", 2, 0.4, 300.0): [-19.4459523333, 9.68076662575, -30.166835666],
    ("s", 2, 0.02, 2.0): [-36.4106067561, -28.7860678937, 8.11868568172],
    ("s", 2, 0.1, 10.0): [-9.98717986442, -6.7007357287, 7.09339704026],
    ("s", 2, 0.4, 300.0): [-0.451598172435, -0.137482005126, 0.68913532491],
    ("g", 1, 0.02, 2.0): [8.49734663683, 5.3392200623, -2.45126289817],
    ("g", 1, 0.1, 10.0): [1.61430153038, 1.29005324307, -1.69445308269],
    ("g", 1, 0.4, 300.0): [0.0890900296604, 0.0741047300917, -0.315503695048],
    ("g", 2, 0.02, 2.0): [-51.9688582156, -64.11652603, -20.4582090105],
    ("g", 2, 0.1, 10.0): [35.2771891033, 17.1404537747, -28.5275262459],
    ("g", 2, 0.4, 300.0): [14.6682798029, 4.83665053965, -16.9525110944],
}

# yadism has its own expressions at LO and NLO; at NNLO the grids are interpolated
RTOL = {0: 1e-10, 1: 1e-6, 2: 1e-4}


def f(y):
    return y**-0.2 * (1 - y) ** 3


class MockSF:
    def __init__(self, name):
        self.obs_name = on.ObservableName(name)


class MockESF:
    def __init__(self, name, x, Q2):
        self.info = MockSF(name)
        self.x = x
        self.Q2 = Q2


def channel(module, name, kind, x, xi):
    return getattr(module, CLASSES[kind])(MockESF(name, x, xi * M2HQ), 3, m2hq=M2HQ)


def convolution(rsl, x):
    """Convolution with f at x, as in :func:`yadism.esf.conv.convolution`."""
    res = 0.0
    if rsl.loc is not None:
        res += rsl.loc(x, rsl.args["loc"]) * f(x)

    def integrand(z):
        val = 0.0
        if rsl.reg is not None:
            val += rsl.reg(z, rsl.args["reg"]) * f(x / z) / z
        if rsl.sing is not None:
            val += rsl.sing(z, rsl.args["sing"]) * (f(x / z) / z - f(x))
        return val

    if rsl.reg is not None or rsl.sing is not None:
        upper = 1 - conv.eps_integration_border
        res += scipy.integrate.quad(
            integrand,
            x,
            upper,
            points=[0.5 * (1 + x)],
            epsabs=0,
            epsrel=1e-9,
            limit=400,
        )[0]
    return res


@pytest.mark.parametrize("key", REFERENCE)
def test_against_reference(key):
    kind, order, x, xi = key
    for module, name, ref in zip(MODULES, NAMES, REFERENCE[key]):
        rsl = channel(module, name, kind, x, xi)[order]()
        np.testing.assert_allclose(convolution(rsl, x), ref, rtol=RTOL[order])


def test_even_and_odd_differ_only_at_nnlo():
    for module, name in zip(MODULES, NAMES):
        even = channel(module, name, "ns_even", 0.1, 10.0)
        odd = channel(module, name, "ns_odd", 0.1, 10.0)
        for order in [0, 1]:
            assert convolution(even[order](), 0.1) == convolution(odd[order](), 0.1)
        assert convolution(even[2](), 0.1) != convolution(odd[2](), 0.1)
        # the pure singlet starts at NNLO
        singlet = channel(module, name, "s", 0.1, 10.0)
        assert singlet[0]() is None and singlet[1]() is None


def test_local_part_absorbs_the_plus_distributions():
    # for a distribution defined on [0,1], loc(x) = C_loc - int_0^x C_sing
    x, xi = 0.3, 10.0
    for module, name in zip(MODULES, NAMES):
        rsl = channel(module, name, "ns_even", x, xi)[2]()
        below = scipy.integrate.quad(lambda z: rsl.sing(z, rsl.args["sing"]), 0, x)[0]
        loc = lambda y: rsl.loc(y, rsl.args["loc"])
        np.testing.assert_allclose(loc(x), loc(0.0) - below, rtol=1e-10)


class MockInfo(MockSF):
    def __init__(self, name, nnlo):
        super().__init__(name)
        self.m2hq = [M2HQ, 4.92**2, 172.5**2]
        self.theory = {"heavy_cc_nnlo": nnlo}

        class CouplingConstants:
            obs_config = dict(projectilePID=12)

            @staticmethod
            def get_weight(*_args, **_kwargs):
                return 1.0

        self.coupling_constants = CouplingConstants()


@pytest.mark.parametrize("nnlo", [0, 1])
@pytest.mark.parametrize("ihq", [4, 5, 6])
def test_nnlo_only_for_charm_with_the_theory_key(nnlo, ihq):
    esf = MockESF("F2_total", 0.1, 10.0)
    esf.info = MockInfo("F2_total", nnlo)
    esf.process = "CC"
    kernels = hker.generate(esf, 3, ihq)
    assert [k.channel for k in kernels] == [
        "non-singlet",
        "gluon",
        "singlet",
        "non-singlet",
    ]
    for kernel in kernels:
        assert kernel.has_order(1)
        assert kernel.has_order(2) == bool(nnlo and ihq == 4)
