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

# Convolution of the coefficient function at O(a_s^order) with the test function f below, for (F2, FL, F3),
# keyed by (channel, order, x, xi). From direct calls to ccdis-massive-nnlo v1.3.0, written by
# extras/heavy_cc_nnlo_cgl_grids/produce_test_reference.py.
REFERENCE = {
    ("q", 0, 0.02, 2.0): [2.0581272742, 0.686042424733, 1.37208484947],
    ("q", 0, 0.1, 10.0): [1.1553871373, 0.1050351943, 1.050351943],
    ("q", 0, 0.4, 300.0): [0.25944287774, 0.000861936470897, 0.258580941269],
    ("q", 1, 0.02, 2.0): [-2.01104748184, -4.32265155425, -2.04281850179],
    ("q", 1, 0.1, 10.0): [-5.12411009779, 0.415661417261, -6.68732745808],
    ("q", 1, 0.4, 300.0): [0.342505496786, 0.290501616615, 0.0160943001039],
    ("q", 2, 0.02, 2.0): [-163.384657227, -194.281444032, 22.4953396124],
    ("q", 2, 0.1, 10.0): [-42.0196584898, -14.5939901896, -38.5377927953],
    ("q", 2, 0.4, 300.0): [-20.753916063, 8.57345174996, -30.218224831],
    ("g", 1, 0.02, 2.0): [8.49734663683, 5.3392200623, -2.45126289817],
    ("g", 1, 0.1, 10.0): [1.61430153038, 1.29005324307, -1.69445308269],
    ("g", 1, 0.4, 300.0): [0.0890900296604, 0.0741047300917, -0.315503695048],
    ("g", 2, 0.02, 2.0): [-55.8954661246, -66.5837695851, -19.3254850327],
    ("g", 2, 0.1, 10.0): [32.799144677, 15.1601488636, -25.9264446399],
    ("g", 2, 0.4, 300.0): [14.3295130363, 4.55486569913, -15.7528014634],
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


def channel(module, name, kind, x, xi, nnlo=True):
    cls = module.NonSinglet if kind == "q" else module.Gluon
    return cls(MockESF(name, x, xi * M2HQ), 3, m2hq=M2HQ, nnlo=nnlo)


def convolution(rsl, x):
    """Convolution with f at x, as :func:`yadism.esf.conv.convolution` does it."""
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


def test_nnlo_is_optional():
    for module, name in zip(MODULES, NAMES):
        for kind in ["q", "g"]:
            assert channel(module, name, kind, 0.1, 10.0, nnlo=False)[2]() is None
            assert channel(module, name, kind, 0.1, 10.0)[2]() is not None


def test_local_part_absorbs_the_plus_distributions():
    # for a distribution defined on [0,1], loc(x) = C_loc - int_0^x C_sing
    x, xi = 0.3, 10.0
    for module, name in zip(MODULES, NAMES):
        rsl = channel(module, name, "q", x, xi)[2]()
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


@pytest.mark.parametrize("nnlo", [False, True])
def test_theory_key_reaches_the_channels(nnlo):
    esf = MockESF("F2_charm", 0.1, 10.0)
    esf.info = MockInfo("F2_charm", nnlo)
    esf.process = "CC"
    for kernel in hker.generate(esf, 3, 4):
        assert (kernel.coeff[2]() is not None) == nnlo
