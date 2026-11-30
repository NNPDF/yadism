"""Renormalisation-group check of the NNLO factorisation-scale logarithms.

A structure function does not depend on the factorisation scale mu_F. Write it
with mu_R = Q and L = ln(mu_F^2/Q^2) as

    F = sum_n a_s^n c_n(L) (x) f(mu_F),        a_s = alpha_s(Q)/(4 pi),

and expand the PDFs around Q with DGLAP, df/dL = a_s(mu_F) P0 (x) f + ...:

    f(mu_F) = f + L a_s P0 (x) f + L^2/2 a_s^2 (P0 (x) P0 - beta0 P0) (x) f + O(a_s^3).

Requiring dF/dL = 0 order by order fixes the logarithms of the coefficient
functions in terms of lower orders. At O(a_s) the L term is -c0 (x) P0, and at
O(a_s^2) the L^2 term is

    B = 1/2 (c0 (x) P0 (x) P0 + beta0 c0 (x) P0).

yadism generates these terms from the splitting functions and stores them as
separate orders, keyed by powers of ln(Q^2/mu_F^2) = -L: (1, 0, 0, 1) for the
NLO term and (2, 0, 0, 2) for the NNLO L^2 term.

This test builds the right-hand side independently. A_F[h] = c0 (x) P0 (x) h is
taken from yadism's NLO term, which is tested elsewhere. P0 (x) f is computed by
quadrature from the textbook LO splitting functions, written out below, so no
yadism NNLO kernel enters the reference. Then

    B = 1/2 A_F[P0 (x) f] + 1/2 beta0 A_F[f].

The PDFs are smooth analytic toy functions, so no PDF set is needed. Only
massless structure functions are used, to keep the test fast. The quark and
gluon channels are tested separately: only the quark channel involves
P_qq^(0) x P_qq^(0).

The LO splitting functions are those of G. Altarelli and G. Parisi,
Nucl. Phys. B126 (1977) 298, multiplied by 2 because they are written for an
expansion in alpha_s/(2 pi) and here a_s = alpha_s/(4 pi).
"""

import warnings

import numpy as np
import pytest
from eko import interpolation
from scipy import integrate

import yadism

CF, CA, TR, NF = 4.0 / 3.0, 3.0, 0.5, 3
BETA0 = 11.0 / 3.0 * CA - 4.0 / 3.0 * TR * NF
QUARKS = (-3, -2, -1, 1, 2, 3)
# different normalisations, so that the flavour structure of the observable matters
QUARK_NORMS = {-3: 0.3, -2: 0.5, -1: 0.6, 1: 1.2, 2: 2.0, 3: 0.4}
CHANNELS = {"quark": set(QUARKS), "gluon": {21}}
XS = [0.05, 0.3]
Q2 = 10.0


def toy_pdf(pid, keep):
    """Number density f(y) of a toy PDF; flavours not in `keep` are zero."""
    if pid not in keep:
        return lambda y: 0.0
    if pid == 21:
        return lambda y: 2.0 * y**-0.5 * (1.0 - y) ** 5
    norm = QUARK_NORMS[pid]
    return lambda y: norm * y**-0.5 * (1.0 - y) ** 3


def _quad(func, lo, hi):
    return integrate.quad(func, lo, hi, epsabs=1e-13, epsrel=1e-10, limit=200)[0]


def p0_convolution(f, x):
    """(P0 (x) f)(x) for every flavour, from the textbook LO splitting functions.

    P_qq = 2 CF [(1 + z^2)/(1 - z)]_+ (the plus prescription contains the delta term),
    P_qg = 2 TR (z^2 + (1 - z)^2) per quark flavour,
    P_gq = 2 CF (1 + (1 - z)^2)/z,
    P_gg = 4 CA [z/(1 - z)_+ + (1 - z)/z + z (1 - z)] + beta0 delta(1 - z).
    The plus distributions are integrated over [x, 1], with the [0, x] part
    added analytically.
    """
    g = f[21]
    out = {}
    from_gluon = _quad(lambda z: 2 * TR * (z * z + (1 - z) ** 2) * g(x / z) / z, x, 1)
    for a in QUARKS:
        fa = f[a]
        plus = _quad(lambda z: (1 + z * z) / (1 - z) * (fa(x / z) / z - fa(x)), x, 1)
        # [0, x] part of the plus prescription:
        # int_0^x (1 + z^2)/(1 - z) dz = -x - x^2/2 - 2 ln(1 - x)
        local = fa(x) * (x + x * x / 2 + 2 * np.log(1 - x))
        out[a] = 2 * CF * (plus + local) + from_gluon

    def singlet(y):
        return sum(f[a](y) for a in QUARKS)

    from_quarks = _quad(
        lambda z: 2 * CF * (1 + (1 - z) ** 2) / z * singlet(x / z) / z, x, 1
    )
    # z/(1-z)_+ = [1/(1-z)]_+ - 1, so the regular part is 1/z - 2 + z - z^2
    reg = _quad(lambda z: (1 / z - 2 + z - z * z) * g(x / z) / z, x, 1)
    plus = _quad(lambda z: (g(x / z) / z - g(x)) / (1 - z), x, 1)
    out[21] = from_quarks + 4 * CA * (reg + plus + g(x) * np.log(1 - x)) + BETA0 * g(x)
    return out


def theory_card():
    return {
        "PTO": 2,
        "CKM": "0.97435 0.22500 0.00369 0.221 0.975 0.04182 0.00857 0.04110 0.99912",
        "GF": 1.1663787e-05,
        "MP": 0.938,
        "MW": 80.398,
        "MZ": 91.1876,
        "alphaqed": 0.007496252,
        "FNS": "FFNS",
        "NfFF": 3,
        "Q0": 1.65,
        "nf0": 3,
        "Qref": 1.51,
        "nfref": 3,
        "alphas": 0.3,
        "MaxNfAs": 3,
        "MaxNfPdf": 3,
        "QED": 0,
        "HQ": "POLE",
        "mc": 1.51,
        "mb": 4.92,
        "mt": 172.5,
        "XIF": 1.0,
        "XIR": 1.0,
        "IC": 0,
        "TMC": 0,
        "n3lo_cf_variation": 0,
        "ModEv": "EXA",
    }


def observable_card(process):
    return {
        "prDIS": process,
        "ProjectileDIS": "neutrino" if process == "CC" else "electron",
        "TargetDIS": "proton",
        "PolarizationDIS": 0.0,
        "PropagatorCorrection": 0.0,
        "NCPositivityCharge": None,
        "interpolation_is_log": True,
        "interpolation_polynomial_degree": 4,
        "interpolation_xgrid": interpolation.make_grid(30, 20).tolist(),
        "observables": {"F2_light": [{"x": x, "Q2": Q2, "y": 0.0} for x in XS]},
    }


@pytest.fixture(scope="module", params=["NC", "CC"])
def yadism_output(request):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return request.param, yadism.run_yadism(
            theory_card(), observable_card(request.param)
        )


@pytest.mark.parametrize("channel", list(CHANNELS))
def test_nnlo_lnmuf2_term_from_rge(yadism_output, channel):
    _process, out = yadism_output
    pids = list(out["pids"])
    xgrid = out["xgrid"]["grid"]
    keep = CHANNELS[channel]
    f = {p: toy_pdf(p, keep) for p in QUARKS + (21,)}
    # PDFs and P0 (x) PDFs on the interpolation grid, in yadism's flavour basis
    pdf = np.zeros((len(pids), len(xgrid)))
    p0_pdf = np.zeros_like(pdf)
    for j, x in enumerate(xgrid):
        if x >= 1.0:
            continue
        for pid, value in p0_convolution(f, x).items():
            i = pids.index(pid) if pid in pids else pids.index(0)
            pdf[i, j] = f[pid](x)
            p0_pdf[i, j] = value
    for k, _x in enumerate(XS):
        orders = out["F2_light"][k].orders
        nlo_log = orders[(1, 0, 0, 1)][0]
        nnlo_log2 = orders[(2, 0, 0, 2)][0]
        expected = 0.5 * np.einsum("aj,aj", nlo_log, p0_pdf) + 0.5 * BETA0 * np.einsum(
            "aj,aj", nlo_log, pdf
        )
        # the tolerance covers the x-grid interpolation (~4e-4 at x = 0.05)
        np.testing.assert_allclose(
            np.einsum("aj,aj", nnlo_log2, pdf), expected, rtol=2e-3
        )
