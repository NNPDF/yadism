"""Massless limit of the heavy charged-current coefficient functions at O(a_s^2).

The asymptotic coefficient functions of :cite:`Blumlein:2014fqa` (module ``asy.raw_cc``) are tested:

- against the Fortran code of :cite:`Caola:2026kvl` from which they were translated;
- through their Mellin moments, against the N-space expressions of :cite:`Blumlein:2014fqa`, which were
  derived separately from the x-space ones (reference values computed from the arXiv source of the paper);
- as the limit Q2 >> m^2 of the massive coefficient functions of :cite:`Caola:2026kvl` (the grids of
  ``heavy.cc_nnlo``), channel by channel and for F2, FL and xF3: the difference must vanish like m^2/Q2.
  The massive quark channel only reaches the limit with the process with three heavy quarks in the final
  state added, which is not in yadism yet: its contribution is taken from the code of :cite:`Caola:2026kvl`.

The values from the code of :cite:`Caola:2026kvl` (version 1.3.0) are printed by
``extras/heavy_cc_nnlo_cgl_grids/produce_asy_reference.py``.
"""

import numpy as np
import pytest
import scipy.integrate

from yadism.coefficient_functions.asy import f2_cc as af2
from yadism.coefficient_functions.asy import f3_cc as af3
from yadism.coefficient_functions.asy import fl_cc as afl
from yadism.coefficient_functions.asy import kernels as asy_kernels
from yadism.coefficient_functions.asy import raw_cc
from yadism.coefficient_functions.heavy import f2_cc as hf2
from yadism.coefficient_functions.heavy import f3_cc as hf3
from yadism.coefficient_functions.heavy import fl_cc as hfl
from yadism.coefficient_functions.partonic_channel import sing_from_distr_coeffs

from .test_cc_nnlo_kernels import M2HQ, MockESF, MockInfo, convolution

KINDS = {"F2": (hf2, af2), "FL": (hfl, afl), "F3": (hf3, af3)}

# Mellin moments N = 3, 5, 10 of the coefficient functions of Blumlein:2014fqa, from their N-space
# expressions, for nf = 3, mu = Q, in powers of a_s = alpha_s/(4 pi): (function, xi = Q2/m^2) -> values
MOMENTS_N = (3, 5, 10)
# fmt: off
MOMENTS = {
    ("2ns2p", 10.0): [24.610902553, 125.711952374, 446.416819975],
    ("2ns2p", 10000.0): [-87.2724592716, -35.6210533422, 217.363350295],
    ("2ns2m", 10.0): [24.7489695111, 125.744940363, 446.422024959],
    ("2ns2m", 10000.0): [-87.1343923135, -35.5880653533, 217.368555278],
    ("2ps2", 10.0): [-0.839297877025, 0.175787723261, 0.212680866196],
    ("2ps2", 10000.0): [-14.0859850058, -3.98390881208, -0.795856171997],
    ("2g2", 10.0): [6.7490975156, -4.12108507562, -15.3266394544],
    ("2g2", 10000.0): [133.790837895, 104.250870718, 61.1203357473],
    ("3ns2p", 10.0): [-15.7933290263, 91.3002631938, 421.107339677],
    ("3ns2p", 10000.0): [-127.676690851, -70.0327425225, 192.053869996],
    ("3ns2m", 10.0): [-15.8924693845, 91.252270487, 421.093608024],
    ("3ns2m", 10000.0): [-127.775831209, -70.0807352293, 192.040138343],
    ("3ps2", 10.0): [0.943792513339, 0.34833751321, 0.0919092646404],
    ("3ps2", 10000.0): [14.1904796421, 4.50803404855, 1.10044630283],
    ("3g2", 10.0): [-15.1643857716, -12.0019607256, -8.44094001144],
    ("3g2", 10000.0): [-136.475247697, -115.982192316, -81.8903116898],
}

# The functions of raw_cc in the code of Caola:2026kvl (process 2, mu = Q, nf = 3), at z = FORTRAN_Z (the
# delta part: one value; cns2_plus: the function whose plus distribution enters): (function, xi) -> values
FORTRAN_Z = (0.01, 0.3, 0.9)
FORTRAN = {
    ("c2ns2p_reg", 10.0): [87.9192528845, -153.762419739, 335.235734073],
    ("cns2_delta", 10.0): [-58.4421623449],
    ("cns2_plus", 10.0): [-7.9853979442, 216.533724295, -449.886123548],
    ("clns2p_reg", 10.0): [42.4941049349, -19.5824044923, 147.123843899],
    ("c3ns2p_reg", 10.0): [17.5491451474, -135.13275352, 176.395772827],
    ("c2ns2m_reg", 10.0): [146.449159417, -151.241648856, 335.276238879],
    ("clns2m_reg", 10.0): [64.108595932, -18.0631320413, 147.136989148],
    ("c3ns2m_reg", 10.0): [16.737119752, -135.461269589, 176.243822146],
    ("c2ps2_reg", 10.0): [-283.592689049, -32.0642652231, 3.13702139965],
    ("clps2_reg", 10.0): [-330.206552416, -21.0114166232, -0.51844861738],
    ("c3ps2_reg", 10.0): [165.87779724, 9.66812063288, 1.00368323059],
    ("c2g2_reg", 10.0): [-480.090284214, -56.1724085309, 133.647136363],
    ("clg2_reg", 10.0): [-693.030064234, -76.688045682, 80.7840494653],
    ("c3g2_reg", 10.0): [278.231548897, -10.3550659299, -54.8806133117],
    ("c2ns2p_reg", 10000.0): [-44.2419586162, -255.467904551, 234.894632567],
    ("cns2_delta", 10000.0): [44.5256864073],
    ("cns2_plus", 10000.0): [207.727999233, 402.27625056, 580.482410562],
    ("clns2p_reg", 10000.0): [42.4941049349, -19.5824044923, 147.123843899],
    ("c3ns2p_reg", 10000.0): [-114.612066353, -236.838238332, 76.054671321],
    ("c2ns2m_reg", 10000.0): [14.2879479167, -252.947133668, 234.935137373],
    ("clns2m_reg", 10000.0): [64.108595932, -18.0631320413, 147.136989148],
    ("c3ns2m_reg", 10000.0): [-115.424091749, -237.166754401, 75.90272064],
    ("c2ps2_reg", 10000.0): [-9966.46126791, -205.942542343, -7.56653708407],
    ("clps2_reg", 10000.0): [-330.206552416, -21.0114166232, -0.51844861738],
    ("c3ps2_reg", 10000.0): [9848.7463761, 183.546397752, 11.7072417143],
    ("c2g2_reg", 10000.0): [-21588.8232758, -206.234634612, 692.379287961],
    ("clg2_reg", 10000.0): [-659.585601673, -69.7760051114, 80.796983429],
    ("c3g2_reg", 10000.0): [21437.6416485, 149.394094048, -591.018443033],
}

# Convolution with f of the three-charm process (W+ s -> c c cbar) of Caola:2026kvl at O(a_s^2), for
# the incoming quark: (x, xi) -> (F2, FL, F3)
THREE_CHARM = {
    (0.01, 100.0): [151.0446851, 22.84460005, 100.6009765],
    (0.01, 50000.0): [1433.025019, 65.35151984, 1300.917077],
    (0.1, 100.0): [17.68764958, 3.61884244, 12.14196103],
    (0.1, 50000.0): [416.1750805, 17.18195804, 392.1488406],
    (0.4, 100.0): [0.5350580756, 0.09947454157, 0.4138239381],
    (0.4, 50000.0): [54.52334066, 1.301817704, 53.05545936],
}
# fmt: on
XI_FAR, XI_NEAR = 5e4, 100.0
# largest relative difference at XI_FAR, for each order: the power corrections of the quark channel at NLO
# are enhanced at large x (about 30 m^2/Q2 at x = 0.4), where its convolution is small
LIMIT_RTOL = {1: 1e-2, 2: 1e-3}


def massive_and_asymptotic(kind, channel, x, xi, order):
    """Convolutions of the massive and asymptotic coefficient functions of a yadism channel.

    The massive one is convoluted at its own point x/lambda, as in yadism.
    """
    heavy, asy = KINDS[kind]
    name = f"{kind}_charm"
    massive = getattr(heavy, channel)(MockESF(name, x, xi * M2HQ), 3, m2hq=M2HQ)
    asymptotic = getattr(asy, f"Asy{channel}")(
        MockESF(name, x, xi * M2HQ), 3, m2hq=M2HQ, cc_nnlo=True
    )
    return (
        convolution(massive[order](), massive.convolution_point()),
        convolution(asymptotic[order](), x),
    )


def physical_channel(kind, channel, x, xi, order):
    """Massive and asymptotic convolutions for an incoming quark, antiquark, pure singlet or gluon.

    yadism has C_even = C_q + C_qbar and C_odd = C_q - C_qbar.
    """
    if channel in ("q", "qbar"):
        even = massive_and_asymptotic(kind, "NonSingletEven", x, xi, order)
        odd = massive_and_asymptotic(kind, "NonSingletOdd", x, xi, order)
        sign = 1 if channel == "q" else -1
        return tuple((e + sign * o) / 2 for e, o in zip(even, odd))
    yadism_channel = {"s": "Singlet", "g": "Gluon"}[channel]
    return massive_and_asymptotic(kind, yadism_channel, x, xi, order)


@pytest.mark.parametrize("x", [0.01, 0.1, 0.4])
@pytest.mark.parametrize("kind", list(KINDS))
@pytest.mark.parametrize(
    "channel, order",
    [("q", 1), ("g", 1), ("q", 2), ("qbar", 2), ("s", 2), ("g", 2)],
)
def test_massless_limit(channel, order, kind, x):
    """The massive coefficient function tends to the asymptotic one, like m^2/Q2 (up to logarithms)."""
    differences = {}
    for xi in (XI_NEAR, XI_FAR):
        massive, asymptotic = physical_channel(kind, channel, x, xi, order)
        if channel == "q" and order == 2:
            massive += THREE_CHARM[(x, xi)][list(KINDS).index(kind)]
        differences[xi] = massive - asymptotic
    # the two agree at large Q2 ...
    assert abs(differences[XI_FAR]) < LIMIT_RTOL[order] * (
        abs(massive) + abs(asymptotic)
    )
    # ... and the difference is a power correction, not a logarithm or a constant
    assert abs(differences[XI_FAR]) < 0.1 * abs(differences[XI_NEAR])


def test_massless_limit_needs_the_three_charm_process():
    """Without it the difference in the quark channel grows with ln(Q2/m^2)."""
    x = 0.1
    for kind in KINDS:
        near = np.subtract(*physical_channel(kind, "q", x, XI_NEAR, 2))
        far = np.subtract(*physical_channel(kind, "q", x, XI_FAR, 2))
        assert abs(far) > abs(near)


@pytest.mark.parametrize("key", MOMENTS)
def test_moments_against_n_space(key):
    """Mellin moments, before the decoupling term, against the N-space expressions.

    The non-singlet distributions enter in the form used by yadism (raw_cc.cns2_distr_coeffs), so that
    their coefficients are tested as well.
    """
    name, xi = key
    L = np.log(xi)
    reg = getattr(raw_cc, f"c{name}_reg")
    distr = name[1:3] == "ns"
    coeffs = raw_cc.cns2_distr_coeffs(L, 3)

    def regular(z):
        res = reg(z, L, 3)
        if distr:
            res += raw_cc.cns2_plus_rest(z, L, 3)
        return res

    def integral(fnc):
        return scipy.integrate.quad(
            fnc, 0, 1, epsabs=0, epsrel=1e-12, limit=400, points=[0.5]
        )[0]

    for n, ref in zip(MOMENTS_N, MOMENTS[key]):
        moment = integral(lambda z: z ** (n - 1) * regular(z))
        if distr:
            moment += coeffs[0] + integral(
                lambda z: (z ** (n - 1) - 1) * sing_from_distr_coeffs(z, coeffs[1:])
            )
        np.testing.assert_allclose(moment, ref, rtol=1e-9)


@pytest.mark.parametrize("key", FORTRAN)
def test_against_fortran(key):
    """The functions of raw_cc against the code of Caola:2026kvl from which they were translated.

    The plus part of that code is compared with the rest plus the distributions of cns2_distr_coeffs.
    """
    name, xi = key
    L = np.log(xi)
    if name == "cns2_delta":
        values = [raw_cc.cns2_delta(L, 3)]
    elif name == "cns2_plus":
        a = raw_cc.cns2_distr_coeffs(L, 3)[1:]
        values = [
            raw_cc.cns2_plus_rest(z, L, 3) + sing_from_distr_coeffs(z, a)
            for z in FORTRAN_Z
        ]
    else:
        values = [getattr(raw_cc, name)(z, L, 3) for z in FORTRAN_Z]
    np.testing.assert_allclose(values, FORTRAN[key], rtol=1e-10, atol=1e-10)


@pytest.mark.parametrize("nnlo", [0, 1])
@pytest.mark.parametrize("ihq", [4, 5, 6])
def test_nnlo_only_for_charm_with_the_theory_key(nnlo, ihq):
    """The channels of heavy.kernels.generate; the O(a_s^2) term only with the key, and for charm."""
    esf = MockESF("F2_total", 0.1, 1e3 * M2HQ)
    esf.info = MockInfo("F2_total", nnlo)
    esf.process = "CC"
    kernels = asy_kernels.generate_heavy_asy(esf, 3, 0, ihq)
    assert [k.channel for k in kernels] == [
        "non-singlet",
        "gluon",
        "singlet",
        "non-singlet",
    ]
    for kernel in kernels:
        assert (kernel.coeff[2]() is not None) == bool(nnlo and ihq == 4)
        # the quark channels keep the N3LO of light, as before the O(a_s^2) terms were added
        assert (kernel.coeff[3]() is not None) == (kernel.channel == "non-singlet")
