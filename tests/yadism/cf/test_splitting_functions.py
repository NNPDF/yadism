import numpy as np
from eko import interpolation
from ekore import harmonics
from ekore.anomalous_dimensions.unpolarized.space_like import as1, as2
from scipy import integrate

from yadism.coefficient_functions import splitting_functions as sf
from yadism.esf import conv


def mellin_transform(rsl, N):
    """
    Mellin transformation

    Parameters
    ----------
        rsl : RSL
            integration kernel :math:`f(x)`
        N : complex
            transformation point

    Returns
    -------
        res : complex
            computed point
        err : complex
            error
    """

    def integrand_reg_sing(x):
        xToN = pow(x, N - 1) * rsl.reg(x, rsl.args["reg"]) + (
            pow(x, N - 1) - 1.0
        ) * rsl.sing(x, rsl.args["sing"])
        return xToN

    def integrand_reg(x):
        xToN = pow(x, N - 1) * rsl.reg(x, rsl.args["reg"])
        return xToN

    # do real + imaginary part seperately
    integrand = integrand_reg_sing
    if rsl.sing is None:
        integrand = integrand_reg
    r, re = integrate.quad(lambda x: np.real(integrand(x)), 0, 1, full_output=1)[:2]
    i, ie = integrate.quad(lambda x: np.imag(integrand(x)), 0, 1, full_output=1)[:2]
    if rsl.loc is not None:
        r += rsl.loc(0.0, rsl.args["loc"])
    result = complex(r, i)
    error = complex(re, ie)
    return result, error


class BenchmarkSFEKO:
    def benchmark_lo(self):
        for nf in [3, 4]:
            for n in [1.0 + 0j, 2.0 + 0j, 3.0 + 0j]:
                sx_cache = harmonics.cache.reset()
                # qq - gamma_qq(N=1)=0, so we need an atol
                y_qq = mellin_transform(sf.lo.pqq(nf), n)
                e_qq = -as1.gamma_ns(n, sx_cache)
                np.testing.assert_allclose(y_qq[0], e_qq, atol=1e-6)
                # qg
                y_qg = mellin_transform(sf.lo.pqg(nf), n)
                e_qg = -as1.gamma_qg(n, nf)
                np.testing.assert_allclose(y_qg[0], e_qg)
                # protect singlet likes
                if np.abs(n - 1.0) > 1e-5:
                    # gq
                    y_gq = mellin_transform(sf.nlo.pgq0(nf), n)
                    e_gq = -as1.gamma_gq(n)
                    np.testing.assert_allclose(y_gq[0], e_gq)
                    # gg
                    y_gg = mellin_transform(sf.nlo.pgg0(nf), n)
                    e_gg = -as1.gamma_gg(n, sx_cache, nf)
                    np.testing.assert_allclose(y_gg[0], e_gg)

    def benchmark_nlo(self):
        for nf in [3, 4]:
            for n in [1.0 + 0j, 2.0 + 0j, 3.0 + 0j]:
                sx_cache = harmonics.cache.reset()
                # nsm
                y_nsm = mellin_transform(sf.nlo.pnsm1(nf), n)
                e_nsm = -as2.gamma_nsm(n, nf, sx_cache)
                np.testing.assert_allclose(y_nsm[0], e_nsm, atol=2e-6)
                # nsp
                y_nsp = mellin_transform(sf.nlo.pnsp1(nf), n)
                e_nsp = -as2.gamma_nsp(n, nf, sx_cache)
                np.testing.assert_allclose(y_nsp[0], e_nsp, atol=2e-6)
                # protect singlet likes
                if np.abs(n - 1.0) > 1e-5:
                    # qq
                    y_qq = mellin_transform(sf.nlo.pqq1(nf), n)
                    e_qq = -(as2.gamma_nsp(n, nf, sx_cache) + as2.gamma_ps(n, nf))
                    np.testing.assert_allclose(y_qq[0], e_qq, atol=1e-6)
                    # qg
                    y_qg = mellin_transform(sf.nlo.pqg1(nf), n)
                    e_qg = -as2.gamma_qg(n, nf, sx_cache)
                    np.testing.assert_allclose(y_qg[0], e_qg)

    def benchmark_conv(self):
        for nf in [3, 4]:
            for n in [1.0 + 0j, 2.0 + 0j, 3.0 + 0j]:
                sx_cache = harmonics.cache.reset()
                # # qq*qq
                y_qqqq = mellin_transform(sf.nlo.pqq0_2(nf), n)
                e_qqqq = (-as1.gamma_ns(n, sx_cache)) * (-as1.gamma_ns(n, sx_cache))
                np.testing.assert_allclose(y_qqqq[0], e_qqqq, atol=1e-12)
                # qq*qg
                y_qqqg = mellin_transform(sf.nlo.pqq0pqg0(nf), n)
                e_qqqg = (-as1.gamma_ns(n, sx_cache)) * (-as1.gamma_qg(n, nf))
                np.testing.assert_allclose(y_qqqg[0], e_qqqg, atol=1e-12)
                # protect singlet likes
                if np.abs(n - 1.0) > 1e-5:
                    # qg*gq
                    y_qggq = mellin_transform(sf.nlo.pqg0pgq0(nf), n)
                    e_qggq = (-as1.gamma_qg(n, nf)) * (-as1.gamma_gq(n))
                    np.testing.assert_allclose(y_qggq[0], e_qggq, atol=1e-12)
                    # qg*gg
                    y_qggg = mellin_transform(sf.nlo.pqg0pgg0(nf), n)
                    e_qggg = (-as1.gamma_qg(n, nf)) * (-as1.gamma_gg(n, sx_cache, nf))
                    np.testing.assert_allclose(y_qggg[0], e_qggg, atol=1e-12)


# x-space checks
# --------------
# yadism convolves a kernel K = reg + [sing]_+ + c delta(1-z) with a function f as
#
#   (K \otimes f)(x) = int_x^1 dz { reg(z) f(x/z)/z + sing(z) [f(x/z)/z - f(x)] }
#                + loc(x) f(x),
#
# so the local part must be loc(x) = c - int_0^x sing(z) dz: it carries the
# [0, x] piece of the plus prescription. Mellin moments (the benchmarks above)
# only probe loc(0) = c, so they cannot detect a wrong x dependence of loc.
# The tests below check the x-space representation directly.

KERNELS_WITH_PLUS_PART = {
    "P_qq^(0)": sf.lo.pqq,
    "P_gg^(0)": sf.nlo.pgg0,
    "P_qq^(1)": sf.nlo.pqq1,
    "P_ns+^(1)": sf.nlo.pnsp1,
    "P_ns-^(1)": sf.nlo.pnsm1,
    "P_qq^(0) x P_qq^(0)": sf.nlo.pqq0_2,
}


def test_loc_compensates_sing():
    """loc(x) = loc(0) - int_0^x sing for every kernel with a plus distribution."""
    for nf in [3, 4, 5]:
        for kernel in KERNELS_WITH_PLUS_PART.values():
            rsl = kernel(nf)
            loc0 = rsl.loc(1e-300, rsl.args["loc"])
            for x in (0.01, 0.1, 0.5, 0.9, 0.99):
                integral = integrate.quad(
                    lambda z: rsl.sing(z, rsl.args["sing"]),
                    0.0,
                    x,
                    limit=200,
                    epsabs=1e-13,
                )[0]
                np.testing.assert_allclose(
                    rsl.loc(x, rsl.args["loc"]), loc0 - integral, rtol=1e-9, atol=1e-10
                )


# convolution of two LO kernels -> (first factor, second factor)
CONVOLUTIONS = {
    "pqq0_2": (sf.lo.pqq, sf.lo.pqq),
    "pqq0pqg0": (sf.lo.pqq, sf.lo.pqg),
    "pqg0pgg0": (sf.lo.pqg, sf.nlo.pgg0),
    "pqg0pgq0": (sf.lo.pqg, sf.nlo.pgq0),
}


def test_convolutions_in_x_space():
    """The analytic convolutions P_a^(0) x P_b^(0) used in the NNLO scale
    variations must equal the two LO kernels applied one after the other.

    The operators are computed on an interpolation grid with
    :func:`yadism.esf.conv.convolve_operator`, and applied to a smooth,
    PDF-like test function. The two sides differ by the interpolation error
    (a few permille on this grid), while a wrong x dependence of the local
    part gives differences of order one.
    """
    interpolator = interpolation.InterpolatorDispatcher(
        interpolation.make_grid(10, 30, x_min=1e-3), 4, mode_N=False
    )
    xgrid = interpolator.xgrid.raw
    pdf = xgrid**0.5 * (1.0 - xgrid) ** 3
    # away from the edges of the grid, where the interpolation is less precise
    inner = (xgrid > 0.01) & (xgrid < 0.95)
    for nf in [3, 5]:
        for name, (first, second) in CONVOLUTIONS.items():
            o_first = conv.convolve_operator(first(nf), interpolator)[0]
            o_second = conv.convolve_operator(second(nf), interpolator)[0]
            o_product = conv.convolve_operator(getattr(sf.nlo, name)(nf), interpolator)[
                0
            ]
            np.testing.assert_allclose(
                (pdf @ o_product)[inner], (pdf @ o_second @ o_first)[inner], rtol=1e-2
            )
