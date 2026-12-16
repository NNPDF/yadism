r"""Harmonic polylogarithms up to weight three, for the asymptotic charged-current coefficient functions.

The functions are the Goncharov polylogarithms

.. math::
    G(a, \vec w; t) = \int_0^t \frac{ds}{s - a} G(\vec w; s), \qquad
    G(0; t) = \ln t, \quad G(\pm 1; t) = \ln(1 \mp t) ,

with letters :math:`a \in \{0, 1, -1\}`, for :math:`0 < t < 1`. They are related to the harmonic
polylogarithms :math:`H` of :cite:`Remiddi:1999ew` by :math:`H(\vec w; t) = (-1)^{k} G(\vec w; t)`,
with :math:`k` the number of letters equal to :math:`+1`.

:func:`hpl_w3` returns the 19 functions in the order used by the code of :cite:`Caola:2026kvl`
(``mod_hpl.f90``), so that the expressions of :mod:`yadism.coefficient_functions.asy.raw_cc`
can be compared line by line with that code:

=====  ============  =====  ============  =====  =============  =====  ==============
index  word          index  word          index  word           index  word
=====  ============  =====  ============  =====  =============  =====  ==============
1      (1)           6      (0, 0)        11     (-1, 0, 0)     16     (0, 1, -1)
2      (0)           7      (-1)          12     (1, 0, 0)      17     (0, 1, 1)
3      (1, 1)        8      (-1, 0)       13     (0, -1, -1)    18     (0, 0, -1)
4      (1, 0)        9      (0, -1)       14     (0, -1, 1)     19     (0, 0, 1)
5      (0, 1)        10     (-1, -1, 0)   15     (0, -1, 0)
=====  ============  =====  ============  =====  =============  =====  ==============

The closed forms in terms of logarithms and of the polylogarithms :math:`\mathrm{Li}_2`,
:math:`\mathrm{Li}_3` are those of ``mod_hpl.f90``: each term vanishes at :math:`t = 0`.
"""

import numba as nb
import numpy as np

from . import li2
from .nielsen import nielsen
from .zeta import zeta2, zeta3

N_HPL = 19
"""Number of functions returned by :func:`hpl_w3`."""


@nb.njit(cache=True)
def hpl_w3(t):
    """Harmonic polylogarithms up to weight three at :math:`0 < t < 1`.

    Parameters
    ----------
    t : float
        argument

    Returns
    -------
    np.ndarray
        ``h[i]`` for ``i = 1, ..., 19`` as in the table of the module docstring; ``h[0]`` is unused,
        so that the indices are those of ``mod_hpl.f90``
    """
    pi2 = 6.0 * zeta2

    def li3(x):
        return nielsen(2, 1, x).real

    # logarithms
    ln2 = np.log(2.0)
    lg2 = np.log1p(-t)  # ln(1 - t)
    lg3 = np.log((1.0 + t) / (1.0 - t))
    lg4 = np.log(t)
    lg5 = np.log((1.0 - t) / (1.0 + t))
    lg6 = np.log1p(t)  # ln(1 + t)
    # dilogarithms and trilogarithms
    l2m = li2(-t)
    l2p = li2(t)
    l2r = li2(t / (t - 1.0))
    l3m = li3(-t)
    l3p = li3(t)
    l3r = li3(t / (t - 1.0))
    l3r2 = li3(2.0 * t / (t - 1.0))
    l3s = li3(t / (1.0 + t))
    l3s2 = li3(2.0 * t / (1.0 + t))
    # differences of trilogarithms, which vanish at t = 0
    li3_half = li3(0.5)
    li3_m1 = -0.75 * zeta3  # Li3(-1)
    d3_1 = li3((1.0 - t) / 2.0) - li3_half
    d3_2 = li3((t - 1.0) / (1.0 + t)) - li3_m1
    d3_3 = li3((1.0 + t) / 2.0) - li3_half
    d3_4 = li3((1.0 + t) / (t - 1.0)) - li3_m1

    h = np.zeros(N_HPL + 1)
    h[1] = lg2
    h[2] = lg4
    h[3] = -l2p - l2r
    h[4] = l2p + lg2 * lg4
    h[5] = -l2p
    h[6] = lg4**2 / 2.0
    h[7] = lg6
    h[8] = l2m + lg4 * lg6
    h[9] = -l2m
    h[10] = l3m + l3s - lg6**3 / 6.0 + lg4 * lg6**2 / 2.0
    h[11] = -l3m + l2m * lg4 + lg4**2 * lg6 / 2.0
    h[12] = -l3p + l2p * lg4 + lg2 * lg4**2 / 2.0
    h[13] = l3m + l3s - l2m * lg6 - lg6**3 / 6.0
    h[14] = (
        -d3_2
        - d3_3
        + l3m
        + l3r
        - l3r2
        - l2m * lg2
        + ln2 * lg2 * lg6
        - ln2 * lg2**2 / 2.0
        - ln2**2 * lg6 / 2.0
        - lg2 * lg6**2 / 2.0
        - pi2 * lg5 / 9.0
        + lg6**3 / 6.0
        + pi2 * lg6 / 18.0
        + pi2 * lg2 / 36.0
    )
    h[15] = 2.0 * l3m - l2m * lg4
    h[16] = (
        -d3_1
        - d3_4
        + l3p
        + l3s
        - l3s2
        - l2p * lg6
        + ln2 * lg2 * lg6
        - ln2**2 * lg2 / 2.0
        - lg2**2 * lg6 / 2.0
        - ln2 * lg6**2 / 2.0
        - pi2 * lg3 / 9.0
        + lg2**3 / 6.0
        + pi2 * lg2 / 18.0
        + pi2 * lg6 / 36.0
    )
    h[17] = l3p + l3r - l2p * lg2 - lg2**3 / 6.0
    h[18] = -l3m
    h[19] = -l3p
    return h
