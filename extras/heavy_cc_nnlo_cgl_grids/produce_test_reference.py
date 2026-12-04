"""Reference values for tests/yadism/cf/test_cc_nnlo_kernels.py, from direct calls to ccdis-massive-nnlo.

For each perturbative order, channel and structure function it prints the convolution of the coefficient
function with the test function f of the test, at a few (x, xi):

    I = C_loc f(x) + int_x^1 dz [(C_reg + C_sing)(z) f(x/z)/z - C_sing(z) f(x)] - f(x) int_0^x dz C_sing(z)

in the normalisation of yadism (an expansion in a_s = alpha_s/(4 pi)). This number does not depend on how the
function is split into regular, singular and local parts, so it compares the two codes as a whole.

    python produce_test_reference.py
"""

import numpy as np
import produce_grids as pg
import scipy.integrate

POINTS = [(0.02, 2.0), (0.1, 10.0), (0.4, 300.0)]  # (x, xi)
ORDERS = {"q": (0, 1, 2), "g": (1, 2)}


def f(y):
    """Test function, with the shape of a quark distribution."""
    return y**-0.2 * (1 - y) ** 3


def convolution(order, channel, k, x, xi):
    """Convolution of the coefficient function with f at x."""
    pg.ORDER = order
    norm = 2.0**order
    local = pg.get_ci(channel, 0.5, xi)[0, k]
    if order == 0:
        return norm * local * f(x)

    def above(z):
        res = pg.get_ci(channel, z, xi)
        return res[1, k] * f(x / z) / z - res[2, k] * f(x)

    opts = dict(epsabs=0, epsrel=1e-9, limit=400)
    upper = scipy.integrate.quad(above, x, 1, points=[0.5 * (1 + x)], **opts)[0]
    lower = scipy.integrate.quad(
        lambda z: pg.get_ci(channel, z, xi)[2, k], 0, x, **opts
    )[0]
    return norm * (local * f(x) + upper - lower * f(x))


if __name__ == "__main__":
    for channel, orders in ORDERS.items():
        for order in orders:
            for x, xi in POINTS:
                values = [convolution(order, channel, k, x, xi) for k in range(3)]
                print(
                    f'    ("{channel}", {order}, {x}, {xi}): {[float(f"{v:.12g}") for v in values]},'
                )
