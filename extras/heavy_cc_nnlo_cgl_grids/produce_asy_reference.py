"""Reference values for tests/yadism/cf/test_cc_nnlo_asy.py, from direct calls to ccdis-massive-nnlo.

    python produce_asy_reference.py asymptotic
    python produce_asy_reference.py three-charm

(two runs, because the library is initialised for one process at a time).

asymptotic: the O(a_s^2) asymptotic coefficient functions of Bluemlein, Hasselhuhn and Pfoh as coded in
ccdis-massive-nnlo (process code 2, mu = Q), split into the delta, plus and regular parts of the functions
of yadism.coefficient_functions.asy.raw_cc, which were translated from the same Fortran: the test checks the
translation. The delta and plus parts are the same in the four non-singlet channels of F2 and xF3, which the
script checks. The quark channels are W+ + W- = q + qbar and W+ - W- = q - qbar.

three-charm: the process with three heavy quarks in the final state (e.g. W+ s -> c c cbar, process code 6),
which also starts at O(a_s^2) and is not in yadism yet. The asymptotic quark coefficient functions contain
it, so the limit Q2 >> m^2 of the massive quark channel can only be tested with it added. Printed is its
convolution with the test function f of tests/yadism/cf/test_cc_nnlo_kernels.py,

    I = int_chi^1 dz C(z) f(chi/z)/z ,   chi = x (1 + 9 m^2/Q2) ,

at the threshold of three heavy quarks, for the incoming quark (the coefficient function is regular).

Both in the normalisation of the grids (see produce_grids.py).
"""

import argparse

import numpy as np
import produce_grids as pg
import scipy.integrate
from produce_test_reference import f

# asymptotic functions: points z and xi = Q2/m^2
ZS = [0.01, 0.3, 0.9]
XIS_ASY = [10.0, 1e4]
# three-charm process: points x and xi
XS = [0.01, 0.1, 0.4]
XIS = [100.0, 5e4]


def asymptotic():
    pg.PROCESS = 2
    for xi in XIS_ASY:
        values = {}
        for z in ZS:
            q, qbar, ps, g = (pg.get_ci(2, p, z, xi) for p in ("q", "qbar", "ps", "g"))
            channels = (("ns2p", q + qbar), ("ns2m", q - qbar), ("ps2", ps), ("g2", g))
            for channel, res in channels:
                for k, kind in enumerate("2l3"):
                    # res[piece, kind], piece = (local, regular + singular, singular)
                    values.setdefault(f"c{kind}{channel}_reg", []).append(
                        res[1, k] - res[2, k]
                    )
                    if channel.startswith("ns") and kind != "l":
                        # the same in the four non-singlet channels of F2 and xF3
                        for name, value in (("delta", res[0, k]), ("plus", res[2, k])):
                            values.setdefault(f"cns2_{name}", {}).setdefault(
                                (kind, channel), []
                            ).append(value)
        for name in ("cns2_delta", "cns2_plus"):
            first, *others = values[name].values()
            assert all(np.allclose(first, other, rtol=1e-12) for other in others)
            values[name] = first[:1] if name == "cns2_delta" else first
        for name, vals in values.items():
            print(f'    ("{name}", {xi}): {[float(f"{v:.12g}") for v in vals]},')


def three_charm_convolution(k, x, xi):
    """Convolution of the coefficient function of structure function k with f."""
    chi = x * (1.0 + 9.0 / xi)
    res = pg.get_ci(2, "q", 0.5, xi)
    if res[0, k] != 0.0 or res[2, k] != 0.0:
        raise ValueError("the three-charm process has a local or a singular part")
    return scipy.integrate.quad(
        lambda z: pg.get_ci(2, "q", z, xi)[1, k] * f(chi / z) / z,
        chi,
        1.0,
        epsabs=0,
        epsrel=1e-9,
        limit=400,
    )[0]


def three_charm():
    pg.PROCESS = 6
    for x in XS:
        for xi in XIS:
            values = [three_charm_convolution(k, x, xi) for k in range(len(pg.KINDS))]
            print(f"    ({x}, {xi}): {[float(f'{v:.10g}') for v in values]},")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("reference", choices=["asymptotic", "three-charm"])
    {"asymptotic": asymptotic, "three-charm": three_charm}[ap.parse_args().reference]()
