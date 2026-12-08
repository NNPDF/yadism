"""Tabulate the massive charged-current NNLO coefficient functions of Caola, Gambuti and Link.

The coefficient functions of arXiv:2606.21702 for one heavy quark in the final state (e.g. W+ s -> c) are
evaluated with the authors' code ccdis-massive-nnlo through the C interface in capi.f90, see README.md.
At O(as^2) and mu_R = mu_F = Q they depend only on the partonic momentum fraction z and on xi = Q2/m^2,
so one set of grids serves every heavy-quark mass. The code has n_f = 3 light flavors fixed: the file
names carry the number of light flavors, so that grids for other values can be added. In each channel the coefficient function is

    C(z) = C_reg(z) + [C_sing(z)]_+ + C_loc delta(1 - z),

with the plus distribution defined on 0 <= z <= 1. The singular and local parts are present only for an
incoming quark, and there the singular part is exactly

    C_sing(z) = sum_{k=0}^{3} a_k(xi) log^k(1 - z) / (1 - z).

Scheme. The code gives the terms from heavy-quark loops (n_h = 1) for a strong coupling running with
n_f + n_h flavors (arXiv:2606.21702, Sect. 5.3). yadism uses the coupling with n_f flavors, and

    a_s^(nf+1)(mu) = a_s^(nf)(mu) [1 + 2/3 log(mu^2/m^2) a_s^(nf)(mu)],    a_s = alpha_s/(4 pi),

so that 2/3 log(xi) times the O(as) coefficient function is added here to the O(as^2) one.

Channels. The code has one coefficient function per incoming parton: the quark q that couples to the
boson, the antiquark qbar of the same flavor, any other quark or antiquark (pure singlet) and the gluon.
They are stored in the basis of yadism (see coefficient_functions/light), in which the non-singlet
coefficient functions multiply q + qbar (even) and q - qbar (odd):

    C_ns_even = C_q + C_qbar,    C_ns_odd = C_q - C_qbar.

The antiquark has only a regular part, so the singular and local parts are common to both.

The files written to yadism_grids/ are, for kind = 2, L, 3 (F2, FL, xF3):

    xi.npy, z.npy                    nodes
    C<kind><channel>_nf3_reg.npy     z (1 - z) C_reg at the nodes, shape (len(xi), len(z));
                                     channel = ns_even, ns_odd, s (pure singlet), g
    C<kind>ns_nf3_sing.npy           a_k, shape (len(xi), 4)
    C<kind>ns_nf3_loc.npy            C_loc, shape (len(xi),)

The normalisation is that of yadism, an expansion in a_s = alpha_s/(4 pi).

    python produce_grids.py [num_cores]
"""

import ctypes
import pathlib
import sys
from multiprocessing import Pool

import numpy as np

here = pathlib.Path(__file__).parent
out = here / "yadism_grids"

# Tabulated region, in the partonic momentum fraction z and in xi = Q2/m^2, the ratio of the
# boson virtuality to the squared heavy-quark mass (the coefficient functions depend on Q2 only
# through xi). The z nodes are uniform in logit(z) = log(z / (1 - z)), which spreads them
# towards both ends z -> 0 and z -> 1; the xi nodes are uniform in log(xi).
Z_MIN, Z_MAX = 1e-6, 1.0 - 1e-10
XI_MIN, XI_MAX = 0.1, 5e4
z = 1.0 / (
    1.0
    + np.exp(
        -np.linspace(np.log(Z_MIN / (1 - Z_MIN)), np.log(Z_MAX / (1 - Z_MAX)), 185)
    )
)
z[0], z[-1] = Z_MIN, Z_MAX  # exact edges
xi = np.geomspace(XI_MIN, XI_MAX, 66)

# names of the output files, in yadism_grids/
Z_FILE = "z.npy"
XI_FILE = "xi.npy"
REG_FILE = "C{kind}{channel}_nf{nf}_reg.npy"
SING_FILE = "C{kind}ns_nf{nf}_sing.npy"
LOC_FILE = "C{kind}ns_nf{nf}_loc.npy"

KINDS = ["2", "L", "3"]
# incoming parton -> (channel code of the code, index of its parton luminosity)
PARTONS = {"q": (1, 7), "qbar": (2, 8), "ps": (3, 9), "g": (4, 5)}
MASS = 1.51  # [GeV] reference mass: results depend on Q2 only through xi
NF = 3  # light flavors: fixed in ccdis-massive-nnlo, here it only enters the file names
NH = 1.0  # heavy-quark loops in the gluon propagator
PROCESS = 4  # process code of ccdis-massive-nnlo for the coefficient functions

_lib = None


def get_ci(order, parton, zi, xii):
    """Coefficient functions for one incoming parton at one point, in the normalisation of yadism.

    Parameters
    ----------
    order : int
        power of a_s
    parton : str
        q, qbar, ps or g, see PARTONS
    zi : float
        partonic momentum fraction z
    xii : float
        Q2/m^2

    Returns
    -------
    numpy.ndarray
        res[piece, kind], with piece = (local, regular + singular, singular) and kind = (2, L, 3)
    """
    global _lib
    if _lib is None:
        _lib = ctypes.CDLL(str(here / "libccdis.so"))
        _lib.ccdis_init(
            ctypes.c_double(MASS), ctypes.c_double(NH), ctypes.c_int(PROCESS)
        )
    code, lumi = PARTONS[parton]
    res = np.zeros((3, 3, _lib.ccdis_nlumi()), order="F")
    Q2 = xii * MASS**2
    _lib.ccdis_get_ci(
        ctypes.c_int(order),
        ctypes.c_int(code),
        ctypes.c_double(zi),
        ctypes.c_double(Q2),
        ctypes.c_double(np.sqrt(Q2)),  # scale mu = Q
        res.ctypes.data_as(ctypes.c_void_p),
    )
    # the code expands in alpha_s/(2 pi), yadism in a_s = alpha_s/(4 pi)
    return 2.0**order * res[:, :, lumi - 1]


def nnlo(parton, zi, xii):
    """O(as^2) coefficient functions for a coupling with n_f flavors, see the module docstring."""
    return get_ci(2, parton, zi, xii) + 2.0 / 3.0 * np.log(xii) * get_ci(
        1, parton, zi, xii
    )


def row(parton, xii):
    """All z nodes at one value of xi: values[iz, piece, kind]."""
    return np.array([nnlo(parton, zi, xii) for zi in z])


if __name__ == "__main__":
    n_processes = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    out.mkdir(exist_ok=True)
    np.save(out / Z_FILE, z)
    np.save(out / XI_FILE, xi)
    # the xi nodes are shared among the processes; values[parton][ixi, iz, piece, kind]
    with Pool(n_processes) as pool:
        values = {}
        for parton in PARTONS:
            values[parton] = np.array(pool.starmap(row, [(parton, xii) for xii in xi]))
            if not np.all(np.isfinite(values[parton])):
                raise ValueError(f"non-finite coefficient functions for {parton}")
            print(f"{parton} done", flush=True)
    # regular part = (regular + singular) - singular
    reg = {parton: v[:, :, 1] - v[:, :, 2] for parton, v in values.items()}
    # rotation to the basis of yadism
    channels = {
        "ns_even": reg["q"] + reg["qbar"],
        "ns_odd": reg["q"] - reg["qbar"],
        "s": reg["ps"],
        "g": reg["g"],
    }
    for k, kind in enumerate(KINDS):
        for channel, grid in channels.items():
            np.save(
                out / REG_FILE.format(kind=kind, channel=channel, nf=NF),
                grid[:, :, k] * z * (1 - z),
            )
        # the local part does not depend on z
        np.save(out / LOC_FILE.format(kind=kind, nf=NF), values["q"][:, 0, 0, k])
        # least-squares fit of (1 - z) C_sing to a cubic polynomial in log(1 - z): exact up to rounding
        sing = values["q"][:, :, 2, k] * (1 - z)
        powers = np.vander(np.log1p(-z), 4, increasing=True)
        a = np.linalg.lstsq(powers, sing.T, rcond=None)[0].T
        residual = np.abs(a @ powers.T - sing).max()
        print(f"C{kind}ns sing: largest residual of the fit {residual:.1e}")
        np.save(out / SING_FILE.format(kind=kind, nf=NF), a)
