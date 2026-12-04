"""Tabulate the massive charged-current NNLO coefficient functions of Caola, Gambuti and Link.

The coefficient functions of arXiv:2606.21702 for one heavy quark in the final state (e.g. W+ s -> c) are
evaluated with the authors' code ccdis-massive-nnlo through the C interface in capi.f90, see README.md.
At O(as^2) and mu_R = mu_F = Q they depend only on the partonic momentum fraction z and on xi = Q2/m^2,
so one set of grids serves every heavy-quark mass. In each channel the coefficient function is

    C(z) = C_reg(z) + [C_sing(z)]_+ + C_loc delta(1 - z),

with the plus distribution defined on 0 <= z <= 1. The singular and local parts are present only in the
quark channel, and there the singular part is exactly

    C_sing(z) = sum_{k=0}^{3} a_k(xi) log^k(1 - z) / (1 - z).

The files written to yadism_grids/ are, for kind = 2, L, 3 (F2, FL, xF3):

    logit_z.npy, log_xi.npy          nodes of the regular parts
    C<kind><channel>_reg.npy         z (1 - z) C_reg at the nodes, shape (len(log_xi), len(logit_z)),
                                     in single precision; channel = q, qbar, ps, g
    log_xi_fine.npy                  nodes of the singular and local parts
    C<kind>q_sing.npy                a_k, shape (len(log_xi_fine), 4)
    C<kind>q_loc.npy                 C_loc, shape (len(log_xi_fine),)

The normalisation is that of yadism, an expansion in a_s = alpha_s/(4 pi), i.e. 4 times the O((as/2pi)^2)
coefficients of the code; n_h = 1.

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
# through xi). The regular parts are tabulated in logit(z) = log(z / (1 - z)), which spreads the
# nodes towards both ends z -> 0 and z -> 1, and in log(xi).
Z_MIN, Z_MAX = 1e-6, 1.0 - 1e-10
XI_MIN, XI_MAX = 0.1, 5e4
logit_z = np.linspace(np.log(Z_MIN / (1 - Z_MIN)), np.log(Z_MAX / (1 - Z_MAX)), 185)
z = 1.0 / (1.0 + np.exp(-logit_z))
log_xi = np.log(np.geomspace(XI_MIN, XI_MAX, 66))
# four times finer in xi, for the singular and local parts, which are cheap to store;
# log_xi is every fourth node of log_xi_fine
log_xi_fine = np.log(np.geomspace(XI_MIN, XI_MAX, 4 * 65 + 1))

# names of the output files, in yadism_grids/; kind = 2, L, 3 and channel = q, qbar, ps, g
LOGIT_Z_FILE = "logit_z.npy"
LOG_XI_FILE = "log_xi.npy"
LOG_XI_FINE_FILE = "log_xi_fine.npy"
REG_FILE = "C{kind}{channel}_reg.npy"
SING_FILE = "C{kind}q_sing.npy"
LOC_FILE = "C{kind}q_loc.npy"

KINDS = ["2", "L", "3"]
# channel -> (channel code of the code, index of its parton luminosity)
CHANNELS = {"q": (1, 7), "qbar": (2, 8), "ps": (3, 9), "g": (4, 5)}
MASS = 1.51  # [GeV] reference mass: results depend on Q2 only through xi
NH = 1.0  # heavy-quark loops in the gluon propagator; 1 in the FFNS3
PROCESS = 4  # process code of ccdis-massive-nnlo for the coefficient functions
ORDER = 2  # O(as^2)
NORM = 2.0**ORDER  # Fix mismatch between yadism and CGL normalization

_lib = None


def get_ci(channel, zi, xi):
    """Coefficient functions of one channel at one point, in the normalisation of the code.

    Parameters
    ----------
    channel : str
        q, qbar, ps or g, see CHANNELS
    zi : float
        partonic momentum fraction z
    xi : float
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
    code, lumi = CHANNELS[channel]
    res = np.zeros((3, 3, _lib.ccdis_nlumi()), order="F")
    Q2 = xi * MASS**2
    _lib.ccdis_get_ci(
        ctypes.c_int(ORDER),
        ctypes.c_int(code),
        ctypes.c_double(zi),
        ctypes.c_double(Q2),
        ctypes.c_double(np.sqrt(Q2)),  # scale mu = Q
        res.ctypes.data_as(ctypes.c_void_p),
    )
    return res[:, :, lumi - 1]


def row(channel, lxi):
    """All z nodes at one value of log(xi): values[iz, piece, kind]."""
    return np.array([get_ci(channel, zi, np.exp(lxi)) for zi in z])


if __name__ == "__main__":
    n_processes = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    out.mkdir(exist_ok=True)
    np.save(out / LOGIT_Z_FILE, logit_z)
    np.save(out / LOG_XI_FILE, log_xi)
    np.save(out / LOG_XI_FINE_FILE, log_xi_fine)
    with Pool(n_processes) as pool:
        for channel in CHANNELS:
            # The quark channel is computed on the fine xi nodes, since its singular and local parts
            # are stored there; the other channels have only a regular part.
            nodes = log_xi_fine if channel == "q" else log_xi
            # the xi nodes are shared among the processes; values[ixi, iz, piece, kind], in the normalisation of yadism
            values = NORM * np.array(
                pool.starmap(row, [(channel, lxi) for lxi in nodes])
            )
            if not np.all(np.isfinite(values)):
                raise ValueError(
                    f"non-finite coefficient functions in channel {channel}"
                )
            # regular part = (regular + singular) - singular, on the log_xi nodes
            # (log_xi is every fourth node of log_xi_fine)
            reg = (values[:, :, 1] - values[:, :, 2])[:: 4 if channel == "q" else 1]
            for k, kind in enumerate(KINDS):
                # single precision is enough here: it is far below the interpolation error
                np.save(
                    out / REG_FILE.format(kind=kind, channel=channel),
                    (reg[:, :, k] * z * (1 - z)).astype(np.float32),
                )
                if channel != "q":
                    continue
                # the local part does not depend on z
                np.save(out / LOC_FILE.format(kind=kind), values[:, 0, 0, k])
                # least-squares fit of (1 - z) C_sing to a cubic polynomial in log(1 - z): exact up to rounding
                powers = np.vander(np.log1p(-z), 4, increasing=True)
                a = np.linalg.lstsq(
                    powers, (values[:, :, 2, k] * (1 - z)).T, rcond=None
                )[0].T
                residual = np.abs(a @ powers.T - values[:, :, 2, k] * (1 - z)).max()
                print(f"C{kind}q_sing: largest residual of the fit {residual:.1e}")
                np.save(out / SING_FILE.format(kind=kind), a)
            print(f"channel {channel} done", flush=True)
