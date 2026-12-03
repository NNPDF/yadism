r"""Massive charged-current coefficient functions at :math:`O(a_s^2)` from pre-computed grids.

The grids hold the coefficient functions of :cite:`Caola:2026kvl` for one heavy quark in
the final state (e.g. :math:`W^+ s \to c`), at :math:`\mu_R = \mu_F = Q` and :math:`n_h = 1`,
normalised to :math:`a_s = \alpha_s/(4\pi)`. They depend only on the partonic momentum fraction
:math:`z` and on :math:`\xi = Q^2/m^2`, and are tabulated for :math:`10^{-6} \le z \le 1 - 10^{-10}`
and :math:`0.1 \le \xi \le 5 \cdot 10^4`; outside this region a ``ValueError`` is raised.
They are produced with ``extras/heavy_cc_nnlo_cgl_grids``.

The terms proportional to :math:`n_h`, from heavy-quark loops in the gluon propagator, are those
of :cite:`Caola:2026kvl`, Sect. 5.3: they assume PDFs with :math:`n_f` light flavors and a strong
coupling running with :math:`n_f + n_h` flavors.

In each channel the coefficient function is

.. math::
    C(z) = C^{reg}(z) + \left[C^{sing}(z)\right]_+ + C^{loc} \delta(1-z)

with the plus distribution defined on :math:`0 \le z \le 1`. Only the quark channel has a
singular and a local part, and its singular part is

.. math::
    C^{sing}(z) = \sum_{k=0}^{3} a_k(\xi) \frac{\ln^k(1-z)}{1-z}
"""

import pathlib

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline

grid_path = pathlib.Path(__file__).parent / "grids"

logit_z_grid = np.load(grid_path / "logit_z.npy")
log_xi_grid = np.load(grid_path / "log_xi.npy")
log_xi_fine_grid = np.load(grid_path / "log_xi_fine.npy")

interpolators = {}


def log_xi(xi):
    """Return :math:`\\ln\\xi`, after checking that it is inside the tabulated region."""
    lxi = np.log(xi)
    # the tolerance absorbs the rounding of the first and last node
    if not log_xi_grid[0] - 1e-12 <= lxi <= log_xi_grid[-1] + 1e-12:
        raise ValueError(
            f"xi = {xi} is outside the tabulated region "
            f"[{np.exp(log_xi_grid[0]):g}, {np.exp(log_xi_grid[-1]):g}]"
        )
    return lxi


def interpolator(coeff):
    r"""Regular part of a coefficient function, as a function of :math:`(z, \xi)`.

    Parameters
    ----------
    coeff : str
        ``C{kind}{channel}``, with kind ``2``, ``L`` or ``3`` and channel ``q`` (quark coupling
        to the boson), ``qbar`` (the antiquark of that flavor), ``ps`` (pure singlet) or ``g``
    """
    grid_name = f"{coeff}_reg.npy"

    # is it already loaded ?
    if grid_name in interpolators:
        return interpolators[grid_name]

    # the grid holds z (1 - z) C^reg, which is smooth at both ends
    grid_interpolator = RectBivariateSpline(
        log_xi_grid, logit_z_grid, np.load(grid_path / grid_name)
    )

    def evaluate(z, xi):
        logit_z = np.log(z / (1.0 - z))
        if not logit_z_grid[0] - 1e-12 <= logit_z <= logit_z_grid[-1] + 1e-12:
            raise ValueError(f"z = {z} is outside the tabulated region")
        return grid_interpolator(log_xi(xi), logit_z, grid=False).item() / (
            z * (1.0 - z)
        )

    # store result
    interpolators[grid_name] = evaluate
    return evaluate


def interpolator_1d(grid_name):
    """Singular coefficients or local part of the quark channel, as a function of :math:`\\xi`."""
    if grid_name in interpolators:
        return interpolators[grid_name]

    grid_interpolator = CubicSpline(log_xi_fine_grid, np.load(grid_path / grid_name))

    def evaluate(xi):
        return grid_interpolator(log_xi(xi))

    interpolators[grid_name] = evaluate
    return evaluate


def singular_coefficients(kind):
    r"""Coefficients :math:`a_k(\xi)`, :math:`k=0,\dots,3`, of the singular part of the quark channel."""
    return interpolator_1d(f"C{kind}q_sing.npy")


def local(kind):
    r"""Local part :math:`C^{loc}(\xi)` of the quark channel."""
    return interpolator_1d(f"C{kind}q_loc.npy")
