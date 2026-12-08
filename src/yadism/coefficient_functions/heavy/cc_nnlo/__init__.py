r"""Massive charged-current coefficient functions at :math:`O(a_s^2)` from pre-computed grids.

The grids hold the coefficient functions of :cite:`Caola:2026kvl` for one heavy quark in
the final state (e.g. :math:`W^+ s \to c`) and :math:`n_f = 3` light flavors (the only
value available so far; the number of light flavors is part of the file names), at
:math:`\mu_R = \mu_F = Q`, normalised to :math:`a_s = \alpha_s/(4\pi)`. They depend only on
the partonic momentum fraction :math:`z` and on :math:`\xi = Q^2/m^2`; outside the
tabulated region a ``ValueError`` is raised.
They are produced with ``extras/heavy_cc_nnlo_cgl_grids``.

The channel with three heavy quarks in the final state (e.g. :math:`W^+ s \to c\,c\bar c`),
which also starts at :math:`O(a_s^2)`, is a separate process and is not included in these grids.

Both the PDFs and the strong coupling have :math:`n_f` light flavors: the term that
:cite:`Caola:2026kvl`, Sect. 5.3, include to use a coupling running with :math:`n_f + 1`
flavors has been removed.

The channels are those of :mod:`yadism.coefficient_functions.light`. With :math:`C_q` and
:math:`C_{\bar q}` the coefficient functions of :cite:`Caola:2026kvl` for the incoming quark
that couples to the boson and for its antiquark (which contributes from :math:`O(a_s^2)`),

.. math::
    C_{ns,even} = C_q + C_{\bar q}, \qquad C_{ns,odd} = C_q - C_{\bar q} .

Only :math:`C_q` has a singular and a local part, which are therefore common to both.
"""

import pathlib

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline

grid_path = pathlib.Path(__file__).parent / "grids"

xi_grid = np.load(grid_path / "xi.npy")
z_grid = np.load(grid_path / "z.npy")

interpolators = {}


def check_xi(xi):
    """Raise if xi is outside the tabulated region."""
    if not xi_grid[0] <= xi <= xi_grid[-1]:
        raise ValueError(
            f"xi = {xi} is outside the tabulated region [{xi_grid[0]}, {xi_grid[-1]}]"
        )


def logit(z):
    r"""Return :math:`\ln(z/(1-z))`, the variable in which the :math:`z` nodes are equally spaced."""
    return np.log(z / (1.0 - z))


def interpolator(coeff, nf):
    r"""Regular part of a coefficient function, as a function of :math:`(\xi, z)`.

    Parameters
    ----------
    coeff : str
        ``C{kind}{channel}``, with kind ``2``, ``L`` or ``3`` and channel ``ns_even``,
        ``ns_odd``, ``s`` (pure singlet) or ``g``
    nf : int
        number of light flavors
    """
    grid_name = f"{coeff}_nf{int(nf)}_reg.npy"

    # is it already loaded ?
    if grid_name in interpolators:
        return interpolators[grid_name]

    # the grid holds z (1 - z) C^reg, which is smooth at both ends,
    # and is interpolated in ln(xi) and logit(z)
    grid_interpolator = RectBivariateSpline(
        np.log(xi_grid), logit(z_grid), np.load(grid_path / grid_name)
    )

    def evaluate(xi, z):
        check_xi(xi)
        if not z_grid[0] <= z <= z_grid[-1]:
            raise ValueError(f"z = {z} is outside the tabulated region")
        return grid_interpolator(np.log(xi), logit(z), grid=False).item() / (
            z * (1.0 - z)
        )

    # store result
    interpolators[grid_name] = evaluate
    return evaluate


def interpolator_1d(grid_name):
    """Singular coefficients or local part of the non-singlet channels, as a function of :math:`\\xi`."""
    if grid_name in interpolators:
        return interpolators[grid_name]

    grid_interpolator = CubicSpline(np.log(xi_grid), np.load(grid_path / grid_name))

    def evaluate(xi):
        check_xi(xi)
        return grid_interpolator(np.log(xi))

    interpolators[grid_name] = evaluate
    return evaluate


def singular_coefficients(kind, nf):
    r"""Coefficients :math:`a_k(\xi)` of the singular part of the non-singlet channels.

    .. math::
        C^{sing}(z) = \sum_{k=0}^{3} a_k(\xi) \frac{\ln^k(1-z)}{1-z}
    """
    return interpolator_1d(f"C{kind}ns_nf{int(nf)}_sing.npy")


def local(kind, nf):
    r"""Local part :math:`C^{loc}(\xi)` of the non-singlet channels."""
    return interpolator_1d(f"C{kind}ns_nf{int(nf)}_loc.npy")
