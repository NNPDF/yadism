"""Small-x resummed kernels."""

import logging

import numpy as np

from ... import hell
from .. import heavy, kernels
from . import partonic_channel as pc

resummed_kinds = ("F2", "FL")
"""Structure functions which receive a small-x resummed contribution."""

unaffected_kinds = ("F3",)
"""Structure functions which do not receive a massless small-x resummed
contribution, being of non-singlet nature."""

light_channels = {"Gluon": pc.Gluon, "Singlet": pc.Singlet}
"""Mapping light fixed order channel -> resummed channel."""

logger = logging.getLogger(__name__)

_warned_masses = set()


def is_active(esf):
    """Check whether small-x resummation is requested.

    Parameters
    ----------
    esf : EvaluatedStructureFunction
        kinematic point

    Returns
    -------
    bool
        is resummation active?
    """
    return bool(esf.info.theory.get("smallx_res", 0))


def check_kind(esf):
    """Check whether the observable receives a small-x resummed contribution.

    Parameters
    ----------
    esf : EvaluatedStructureFunction
        kinematic point

    Returns
    -------
    bool
        is there a resummed contribution?

    Raises
    ------
    NotImplementedError
        if the resummation is not available for the observable
    """
    kind = esf.info.obs_name.kind
    if kind in unaffected_kinds:
        return False
    if kind not in resummed_kinds:
        raise NotImplementedError(
            f"Small-x resummation is not available for the observable {kind}"
        )
    return True


def generate_light(esf, nf, light_kernels):
    r"""Collect the resummed contributions to the light coefficient functions.

    At |NLL| only the gluon and the pure singlet channel are affected, and
    they couple exactly as their fixed order counterparts: the resummed
    kernels are thus built on top of the fixed order ones, inheriting their
    weights.

    Parameters
    ----------
    esf : EvaluatedStructureFunction
        kinematic point
    nf : int
        number of light flavors
    light_kernels : list(yadism.kernels.Kernel)
        fixed order light kernels

    Returns
    -------
    elems : list(yadism.kernels.Kernel)
        list of elements
    """
    if not check_kind(esf):
        return []
    elems = []
    for ker in light_kernels:
        name = type(ker.coeff).__name__
        if name not in light_channels:
            continue
        elems.append(kernels.Kernel(dict(ker.partons), light_channels[name](esf, nf)))
    return elems


def heavy_weights(esf, nf, ihq):
    """Collect the weights of a heavy quark, if it can be resummed.

    The massive |HELL| tables only cover charm- and bottom-like masses: for
    other heavy quarks (i.e. top) no resummed contribution is added.

    Parameters
    ----------
    esf : EvaluatedStructureFunction
        kinematic point
    nf : int
        number of light flavors
    ihq : int
        heavy quark flavor

    Returns
    -------
    dict or None
        mapping channel -> weights, or ``None`` if no resummed contribution
        can be computed
    """
    if not check_kind(esf):
        return None
    if esf.process == "CC":
        raise NotImplementedError(
            "Small-x resummation of massive CC coefficient functions"
            " is not available yet"
        )
    m2hq = esf.info.m2hq[ihq - 4]
    alphas = esf.info.strong_coupling.alpha_s(esf.Q2, nf)
    if not hell.has_mass(nf, alphas, np.sqrt(m2hq / esf.Q2)):
        # warn only once per flavor
        if ihq not in _warned_masses:
            _warned_masses.add(ihq)
            logger.warning(
                "The mass of the heavy quark %d is not covered by HELL (e.g. at"
                " Q2=%g GeV^2): no small-x resummation for its massive contribution",
                ihq,
                esf.Q2,
            )
        return None
    return heavy.kernels.nc_weights(
        esf.info.coupling_constants,
        esf.Q2,
        nf,
        ihq,
        esf.info.obs_name.is_parity_violating,
    )


def generate_heavy(esf, nf, ihq):
    """Collect the resummed contributions to the massive coefficient functions.

    Parameters
    ----------
    esf : EvaluatedStructureFunction
        kinematic point
    nf : int
        number of light flavors
    ihq : int
        heavy quark flavor

    Returns
    -------
    elems : list(yadism.kernels.Kernel)
        list of elements
    """
    weights = heavy_weights(esf, nf, ihq)
    if weights is None:
        return []
    m2hq = esf.info.m2hq[ihq - 4]
    return [
        kernels.Kernel(weights["gVV"], pc.GluonVV(esf, nf, m2hq=m2hq)),
        kernels.Kernel(weights["gAA"], pc.GluonAA(esf, nf, m2hq=m2hq)),
        kernels.Kernel(weights["sVV"], pc.SingletVV(esf, nf, m2hq=m2hq)),
        kernels.Kernel(weights["sAA"], pc.SingletAA(esf, nf, m2hq=m2hq)),
    ]


def generate_heavy_asy(esf, nf, ihq):
    """Collect the massless limit of the resummed massive coefficient functions.

    In the massless limit the vector-vector and the axial-axial coefficient
    function coincide.

    Parameters
    ----------
    esf : EvaluatedStructureFunction
        kinematic point
    nf : int
        number of light flavors
    ihq : int
        heavy quark flavor

    Returns
    -------
    elems : list(yadism.kernels.Kernel)
        list of elements
    """
    weights = heavy_weights(esf, nf, ihq)
    if weights is None:
        return []
    m2hq = esf.info.m2hq[ihq - 4]
    gluon = {21: weights["gVV"][21] + weights["gAA"][21]}
    singlet = {q: w + weights["sAA"][q] for q, w in weights["sVV"].items()}
    return [
        kernels.Kernel(gluon, pc.AsyGluon(esf, nf, m2hq=m2hq)),
        kernels.Kernel(singlet, pc.AsySinglet(esf, nf, m2hq=m2hq)),
    ]
