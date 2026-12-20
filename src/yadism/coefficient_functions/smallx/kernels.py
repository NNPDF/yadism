"""Small-x resummed kernels."""

import logging

import numpy as np
from eko import basis_rotation as br

from ... import hell

from .. import heavy, kernels
from . import partonic_channel as pc

resummed_kinds = ("F2", "FL")
"""Structure functions which receive a small-x resummed contribution."""

unaffected_kinds = ("F3",)
"""Structure functions which do not receive a small-x resummed contribution
for massless quarks and in |NC|, being of non-singlet nature."""

light_channels = {"Gluon": pc.Gluon, "Singlet": pc.Singlet}
"""Mapping light fixed order channel -> resummed channel."""

logger = logging.getLogger(__name__)

_warned_masses = set()
_warned_fonll = set()
_warned_fonll_masses = set()


def is_discarded(esf, nf):
    r"""Check whether the resummed contribution can and has to be skipped.

    In |FONLL| the massless and the asymptotic pieces are only used above the
    matching scale of the corresponding heavy quark, but they are computed
    for all kinematics. Below that scale :math:`\alpha_s` in the scheme with
    more active flavors can be outside the range tabulated by |HELL|: in that
    case no resummed contribution is added, since it would be discarded
    anyway. This only holds if the combination applies a step function at
    the matching scale (``DAMP`` equal to 0 or 1 in the theory card): if it
    does not (``DAMP = -1``), or if the card does not tell, the scale
    ``fonll_q2min`` is not set and the range error is kept.

    Parameters
    ----------
    esf : EvaluatedStructureFunction
        kinematic point
    nf : int
        number of light flavors

    Returns
    -------
    bool
        skip the resummed contribution?
    """
    if esf.Q2 > esf.info.theory.get("fonll_q2min", 0.0):
        return False
    alphas = esf.info.strong_coupling.alpha_s(esf.Q2, nf)
    if hell.has_alphas(nf, alphas):
        return False
    esf.info.theory.setdefault("smallx_discarded", set()).add(float(esf.Q2))
    if nf not in _warned_fonll:
        _warned_fonll.add(nf)
        logger.warning(
            "alpha_s is outside the HELL tables for nf=%d below the FONLL matching"
            " scale (e.g. at Q2=%g GeV^2): no small-x resummation there, since"
            " FONLL discards this contribution",
            nf,
            esf.Q2,
        )
    return True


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


def check_kind(esf, massive_cc=False):
    """Check whether the observable receives a small-x resummed contribution.

    Parameters
    ----------
    esf : EvaluatedStructureFunction
        kinematic point
    massive_cc : bool
        is it a massive |CC| contribution? There also :math:`F_3` has a
        singlet component.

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
        return massive_cc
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
    if not check_kind(esf) or is_discarded(esf, nf):
        return []
    elems = []
    for ker in light_kernels:
        name = type(ker.coeff).__name__
        if name not in light_channels:
            continue
        elems.append(kernels.Kernel(dict(ker.partons), light_channels[name](esf, nf)))
    return elems


def heavy_weights(esf, nf, ihq, massive=False):
    """Collect the weights of a heavy quark, if it can be resummed.

    The massive |HELL| tables only cover charm- and bottom-like masses: for
    other heavy quarks (i.e. top) no resummed contribution is added. The
    coverage is only required for contributions which do not vanish: there
    is none if the boson does not couple to the heavy quark or, for the
    massive coefficient functions, below the production threshold.

    Parameters
    ----------
    esf : EvaluatedStructureFunction
        kinematic point
    nf : int
        number of light flavors
    ihq : int
        heavy quark flavor
    massive : bool
        apply the production threshold of the massive coefficient functions
        (and not for their massless limit)

    Returns
    -------
    dict or None
        mapping channel -> weights, or ``None`` if there is no resummed
        contribution, or it can not be computed
    """
    is_cc = esf.process == "CC"
    if not check_kind(esf, massive_cc=is_cc) or is_discarded(esf, nf):
        return None
    m2hq = esf.info.m2hq[ihq - 4]
    is_pv = esf.info.obs_name.is_parity_violating
    if is_cc:
        # the pure singlet couples as the gluon to all light quarks
        weights = kernels.cc_weights(
            esf.info.coupling_constants, esf.Q2, br.quark_names[ihq - 1], nf, is_pv
        )
    else:
        weights = heavy.kernels.nc_weights(
            esf.info.coupling_constants, esf.Q2, nf, ihq, is_pv
        )
    if all(w == 0 for channel in weights.values() for w in channel.values()):
        return None
    if massive:
        if is_cc:
            # chi = x (1 + m^2/Q^2) < 1
            closed = esf.x * (1.0 + m2hq / esf.Q2) >= 1.0
        else:
            # x < z_max = Q^2 / (Q^2 + 4 m^2)
            closed = esf.x >= 1.0 / (1.0 + 4.0 * m2hq / esf.Q2)
        if closed:
            return None
    alphas = esf.info.strong_coupling.alpha_s(esf.Q2, nf)
    if not hell.has_mass(nf, alphas, np.sqrt(m2hq / esf.Q2)):
        # Charm and bottom are what the tables are made for: if they are not
        # covered (e.g. for an unusual mass, or for a strong coupling far
        # from the one HELL assumes) the contribution must not be dropped
        # silently, in particular for some kinematic points only.
        # The exception is the asymptotic term of FONLL below the matching
        # scale of its heavy quark, which the combination discards.
        if (
            not massive
            and ihq == nf + 1
            and esf.Q2 <= esf.info.theory.get("fonll_q2min", 0.0)
        ):
            esf.info.theory.setdefault("smallx_discarded", set()).add(float(esf.Q2))
            if ihq not in _warned_fonll_masses:
                _warned_fonll_masses.add(ihq)
                logger.warning(
                    "The mass of the heavy quark %d is not covered by HELL below"
                    " its FONLL matching scale (e.g. at Q2=%g GeV^2): no small-x"
                    " resummation there, since FONLL discards this contribution",
                    ihq,
                    esf.Q2,
                )
            return None
        if ihq < 6:
            raise ValueError(
                f"The mass of the heavy quark {ihq} is not covered by the HELL"
                f" tables for nf={nf} at Q2={esf.Q2:g} GeV^2 (m={np.sqrt(m2hq):g}"
                f" GeV, alpha_s={alphas:g}): its small-x resummed contribution"
                " can not be computed"
            )
        # top is never available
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
    return weights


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
    weights = heavy_weights(esf, nf, ihq, massive=True)
    if weights is None:
        return []
    m2hq = esf.info.m2hq[ihq - 4]
    if esf.process == "CC":
        return [
            kernels.Kernel(weights["g"], pc.GluonCC(esf, nf, m2hq=m2hq)),
            kernels.Kernel(weights["s"], pc.SingletCC(esf, nf, m2hq=m2hq)),
        ]
    return [
        kernels.Kernel(weights["gVV"], pc.GluonVV(esf, nf, m2hq=m2hq)),
        kernels.Kernel(weights["gAA"], pc.GluonAA(esf, nf, m2hq=m2hq)),
        kernels.Kernel(weights["sVV"], pc.SingletVV(esf, nf, m2hq=m2hq)),
        kernels.Kernel(weights["sAA"], pc.SingletAA(esf, nf, m2hq=m2hq)),
    ]


def generate_heavy_asy(esf, nf, ihq):
    """Collect the massless limit of the resummed massive coefficient functions.

    In the massless limit the |NC| vector-vector and the axial-axial
    coefficient function coincide.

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
    if esf.process == "CC":
        return [
            kernels.Kernel(weights["g"], pc.AsyGluonCC(esf, nf, m2hq=m2hq)),
            kernels.Kernel(weights["s"], pc.AsySingletCC(esf, nf, m2hq=m2hq)),
        ]
    gluon = {21: weights["gVV"][21] + weights["gAA"][21]}
    singlet = {q: w + weights["sAA"][q] for q, w in weights["sVV"].items()}
    return [
        kernels.Kernel(gluon, pc.AsyGluon(esf, nf, m2hq=m2hq)),
        kernels.Kernel(singlet, pc.AsySinglet(esf, nf, m2hq=m2hq)),
    ]
