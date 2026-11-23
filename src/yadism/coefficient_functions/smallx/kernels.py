"""Small-x resummed kernels."""

from .. import kernels
from . import partonic_channel as pc

resummed_kinds = ("F2", "FL")
"""Structure functions which receive a small-x resummed contribution."""

unaffected_kinds = ("F3",)
"""Structure functions which do not receive a massless small-x resummed
contribution, being of non-singlet nature."""

light_channels = {"Gluon": pc.Gluon, "Singlet": pc.Singlet}
"""Mapping light fixed order channel -> resummed channel."""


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
    kind = esf.info.obs_name.kind
    if kind in unaffected_kinds:
        return []
    if kind not in resummed_kinds:
        raise NotImplementedError(
            f"Small-x resummation is not available for the observable {kind}"
        )
    elems = []
    for ker in light_kernels:
        name = type(ker.coeff).__name__
        if name not in light_channels:
            continue
        elems.append(
            kernels.Kernel(dict(ker.partons), light_channels[name](esf, nf))
        )
    return elems
