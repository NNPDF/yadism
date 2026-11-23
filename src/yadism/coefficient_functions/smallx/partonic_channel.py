"""Small-x resummed partonic channels."""

import numpy as np

from ... import hell
from .. import partonic_channel as pc

light_ids = {"F2": hell.C2G, "FL": hell.CLG}
"""Mapping structure function kind -> massless |HELL| function."""


class SmallxBase(pc.PartonicChannel):
    r"""Base class for small-x resummed partonic channels.

    The resummed contribution depends on :math:`\alpha_s(Q^2)` to all orders,
    so it does not fit the fixed order structure of
    :class:`~yadism.coefficient_functions.partonic_channel.PartonicChannel`:
    it is stored, with the coupling already included, in the
    :math:`\mathcal{O}(\alpha_s^0)` slot.

    The resummation is matched to the fixed order of the calculation
    (``PTODIS``) and it is only available at :math:`\mu_F = \mu_R = Q`:
    scale variations are thus not applied.

    Parameters
    ----------
    ESF : yadism.esf.esf.EvaluatedStructureFunction
        parent ESF
    nf : int
        number of active flavors
    """

    allow_scale_variations = False
    color_factor = 1.0
    """Factor relating the channel to the gluon one."""

    def __init__(self, ESF, nf):
        super().__init__(ESF, nf)
        self.fo = ESF.info.theory["pto"]
        self.alphas = ESF.info.strong_coupling.alpha_s(ESF.Q2, nf)

    def hell_reg(self, fid, m_Q=0.0):
        """Build the regular kernel out of a |HELL| function.

        Parameters
        ----------
        fid : int
            |HELL| function identifier
        m_Q : float
            ratio of the heavy quark mass to the hard scale

        Returns
        -------
        callable
            regular kernel
        """
        try:
            hell.check(fid, self.nf, self.fo, self.alphas)
        except ValueError as e:
            raise ValueError(f"{e} [Q2={self.ESF.Q2} GeV^2]") from e
        nf, fo, alphas, color = (
            int(self.nf),
            int(self.fo),
            self.alphas,
            self.color_factor,
        )

        def reg(z, _args):
            return color * hell.evaluate(fid, nf, fo, alphas, z, m_Q)

        return reg


class SmallxLight(SmallxBase):
    """Massless small-x resummed coefficient function.

    Note that, as for the fixed order light coefficient functions, a factor
    ``nf`` is included.
    """

    def LO(self):
        r"""|ref| implements :eqref:`2.31`, :cite:`Bonvini:2017ogt`.

        Note
        ----
        This is *not* a leading order contribution, but the all-order
        resummed one, which is stored along the :math:`\mathcal{O}(\alpha_s^0)`
        terms (see :class:`SmallxBase`).
        """
        fid = light_ids[self.ESF.info.obs_name.kind]
        return pc.RSL(self.hell_reg(fid))


class Gluon(SmallxLight):
    """Massless gluon channel."""


class Singlet(SmallxLight):
    """Massless pure singlet channel, :eqref:`2.27` of :cite:`Bonvini:2017ogt`."""

    color_factor = hell.CF_OVER_CA
