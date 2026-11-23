"""Small-x resummed partonic channels."""

import numpy as np

from ... import hell
from .. import partonic_channel as pc

light_ids = {"F2": hell.C2G, "FL": hell.CLG}
"""Mapping structure function kind -> massless |HELL| function."""

heavy_ids = {"F2": hell.MC2G, "FL": hell.MCLG}
"""Mapping structure function kind -> massive |NC| |HELL| function."""

heavy_axial_ids = {"F2": hell.MC2AXG, "FL": hell.MCLAXG}
"""Mapping structure function kind -> extra axial contribution to the massive
|NC| |HELL| function."""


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

    def hell_reg(self, terms, m_Q=None):
        r"""Build the regular kernel out of |HELL| functions.

        Parameters
        ----------
        terms : list(tuple(int, float))
            |HELL| function identifiers together with their weights
        m_Q : float or None
            ratio of the heavy quark mass to the hard scale, to be given if
            massive functions are involved

        Returns
        -------
        callable
            regular kernel
        """
        nf, fo, alphas = int(self.nf), int(self.fo), float(self.alphas)
        try:
            for fid, _ in terms:
                massless = fid in light_ids.values()
                hell.check(fid, nf, fo, alphas, None if massless else m_Q)
        except ValueError as e:
            raise ValueError(f"{e} [Q2={self.ESF.Q2} GeV^2]") from e
        mass = 0.0 if m_Q is None else float(m_Q)
        terms = [(fid, self.color_factor * weight) for fid, weight in terms]

        def reg(z, _args):
            res = 0.0
            for fid, weight in terms:
                res += weight * hell.evaluate(fid, nf, fo, alphas, z, mass)
            return res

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
        return pc.RSL(self.hell_reg([(fid, 1.0)]))


class Gluon(SmallxLight):
    """Massless gluon channel."""


class Singlet(SmallxLight):
    """Massless pure singlet channel, :eqref:`2.27` of :cite:`Bonvini:2017ogt`."""

    color_factor = hell.CF_OVER_CA


class SmallxHeavy(SmallxBase):
    """Small-x resummed coefficient function with a massive quark.

    Parameters
    ----------
    ESF : yadism.esf.esf.EvaluatedStructureFunction
        parent ESF
    nf : int
        number of active flavors
    m2hq : float
        heavy quark mass squared
    """

    def __init__(self, ESF, nf, m2hq):
        self.m2hq = m2hq
        self.m_Q = np.sqrt(m2hq / ESF.Q2)
        super().__init__(ESF, nf)


class SmallxHeavyNC(SmallxHeavy):
    r"""Massive |NC| small-x resummed coefficient function for a heavy quark.

    This is the contribution :math:`\Delta\tilde c_{a,i}(m)` of
    :cite:`Bonvini:2017ogt` in which the heavy quark is *not* active, i.e. its
    collinear logarithms are not factorized, and it refers to a single heavy
    flavor.
    """

    axial = False
    """Add the extra contribution proportional to the axial coupling only?"""

    def decorator(self, f):
        """Apply the hadronic threshold."""
        if self.ESF.Q2 * (1.0 - self.ESF.x) / self.ESF.x <= 4.0 * self.m2hq:
            return lambda: pc.RSL()
        return f

    def LO(self):
        r"""|ref| implements :eqref:`2.34`, :cite:`Bonvini:2017ogt`.

        The |NC| structure functions are written in :cite:`Bonvini:2017ogt` as
        :math:`(g_V^2 + g_A^2) \Delta\tilde c + g_A^2 \Delta\tilde c^{ax}`
        (see Sec. 2.1.3 there), so the axial-axial coefficient function is
        :math:`\Delta\tilde c + \Delta\tilde c^{ax}`, while the vector-vector
        one is just :math:`\Delta\tilde c`.

        Note
        ----
        This is *not* a leading order contribution, but the all-order
        resummed one, which is stored along the :math:`\mathcal{O}(\alpha_s^0)`
        terms (see :class:`SmallxBase`).
        """
        kind = self.ESF.info.obs_name.kind
        terms = [(heavy_ids[kind], 1.0)]
        if self.axial:
            terms.append((heavy_axial_ids[kind], 1.0))
        return pc.RSL(self.hell_reg(terms, self.m_Q))


class GluonVV(SmallxHeavyNC):
    """Massive vector-vector gluon channel."""


class GluonAA(SmallxHeavyNC):
    """Massive axial-axial gluon channel."""

    axial = True


class SingletVV(SmallxHeavyNC):
    """Massive vector-vector pure singlet channel."""

    color_factor = hell.CF_OVER_CA


class SingletAA(SmallxHeavyNC):
    """Massive axial-axial pure singlet channel."""

    axial = True
    color_factor = hell.CF_OVER_CA


class SmallxAsyNC(SmallxHeavy):
    r"""Massless limit of the massive |NC| small-x resummed coefficient function.

    In the limit :math:`Q \gg m` the massive coefficient function tends to

    .. math::
        \Delta\tilde c_{a,i}(m) \to \Delta c_{a,i}(0)
        + C_{a,q}^{NS,(0)} \Delta K_{hi}(m)

    with :math:`C_{2,q}^{NS,(0)} = 1` and :math:`C_{L,q}^{NS,(0)} = 0`, where
    :math:`\Delta c_{a,i}(0)` is the massless coefficient function for a
    single flavor and :math:`\Delta K_{hi}` the matching function of the
    heavy quark. This is the double counting term of |FONLL|, see
    :eqref:`2.46` of :cite:`Bonvini:2017ogt`. The extra axial contribution
    vanishes in this limit.
    """

    def LO(self):
        r"""|ref| implements :eqref:`2.46`, :cite:`Bonvini:2017ogt`.

        Note
        ----
        This is *not* a leading order contribution, but the all-order
        resummed one, which is stored along the :math:`\mathcal{O}(\alpha_s^0)`
        terms (see :class:`SmallxBase`).
        """
        kind = self.ESF.info.obs_name.kind
        # the massless coefficient functions contain a factor nf
        terms = [(light_ids[kind], 1.0 / self.nf)]
        if kind == "F2":
            terms.append((hell.KHG, 1.0))
        return pc.RSL(self.hell_reg(terms, self.m_Q))


class AsyGluon(SmallxAsyNC):
    """Massless limit of the massive gluon channel."""


class AsySinglet(SmallxAsyNC):
    """Massless limit of the massive pure singlet channel."""

    color_factor = hell.CF_OVER_CA
