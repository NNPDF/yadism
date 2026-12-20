"""Small-x resummed partonic channels."""

import numpy as np

from ... import hell
from .. import partonic_channel as pc

light_ids = {"F2": hell.C2G, "FL": hell.CLG}
"""Mapping structure function kind -> massless |HELL| function."""

heavy_ids = {"F2": hell.MC2G, "FL": hell.MCLG}
"""Mapping structure function kind -> massive |NC| |HELL| function."""

heavy_cc_ids = {"F2": hell.MC2CCG, "FL": hell.MCLCCG, "F3": hell.MC3CCG}
"""Mapping structure function kind -> massive |CC| |HELL| function."""

heavy_cc_min_m_Q = 0.002
"""Below this ratio :math:`m/Q` the massless limit is used for the massive |CC|
coefficient functions.

HELLx itself switches to the massless limit there, but (in version 3.0) with
the wrong weight of the matching function for |CC|.
"""

heavy_cc_fixed_order = 1
"""Highest fixed order available for the massive |CC| coefficient functions."""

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

    def hell_reg(self, terms, m_Q=None, rescale=1.0):
        r"""Build the regular kernel out of |HELL| functions.

        Parameters
        ----------
        terms : list(tuple(int, float))
            |HELL| function identifiers together with their weights
        m_Q : float or None
            ratio of the heavy quark mass to the hard scale, to be given if
            massive functions are involved
        rescale : float
            map the convolution variable :math:`z` onto the momentum fraction
            :math:`\lambda z` of |HELL|, i.e. return
            :math:`\lambda f(\lambda z)`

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
        terms = [(fid, rescale * self.color_factor * weight) for fid, weight in terms]

        def reg(z, _args):
            res = 0.0
            for fid, weight in terms:
                res += weight * hell.evaluate(fid, nf, fo, alphas, rescale * z, mass)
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

    def __init__(self, ESF, nf, m2hq):
        # partonic endpoint z_max = Q^2 / (Q^2 + 4 m^2)
        # (needed by the decorator, which the parent applies)
        self.labda = 1.0 / (1.0 + 4.0 * m2hq / ESF.Q2)
        super().__init__(ESF, nf, m2hq)

    def convolution_point(self):
        r"""Change the convolution point due to the massive quarks.

        The coefficient function vanishes above the partonic endpoint
        :math:`z_{max} = Q^2/(Q^2 + 4m^2)`. As for |CC|, the convolution is
        mapped onto :math:`[x/z_{max}, 1]`, so that the integration ends
        exactly there: a quadrature over :math:`[x, 1]` can miss the last
        piece of the support.
        """
        return self.ESF.x / self.labda

    def decorator(self, f):
        """Apply the hadronic threshold."""
        if self.ESF.x >= self.labda:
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
        return pc.RSL(self.hell_reg(terms, self.m_Q, self.labda))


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

    Being the expansion of the massless calculation, it is matched to the
    order of the evolution (``PTO``), as the fixed order asymptotic
    coefficient functions, which only retain the logarithms resummed at that
    order: this matters for mixed schemes like |FONLL|-B, see Sec. 2.2.3 of
    :cite:`Bonvini:2017ogt`.
    """

    def __init__(self, ESF, nf, m2hq):
        super().__init__(ESF, nf, m2hq)
        # and never beyond the order of the calculation itself
        self.fo = min(self.fo, ESF.info.theory["pto_evol"])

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


def asy_cc_terms(kind, nf):
    r"""Collect the massless limit of the massive |CC| coefficient functions.

    In |CC| only either the heavy quark or the heavy anti-quark is produced,
    so only half of the matching function :math:`\Delta K_{hi}` enters, see
    Sec. 2.1.3 of :cite:`Bonvini:2017ogt`:

    .. math::
        \Delta\tilde c_{2,i}^{CC}(m) &\to \Delta c_{2,i}(0) + \Delta K_{hi}(m)/2\\
        \Delta\tilde c_{L,i}^{CC}(m) &\to \Delta c_{L,i}(0)\\
        \Delta\tilde c_{3,i}^{CC}(m) &\to - \Delta K_{hi}(m)/2

    where the sign of :math:`F_3` refers to the production of a heavy quark
    (as opposed to a heavy anti-quark), as for the fixed order coefficient
    functions.

    Parameters
    ----------
    kind : str
        structure function kind
    nf : int
        number of active flavors

    Returns
    -------
    list(tuple(int, float))
        |HELL| function identifiers together with their weights
    """
    # the massless coefficient functions contain a factor nf
    if kind == "F2":
        return [(hell.C2G, 1.0 / nf), (hell.KHG, 0.5)]
    if kind == "FL":
        return [(hell.CLG, 1.0 / nf)]
    return [(hell.KHG, -0.5)]


class SmallxHeavyCC(SmallxHeavy):
    r"""Massive |CC| small-x resummed coefficient function for a heavy quark.

    One of the two quarks coupling to the W boson is massive, the other one
    is massless.

    As the fixed order massive |CC| coefficient functions, they are written in
    terms of the rescaled variable :math:`\chi = x/\lambda`, with
    :math:`\lambda = Q^2/(Q^2 + m^2)`: the convolution variable
    :math:`z \in [\chi, 1]` is related to the momentum fraction of |HELL| by
    :math:`\lambda z`, and

    .. math::
        x \int_x^\lambda \frac{dy}{y} C(y) f\left(\frac x y\right) =
        \chi \int_\chi^1 \frac{dz}{z} \lambda C(\lambda z)
        f\left(\frac \chi z\right)

    Since the fixed order coefficient functions are only available up to
    |NLO|, the resummation is matched at most to |NLO|.
    """

    def __init__(self, ESF, nf, m2hq):
        super().__init__(ESF, nf, m2hq)
        self.labda = 1.0 / (1.0 + m2hq / ESF.Q2)
        self.fo = min(self.fo, heavy_cc_fixed_order)

    def convolution_point(self):
        """Change the convolution point due to the massive quark."""
        return self.ESF.x / self.labda

    def LO(self):
        r"""|ref| implements :eqref:`2.35`, :cite:`Bonvini:2017ogt`.

        Note
        ----
        This is *not* a leading order contribution, but the all-order
        resummed one, which is stored along the :math:`\mathcal{O}(\alpha_s^0)`
        terms (see :class:`SmallxBase`).
        """
        kind = self.ESF.info.obs_name.kind
        if self.m_Q < heavy_cc_min_m_Q:
            terms = asy_cc_terms(kind, self.nf)
        else:
            terms = [(heavy_cc_ids[kind], 1.0)]
        return pc.RSL(self.hell_reg(terms, self.m_Q, self.labda))


class GluonCC(SmallxHeavyCC):
    """Massive |CC| gluon channel."""


class SingletCC(SmallxHeavyCC):
    """Massive |CC| pure singlet channel."""

    color_factor = hell.CF_OVER_CA


class SmallxAsyCC(SmallxHeavy):
    """Massless limit of the massive |CC| small-x resummed coefficient function.

    See :func:`asy_cc_terms`. As for the massive coefficient functions, the
    resummation is matched at most to |NLO|.
    """

    def __init__(self, ESF, nf, m2hq):
        super().__init__(ESF, nf, m2hq)
        self.fo = min(self.fo, ESF.info.theory["pto_evol"], heavy_cc_fixed_order)

    def LO(self):
        r"""|ref| implements the |CC| analogue of :eqref:`2.46`, :cite:`Bonvini:2017ogt`.

        Note
        ----
        This is *not* a leading order contribution, but the all-order
        resummed one, which is stored along the :math:`\mathcal{O}(\alpha_s^0)`
        terms (see :class:`SmallxBase`).
        """
        terms = asy_cc_terms(self.ESF.info.obs_name.kind, self.nf)
        return pc.RSL(self.hell_reg(terms, self.m_Q))


class AsyGluonCC(SmallxAsyCC):
    """Massless limit of the massive |CC| gluon channel."""


class AsySingletCC(SmallxAsyCC):
    """Massless limit of the massive |CC| pure singlet channel."""

    color_factor = hell.CF_OVER_CA
