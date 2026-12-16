"""Partonic channels of the massless limit."""

import numpy as np
from eko import constants

from .. import partonic_channel as pc
from .. import splitting_functions as split
from ..partonic_channel import RSL
from . import raw_cc


class PartonicChannelAsy(pc.PartonicChannel):
    """Massless limit of a coeficient function."""

    def __init__(self, *args, m2hq, n3lo_cf_variation=0):
        super().__init__(*args)
        self.L = np.log(self.ESF.Q2 / m2hq)
        self.n3lo_cf_variation = n3lo_cf_variation


class PartonicChannelAsyLLIntrinsic(PartonicChannelAsy):
    """|ref| implements |LL| part of :eqref:`10` of :cite:`nnpdf-intrinsic` from matching."""

    light_cls = lambda _esf, _nf: None

    def LO(self):
        """Return |LO| from light."""
        return self.light_cls(self.ESF, self.nf).LO()

    def lo_local(self):
        """Collect LO delta coefficient."""
        # don't rely on self.LO() since is overwritten in NLL
        lo = self.light_cls(self.ESF, self.nf).LO()
        # check LO is not vanishing
        if lo is None:
            return None
        # now, then it can only be a delta - and the delta is coming from the arguments
        return lo.args["loc"][0]

    def NLO(self):
        """|ref| implements :eqref:`10` of :cite:`nnpdf-intrinsic`."""
        lo_local = self.lo_local()
        if lo_local is None:
            return None
        l = self.L

        # since LO is a delta it is sufficient to multiply with its coefficient
        def reg(z, args):
            return lo_local * l * split.lo.pqq_reg(z, args)

        def sing(z, args):
            return lo_local * l * split.lo.pqq_sing(z, args)

        def loc(x, args):
            return lo_local * l * split.lo.pqq_local(x, args)

        return RSL(reg, sing, loc)

    @staticmethod
    def NNLO():
        """Empty, because intrinsic is only known up to |NLO|."""
        return None

    @staticmethod
    def N3LO():
        """Empty, because intrinsic is only known up to |NLO|."""
        return None


class PartonicChannelAsyNLLIntrinsicMatching(PartonicChannelAsyLLIntrinsic):
    """|ref| implements |NLL| part of :eqref:`10` of :cite:`nnpdf-intrinsic` from matching."""

    @staticmethod
    def LO():
        """Empty, because |NLL| only starts at |NLO|."""
        return None

    def NLO(self):
        """|ref| implements |NLL| part of :eqref:`10` of :cite:`nnpdf-intrinsic` from matching."""
        lo_local = self.lo_local()
        if lo_local is None:
            return None
        asnorm = 2.0

        # again, convolution with LO is trivial as it is a delta
        def sing(z, _args):
            # this coefficient function is proportional to P_qq
            # i.e. 2CF * (1.0 + z ** 2) / (1.0 - z) is the "bare" P_qq
            return (
                lo_local
                * asnorm
                * constants.CF
                * ((1.0 + z**2) / (1.0 - z) * (-2.0 * np.log(1.0 - z) - 1.0))
            )

        # MMa:
        # FortranForm@FullSimplify@Integrate[(1 + z^2)/(1 - z) (- 2 Log[1 - z] - 1), {z, 0, x}, Assumptions -> {0 < x < 1}] # pylint: disable=line-too-long
        def loc(x, _args):
            return (
                -1.0
                * lo_local
                * asnorm
                * constants.CF
                * (
                    -x * 2.0
                    + np.log(1.0 - x) * (-1.0 + x * (2.0 + x) + 2.0 * np.log(1.0 - x))
                )
            )

        return RSL(sing=sing, loc=loc)


class PartonicChannelAsyNLLIntrinsicLight(PartonicChannelAsyLLIntrinsic):
    """|ref| implements |NLL| part of :eqref:`10` of :cite:`nnpdf-intrinsic` from light.

    In practice it echos the |NLO| light coefficient function only.
    """

    @staticmethod
    def LO():
        """Empty, because |NLL| only starts at |NLO|."""
        return None

    def NLO(self):
        """|ref| implements |NLL| part of :eqref:`10` of :cite:`nnpdf-intrinsic` from light."""
        return self.light_cls(self.ESF, self.nf).NLO()


class NeutralCurrentBaseAsy(PartonicChannelAsy):
    pass


class ChargedCurrentAsy(PartonicChannelAsy):
    r"""Massless limit of a heavy charged-current channel.

    Parameters
    ----------
    cc_nnlo : bool
        include the :math:`O(a_s^2)` term, as the theory key ``CC_NNLO_massive_CGL`` does for the
        massive coefficient functions (see :func:`yadism.coefficient_functions.asy.kernels.generate_heavy_asy`)
    """

    def __init__(self, *args, cc_nnlo=False, **kwargs):
        super().__init__(*args, **kwargs)
        self.cc_nnlo = cc_nnlo

    def nnlo(self, reg, distr=False):
        r"""|NNLO| coefficient function from the functions of :mod:`.raw_cc`.

        The coefficient functions of :cite:`Blumlein:2014fqa` belong to a strong coupling with
        :math:`n_f + 1` flavors. With the coupling with :math:`n_f` flavors used by yadism,
        :math:`a_s^{(n_f+1)} = a_s^{(n_f)} \left[1 + \frac{2}{3} \ln(\mu^2/m^2)\, a_s^{(n_f)}\right]`
        (with :math:`T_R = 1/2`), so that at :math:`\mu = Q` the |NNLO| coefficient function gains
        :math:`\frac{2}{3} L\, C^{(1)}`, with :math:`C^{(1)}` the |NLO| coefficient function of the same
        channel. The massive coefficient functions of
        :mod:`yadism.coefficient_functions.heavy.cc_nnlo` carry the same term, and this one is its limit.

        Parameters
        ----------
        reg : callable
            regular part, ``reg(z, L, nf)``
        distr : bool
            add the :math:`\delta(1-z)` and plus distributions of the non-singlet channels
            (:func:`.raw_cc.cns2_distr_coeffs`)

        Returns
        -------
        RSL or None
            coefficient function, None unless ``cc_nnlo``
        """
        if not self.cc_nnlo:
            return None
        L = self.L
        nf = self.nf
        nlo = self.NLO() or RSL()  # the pure singlet starts at O(a_s^2)
        k = 2.0 / 3.0 * L

        def reg_(z, _args):
            res = reg(z, L, nf)
            if nlo.reg is not None:
                res += k * nlo.reg(z, nlo.args["reg"])
            if distr:
                res += raw_cc.cns2_plus_rest(z, L, nf)
            return res

        # coefficients of delta(1-z) and of the plus distributions, see RSL.from_distr_coeffs
        coeffs = np.zeros(5)
        if distr:
            coeffs += raw_cc.cns2_distr_coeffs(L, nf)
        if nlo.loc is not None:  # the NLO non-singlet is RSL.from_distr_coeffs
            coeffs[: len(nlo.args["loc"])] += k * nlo.args["loc"]
        if not coeffs.any():
            return RSL(reg_)
        return RSL.from_distr_coeffs(reg_, coeffs)
