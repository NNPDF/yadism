from .. import splitting_functions as split
from ..intrinsic import f3_cc as intrinsic
from ..light import f3_cc as light
from ..partonic_channel import RSL, EmptyPartonicChannel
from . import partonic_channel as pc
from . import raw_cc


class AsyNonSinglet(pc.ChargedCurrentAsy, light.NonSingletEven):
    """Quark that couples to the boson: up to |NLO| the massless limit is the light coefficient function."""

    def NNLO(self):
        """The :math:`O(a_s^2)` terms are in :class:`AsyNonSingletEven` and :class:`AsyNonSingletOdd`."""
        return None


class AsyNonSingletEven(AsyNonSinglet):
    def NNLO(self):
        """|ref| implements :math:`W^+ + W^-` of :cite:`Blumlein:2014fqa`, see :mod:`.raw_cc`."""
        return self.nnlo(raw_cc.c3ns2p_reg, distr=True)


class AsyNonSingletOdd(AsyNonSinglet):
    def NNLO(self):
        """|ref| implements :math:`W^+ - W^-` of :cite:`Blumlein:2014fqa`, see :mod:`.raw_cc`."""
        return self.nnlo(raw_cc.c3ns2m_reg, distr=True)


class AsySinglet(pc.ChargedCurrentAsy):
    def NNLO(self):
        """|ref| implements the pure singlet of :cite:`Blumlein:2014fqa`, see :mod:`.raw_cc`."""
        return self.nnlo(raw_cc.c3ps2_reg)


class AsyGluon(pc.ChargedCurrentAsy):
    def NLO(self):
        def reg(z, args):
            return -self.L * split.lo.pqg_single(z, args)

        return RSL(reg)

    def NNLO(self):
        """|ref| implements the gluon of :cite:`Blumlein:2014fqa`, see :mod:`.raw_cc`."""
        return self.nnlo(raw_cc.c3g2_reg)


class AsyLLNonSinglet(EmptyPartonicChannel):
    pass


class AsyNLLNonSinglet(EmptyPartonicChannel):
    pass


class AsyNNLLNonSinglet(EmptyPartonicChannel):
    pass


class AsyNNNLLNonSinglet(EmptyPartonicChannel):
    pass


class AsyLLIntrinsic(pc.PartonicChannelAsyLLIntrinsic):
    light_cls = light.NonSingletEven


class AsyNLLIntrinsicMatching(pc.PartonicChannelAsyNLLIntrinsicMatching):
    light_cls = light.NonSingletEven


class AsyNLLIntrinsicLight(pc.PartonicChannelAsyNLLIntrinsicLight):
    light_cls = light.NonSingletEven
