from ..intrinsic import fl_cc as intrinsic
from ..light import fl_cc as light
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
        return self.nnlo(raw_cc.clns2p_reg)


class AsyNonSingletOdd(AsyNonSinglet):
    def NNLO(self):
        """|ref| implements :math:`W^+ - W^-` of :cite:`Blumlein:2014fqa`, see :mod:`.raw_cc`."""
        return self.nnlo(raw_cc.clns2m_reg)


class AsySinglet(pc.ChargedCurrentAsy):
    def NNLO(self):
        """|ref| implements the pure singlet of :cite:`Blumlein:2014fqa`, see :mod:`.raw_cc`."""
        return self.nnlo(raw_cc.clps2_reg)


class AsyGluon(pc.ChargedCurrentAsy):
    def NLO(self):
        as_norm = 2.0

        def reg(z, _args):
            return 4.0 * z * (1.0 - z) * as_norm

        return RSL(reg)

    def NNLO(self):
        """|ref| implements the gluon of :cite:`Blumlein:2014fqa`, see :mod:`.raw_cc`."""
        return self.nnlo(raw_cc.clg2_reg)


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
