import numpy as np
import pytest

from yadism.strong_coupling import StrongCoupling

from .test_init import theory_dict

theory = {
    **theory_dict,
    "PTO": 2,
    "QED": 0,
    "alphaqed": 0.007496,
    "nfref": 5,
    "mc": 1.51,
    "mb": 4.92,
    "Qmc": 1.51,
    "Qmb": 4.92,
}


def test_reference():
    for fns in ("FFNS", "ZM-VFNS"):
        sc = StrongCoupling.from_theory({**theory, "FNS": fns})
        np.testing.assert_allclose(sc.alpha_s(theory["Qref"] ** 2), theory["alphas"])
        np.testing.assert_allclose(
            sc.a_s(theory["Qref"] ** 2), theory["alphas"] / 4.0 / np.pi
        )


def test_nf():
    ffns = StrongCoupling.from_theory({**theory, "FNS": "FFNS", "NfFF": 3})
    ffn0 = StrongCoupling.from_theory({**theory, "FNS": "FONLL-FFN0", "NfFF": 4})
    vfns = StrongCoupling.from_theory({**theory, "FNS": "ZM-VFNS"})
    for Q2, nf in ((2.0, 3), (10.0, 4), (100.0, 5)):
        assert ffns.nf(Q2) == 3
        assert ffn0.nf(Q2) == 4
        assert vfns.nf(Q2) == nf
        # the default number of flavors is the one of the scheme
        assert vfns.alpha_s(Q2) == vfns.alpha_s(Q2, nf)
        assert ffns.alpha_s(Q2) == ffns.alpha_s(Q2, 3)
    # asymptotic freedom
    assert vfns.alpha_s(10.0) > vfns.alpha_s(100.0) > vfns.alpha_s(1e4)
    # the schemes are matched at the thresholds, above which less flavors run faster
    assert ffns.alpha_s(10.0) < vfns.alpha_s(10.0)
    # explicit number of flavors
    np.testing.assert_allclose(vfns.alpha_s(10.0, 3), ffns.alpha_s(10.0))


def test_unknown_fns():
    with pytest.raises(ValueError, match="not recognized"):
        StrongCoupling.from_theory({**theory, "FNS": "FONLL-C"})
