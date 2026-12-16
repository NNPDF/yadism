import pytest

from yadism.input import compatibility


def test_cc_nnlo_massive_only_in_ffns_and_ffn0():
    theory = dict(FNS="FFNS", NfFF=3, PTODIS=2, CC_NNLO_massive_CGL=1)
    compatibility.update_fns(theory)
    compatibility.update_fns(dict(theory, FNS="FFN0"))
    for fns in ["ZM-VFNS", "FONLL-FFNS", "FONLL-FFN0"]:
        with pytest.raises(ValueError, match="CC_NNLO_massive_CGL"):
            compatibility.update_fns(dict(theory, FNS=fns))
    # without the key every scheme is accepted
    compatibility.update_fns(dict(theory, FNS="FONLL-FFNS", CC_NNLO_massive_CGL=0))
