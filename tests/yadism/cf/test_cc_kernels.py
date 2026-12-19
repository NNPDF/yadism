import numpy as np
import pytest

from yadism import observable_name as on
from yadism.coefficient_functions.asy import kernels as aker
from yadism.coefficient_functions.heavy import kernels as hker
from yadism.coefficient_functions.light import kernels as lker

from .test_nc_kernels import check
from .test_nc_kernels import mkpc as mkpc_even
from .test_nc_kernels import mkpids
from .test_nc_kernels import mkpv as mkpv_odd


class MockCouplingConstants:
    def __init__(self, projectilePID):
        self.obs_config = dict(projectilePID=projectilePID)

    def get_weight(self, _pid, _q2, _qct, cc_mask):
        r = 0
        if "dus" in cc_mask:
            r += 1
        if "c" in cc_mask:
            r += 2
        if "b" in cc_mask:
            r += 4
        if "t" in cc_mask:
            r += 8
        return r


class MockSF:
    def __init__(self, n, projectilePID):
        self.obs_name = on.ObservableName(n)
        self.coupling_constants = MockCouplingConstants(projectilePID)
        self.m2hq = [1.0, 2.0, 3.0]


class MockESF:
    def __init__(self, sf, projectilePID, x, Q2):
        self.info = MockSF(sf, projectilePID)
        self.x = x
        self.Q2 = Q2
        self.process = "CC"


def mkpc_odd(nf, w, sgn, ihq_only=False):  # pc = parity conserving
    full_weights = dict(
        zip(
            mkpids(nf),
            [(-1) ** (j + (1 if not sgn else 0)) * w for j in range(nf)]
            + [(-1) ** (j + (1 if sgn else 0)) * w for j in range(nf)],
        )
    )
    if ihq_only:
        idx = 1 if sgn else 0
        pids = [(-1) ** (i + idx) * (i + 1) for i in range(nf)]
        return {k: ((-1) ** (nf + 1) if k < 0 else 1) * full_weights[k] for k in pids}
    return full_weights


def mkpv_even(nf, w, sgn):  # pv = parity violating
    return dict(
        zip(
            mkpids(nf),
            [(-1) ** (j + (1 if sgn else 0)) * w for j in range(nf)]
            + [(-1) ** (j + (1 if sgn else 0)) * w for j in range(nf)],
        )
    )


def test_generate_light_pc():
    for pid_base in [11, 13]:
        for sgn in [True, False]:
            esf = MockESF("F2_light", pid_base * (1 if sgn else -1), 0.1, 10)
            for nf in [3, 5]:
                w = lker.generate(esf, nf)
                norm = {3: 1, 4: 3, 5: 7}[nf]
                # q, g
                ps = [
                    mkpc_even(nf, 0.5 * norm),
                    {21: (nf + 1) * norm / nf / 2.0},
                    mkpc_even(nf, (nf + 1) * norm / nf / 2.0),
                    mkpc_odd(nf, 0.5 * norm, sgn),
                ]
                check(ps, w)


def test_generate_light_pv():
    for pid_base in [11, 13]:
        for sgn in [True, False]:
            esf = MockESF("F3_light", pid_base * (1 if sgn else -1), 0.1, 10)
            for nf in [3, 5]:
                w = lker.generate(esf, nf)
                norm = {3: 1, 4: 3, 5: 7}[nf]
                # q, g
                ps = [
                    mkpv_even(nf, 0.5 * norm, sgn),
                    mkpv_odd(nf, 0.5 * norm),
                    mkpv_odd(nf, (nf + 1) * norm / nf / 2.0),
                ]
                check(ps, w)


def test_generate_heavy_pc():
    for pid_base in [11, 13]:
        for sgn in [True, False]:
            esf = MockESF("F2_charm", pid_base * (1 if sgn else -1), 0.1, 10)
            for nf in [3, 4, 5]:
                w = hker.generate(esf, nf, ihq=4)
                gnorm = {3: 4, 4: 5, 5: 6}[nf]
                # q, g
                ps = [mkpc_odd(nf, 2, sgn, ihq_only=True), {21: gnorm}]
                check(ps, w)


# def test_generate_heavy_pv():
#     for sgn in [True, False]:
#         esf = MockESF("F3_charm", 11 * (1 if sgn else -1), 0.1, 10)
#         for nf in [3, 4, 5]:
#             w = hker.generate(esf, nf)
#             qnorm = {3: 2, 4: 4, 5: 8}[nf]
#             gnorm = {3: 4, 4: 10, 5: 24}[nf]
#             # q, g
#             ps = [mkpv(nf, qnorm, sgn), {21: (-1 if sgn else 1) * gnorm}]
#             check(ps, w)


# def test_generate_light_fonll_diff():
#     for sgn in [True, False]:
#         for esf in [
#             MockESF("F2_light", 11 * (1 if sgn else -1), 0.1, 10),
#             MockESF("F3_light", 11 * (1 if sgn else -1), 0.1, 10),
#         ]:
#             for nf in [3, 4, 5]:
#                 w = aker.generate_light_asy(esf, nf)
#                 # TODO fix
#                 qnorm = {3: 2.5 / 3, 4: 2.25, 5: 4.2}[nf]
#                 kindsgn = esf.sf.obs_name.kind == "F3"
#                 ps = [
#                     {
#                         nf + 1: (1 if kindsgn != sgn else -1) * qnorm,
#                         -(nf + 1): (1 if kindsgn != sgn else -1) * qnorm,
#                     }
#                 ]
#                 check(ps, w)


# def test_generate_heavy_fonll_diff_pc():
#     for sgn in [True, False]:
#         esf = MockESF("F2charm", 11 * (1 if sgn else -1), 0.1, 10)
#         for nl in [3, 4, 5]:
#             w = kernels.generate_heavy_asy(esf, nl)
#             norm = {3: 2, 4: 4, 5: 8}[nl]
#             # light - asy
#             ps = [
#                 mkpc(nl+1, norm, sgn),
#                 {21: norm  / 2.0},
#                 {(nl+1): 1},
#                 {21: -1}
#             ]
#             check(ps, w)


def test_cc_weights_pv_sign():
    """The parity-violating gluon and singlet depend on the W charge and on
    the heavy flavor: their sign is opposite to that of the Born weight of
    the heavy parton, in the scheme where it is active."""
    from eko import basis_rotation as br

    from yadism.coefficient_functions import kernels as ker

    # W+ produces c, bbar and t
    expected = {(4, True): 1, (5, True): -1, (6, True): 1}
    for ihq in (4, 5, 6):
        expected[(ihq, False)] = -expected[(ihq, True)]
    for pid in (-11, 11, 12, -12, -13, 13):
        cc = MockCouplingConstants(pid)
        w_plus = ker.is_w_plus_projectile(pid)
        for ihq in (4, 5, 6):
            mask = br.quark_names[ihq - 1]
            nf = ihq - 1
            pv = ker.cc_weights(cc, 10.0, mask, nf, True)
            pc = ker.cc_weights(cc, 10.0, mask, nf, False)
            # parity conserving: always positive
            assert pc["g"][21] > 0
            assert all(v > 0 for v in pc["s"].values())
            # parity violating: same size, absolute sign
            sign = expected[(ihq, w_plus)]
            assert pv["g"][21] == sign * pc["g"][21]
            for q, v in pv["s"].items():
                assert v == sign * pc["s"][q]
            # Born heavy parton, in the scheme with one more flavor
            born = ker.cc_weights(cc, 10.0, mask, ihq, True)["ns"]
            (hq,) = [q for q in born if abs(q) == ihq]
            # W+ absorbs cbar, b and tbar
            assert (hq > 0) == (expected[(ihq, w_plus)] < 0)
            assert np.sign(born[hq]) == np.sign(hq)
            assert np.sign(pv["g"][21]) == -np.sign(born[hq])
    # the size does not depend on the number of spectator flavors
    for pid in (-11, 11):
        cc = MockCouplingConstants(pid)
        for is_pv in (True, False):
            for mask, nfs in (("b", (3, 4)), ("t", (3, 4, 5))):
                ws = [ker.cc_weights(cc, 10.0, mask, nf, is_pv)["g"][21] for nf in nfs]
                # the mock couples every flavor with the same weight
                per_flavor = {"b": 4, "t": 8}[mask]
                diffs = [abs(w) - per_flavor * (min(nf + 1, 6) + (nf + 1 < br.quark_names.index(mask) + 1)) / 2 for w, nf in zip(ws, nfs)]
                assert diffs == [0.0] * len(nfs)
    # undefined for mixed masks
    with pytest.raises(ValueError, match="undefined"):
        ker.cc_weights(MockCouplingConstants(11), 10.0, "cb", 3, True)
    assert ker.cc_weights(MockCouplingConstants(11), 10.0, "cb", 3, False)["g"][21] > 0
