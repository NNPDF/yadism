import numpy as np
import copy
import pytest
from eko import basis_rotation as br

import yadism
from yadism import hell
from yadism import observable_name as on
from yadism.strong_coupling import StrongCoupling
from yadism.coefficient_functions import Combiner
from yadism.coefficient_functions import kernels as ker
from yadism.coefficient_functions.light import f2_nc as light_f2
from yadism.coefficient_functions.smallx import kernels as sxker
from yadism.coefficient_functions.smallx import partonic_channel as sxpc

from ..test_init import theory_dict

ALPHAS = 0.2


class MockStrongCoupling:
    def alpha_s(self, _Q2, _nf):
        return ALPHAS


class MockInfo:
    def __init__(self, name, pto=2):
        self.obs_name = on.ObservableName(name)
        self.theory = {"pto": pto, "pto_evol": pto, "smallx_res": 1}
        self.strong_coupling = MockStrongCoupling()


class MockESF:
    def __init__(self, name, x=0.1, Q2=10.0, pto=2):
        self.info = MockInfo(name, pto)
        self.x = x
        self.Q2 = Q2


def fake_evaluate(fid, nf, fo, alphas, x, m_Q=0.0):
    """Recognizable fake: encodes all arguments."""
    return (fid + 1) * nf * fo * alphas / x * (1.0 + m_Q)


@pytest.fixture
def fake_hell(monkeypatch):
    calls = []

    def fake_check(fid, nf, fo, alphas, m_Q=None):
        calls.append((fid, nf, fo, alphas))
        if alphas > 0.3:
            raise ValueError("hell: alpha_s out of range")
        if fid > hell.CLG and fo > 2:
            raise ValueError("hell: fixed order not available")

    # only charm- and bottom-like masses are available
    monkeypatch.setattr(hell, "has_mass", lambda _nf, _as, m_Q: m_Q < 10.0)
    monkeypatch.setattr(hell, "has_alphas", lambda _nf, alphas: alphas <= 0.3)
    monkeypatch.setattr(hell, "check", fake_check)
    monkeypatch.setattr(hell, "evaluate", fake_evaluate)
    monkeypatch.setattr(hell, "is_active", lambda: True)
    return calls


def test_is_active():
    esf = MockESF("F2_light")
    assert sxker.is_active(esf)
    esf.info.theory["smallx_res"] = 0
    assert not sxker.is_active(esf)
    del esf.info.theory["smallx_res"]
    assert not sxker.is_active(esf)


def test_light_channels(fake_hell):
    nf = 4
    for kind, fid in (("F2", hell.C2G), ("FL", hell.CLG)):
        for pto in (1, 2, 3):
            esf = MockESF(f"{kind}_light", pto=pto)
            g = sxpc.Gluon(esf, nf)
            s = sxpc.Singlet(esf, nf)
            assert not g.allow_scale_variations
            z = 0.3
            # the resummed term sits in the O(as^0) slot only
            rsl = g[0]()
            assert rsl.sing is None and rsl.loc is None
            ref = fake_evaluate(fid, nf, pto, ALPHAS, z)
            np.testing.assert_allclose(rsl.reg(z, rsl.args["reg"]), ref)
            np.testing.assert_allclose(
                s[0]().reg(z, []), ref * hell.CF_OVER_CA, rtol=1e-14
            )
            for o in (1, 2, 3):
                assert g[o]() is None
                assert s[o]() is None
            assert fake_hell[-1] == (fid, nf, pto, ALPHAS)
            # they are classified as their fixed order counterparts
            assert ker.Kernel({21: 1.0}, g).channel == "gluon"
            assert ker.Kernel({1: 1.0}, s).channel == "singlet"


def test_alphas_out_of_range(fake_hell, monkeypatch):
    esf = MockESF("F2_light", Q2=1.23)
    monkeypatch.setattr(MockStrongCoupling, "alpha_s", lambda *_: 0.5)
    with pytest.raises(ValueError, match="Q2=1.23"):
        sxpc.Gluon(esf, 3)[0]()


def test_generate_light(fake_hell):
    nf = 3
    esf = MockESF("F2_light")
    g_w = {21: 0.5}
    s_w = {q: 0.5 for q in (-2, -1, 1, 2)}
    light = [
        ker.Kernel({1: 1.0}, light_f2.NonSinglet(esf, nf)),
        ker.Kernel(g_w, light_f2.Gluon(esf, nf)),
        ker.Kernel(s_w, light_f2.Singlet(esf, nf)),
        ker.Kernel({21: 3.0}, light_f2.GluonFL11(esf, nf)),
        ker.Kernel({1: 3.0}, light_f2.QuarkFL11(esf, nf)),
    ]
    elems = sxker.generate_light(esf, nf, light)
    assert len(elems) == 2
    assert isinstance(elems[0].coeff, sxpc.Gluon)
    assert isinstance(elems[1].coeff, sxpc.Singlet)
    assert elems[0].partons == g_w
    assert elems[1].partons == s_w
    # weights are not shared with the fixed order kernels
    assert elems[0].partons is not g_w
    # F3 is not affected, polarized is not available
    assert sxker.generate_light(MockESF("F3_light"), nf, light) == []
    with pytest.raises(NotImplementedError, match="g1"):
        sxker.generate_light(MockESF("g1_light"), nf, light)


def test_heavy_channels(fake_hell):
    nf = 3
    m2hq = 2.0
    z = 0.01
    for kind, fid, fid_ax in (
        ("F2", hell.MC2G, hell.MC2AXG),
        ("FL", hell.MCLG, hell.MCLAXG),
    ):
        esf = MockESF(f"{kind}_charm", x=1e-3, Q2=10.0)
        m_Q = np.sqrt(m2hq / 10.0)
        vv = fake_evaluate(fid, nf, 2, ALPHAS, z, m_Q)
        ax = fake_evaluate(fid_ax, nf, 2, ALPHAS, z, m_Q)
        for cls, ref in (
            (sxpc.GluonVV, vv),
            (sxpc.GluonAA, vv + ax),
            (sxpc.SingletVV, hell.CF_OVER_CA * vv),
            (sxpc.SingletAA, hell.CF_OVER_CA * (vv + ax)),
        ):
            obj = cls(esf, nf, m2hq=m2hq)
            assert not obj.allow_scale_variations
            np.testing.assert_allclose(obj[0]().reg(z, []), ref)
            for o in (1, 2, 3):
                assert obj[o]() is None
        assert (
            ker.Kernel({21: 1.0}, sxpc.GluonAA(esf, nf, m2hq=m2hq)).channel == "gluon"
        )
        assert (
            ker.Kernel({1: 1.0}, sxpc.SingletVV(esf, nf, m2hq=m2hq)).channel
            == "singlet"
        )
        # below the hadronic threshold x > Q2/(Q2 + 4m2) there is nothing
        below = MockESF(f"{kind}_charm", x=0.6, Q2=10.0)
        rsl = sxpc.GluonVV(below, nf, m2hq=m2hq)[0]()
        assert rsl.reg is None and rsl.sing is None and rsl.loc is None
        # massive coefficient functions can not be matched to N3LO
        with pytest.raises(ValueError, match="Q2=10.0"):
            sxpc.GluonVV(MockESF(f"{kind}_charm", x=1e-3, pto=3), nf, m2hq=m2hq)[0]()


def test_asy_channels(fake_hell):
    nf = 3
    m2hq = 2.0
    z = 0.01
    m_Q = np.sqrt(m2hq / 10.0)
    c2 = fake_evaluate(hell.C2G, nf, 2, ALPHAS, z, m_Q) / nf
    cl = fake_evaluate(hell.CLG, nf, 2, ALPHAS, z, m_Q) / nf
    khg = fake_evaluate(hell.KHG, nf, 2, ALPHAS, z, m_Q)
    # F2: single flavor massless + matching, FL: single flavor massless
    for kind, ref in (("F2", c2 + khg), ("FL", cl)):
        # there is no threshold in the massless limit
        esf = MockESF(f"{kind}_charm", x=0.6, Q2=10.0)
        g = sxpc.AsyGluon(esf, nf, m2hq=m2hq)
        s = sxpc.AsySinglet(esf, nf, m2hq=m2hq)
        np.testing.assert_allclose(g[0]().reg(z, []), ref)
        np.testing.assert_allclose(s[0]().reg(z, []), hell.CF_OVER_CA * ref)
        assert ker.Kernel({21: 1.0}, g).channel == "gluon"
        assert ker.Kernel({1: 1.0}, s).channel == "singlet"


def test_heavy_cc_channels(fake_hell):
    nf = 3
    m2hq = 2.0
    Q2 = 10.0
    labda = 1.0 / (1.0 + m2hq / Q2)
    m_Q = np.sqrt(m2hq / Q2)
    z = 0.01
    for kind, fid in (("F2", hell.MC2CCG), ("FL", hell.MCLCCG), ("F3", hell.MC3CCG)):
        # the fixed order is only known up to NLO, so the matching is at most NLO
        for pto in (1, 2, 3):
            esf = MockESF(f"{kind}_charm", x=1e-3, Q2=Q2, pto=pto)
            g = sxpc.GluonCC(esf, nf, m2hq=m2hq)
            s = sxpc.SingletCC(esf, nf, m2hq=m2hq)
            # rescaled variable
            np.testing.assert_allclose(g.convolution_point(), 1e-3 / labda)
            np.testing.assert_allclose(s.convolution_point(), 1e-3 / labda)
            ref = labda * fake_evaluate(fid, nf, 1, ALPHAS, labda * z, m_Q)
            np.testing.assert_allclose(g[0]().reg(z, []), ref)
            np.testing.assert_allclose(s[0]().reg(z, []), hell.CF_OVER_CA * ref)
            assert not g.allow_scale_variations
            assert ker.Kernel({21: 1.0}, g).channel == "gluon"
            assert ker.Kernel({1: 1.0}, s).channel == "singlet"
    # for tiny masses we do the massless limit ourselves
    m2hq = 1e-6 * Q2
    m_Q = 1e-3
    labda = 1.0 / (1.0 + m2hq / Q2)
    c2 = fake_evaluate(hell.C2G, nf, 1, ALPHAS, labda * z, m_Q) / nf
    cl = fake_evaluate(hell.CLG, nf, 1, ALPHAS, labda * z, m_Q) / nf
    khg = fake_evaluate(hell.KHG, nf, 1, ALPHAS, labda * z, m_Q)
    for kind, ref in (("F2", c2 + khg / 2), ("FL", cl), ("F3", -khg / 2)):
        esf = MockESF(f"{kind}_charm", x=1e-3, Q2=Q2)
        g = sxpc.GluonCC(esf, nf, m2hq=m2hq)
        np.testing.assert_allclose(g[0]().reg(z, []), labda * ref)


def test_asy_cc_channels(fake_hell):
    nf = 3
    m2hq = 2.0
    z = 0.01
    m_Q = np.sqrt(m2hq / 10.0)
    c2 = fake_evaluate(hell.C2G, nf, 1, ALPHAS, z, m_Q) / nf
    cl = fake_evaluate(hell.CLG, nf, 1, ALPHAS, z, m_Q) / nf
    khg = fake_evaluate(hell.KHG, nf, 1, ALPHAS, z, m_Q)
    # only half of the matching enters, with opposite sign for F3
    for kind, ref in (("F2", c2 + khg / 2), ("FL", cl), ("F3", -khg / 2)):
        for pto in (1, 2):
            esf = MockESF(f"{kind}_charm", x=1e-3, Q2=10.0, pto=pto)
            g = sxpc.AsyGluonCC(esf, nf, m2hq=m2hq)
            s = sxpc.AsySingletCC(esf, nf, m2hq=m2hq)
            # no rescaling in the massless limit
            assert g.convolution_point() == 1e-3
            np.testing.assert_allclose(g[0]().reg(z, []), ref)
            np.testing.assert_allclose(s[0]().reg(z, []), hell.CF_OVER_CA * ref)
            assert ker.Kernel({21: 1.0}, g).channel == "gluon"
            assert ker.Kernel({1: 1.0}, s).channel == "singlet"


def test_asy_matching_order(fake_hell):
    """The asymptotic limit follows the order of the evolution (mixed schemes)."""
    esf = MockESF("F2_charm", pto=2)
    esf.info.theory["pto_evol"] = 1
    z = 0.01
    m_Q = np.sqrt(2.0 / 10.0)
    ref = fake_evaluate(hell.C2G, 3, 1, ALPHAS, z, m_Q) / 3 + fake_evaluate(
        hell.KHG, 3, 1, ALPHAS, z, m_Q
    )
    np.testing.assert_allclose(sxpc.AsyGluon(esf, 3, m2hq=2.0)[0]().reg(z, []), ref)
    # while the massive one follows the order of the coefficient functions
    ref = fake_evaluate(hell.MC2G, 3, 2, ALPHAS, z, m_Q)
    np.testing.assert_allclose(sxpc.GluonVV(esf, 3, m2hq=2.0)[0]().reg(z, []), ref)


def test_is_discarded(fake_hell, monkeypatch):
    esf = MockESF("F2_light", Q2=10.0)
    # not FONLL: never
    assert not sxker.is_discarded(esf, 5)
    monkeypatch.setattr(MockStrongCoupling, "alpha_s", lambda *_: 0.5)
    assert not sxker.is_discarded(esf, 5)
    # FONLL below the matching scale: only if HELL can not provide it
    esf.info.theory["fonll_q2min"] = 20.0
    assert sxker.is_discarded(esf, 5)
    assert sxker.generate_light(esf, 5, []) == []
    monkeypatch.setattr(MockStrongCoupling, "alpha_s", lambda *_: 0.2)
    assert not sxker.is_discarded(esf, 5)
    # above the matching scale: never
    monkeypatch.setattr(MockStrongCoupling, "alpha_s", lambda *_: 0.5)
    esf.info.theory["fonll_q2min"] = 5.0
    assert not sxker.is_discarded(esf, 5)


sx_theory = {
    **theory_dict,
    "PTO": 1,
    "QED": 0,
    "alphaqed": 0.007496,
    "nfref": 5,
    "FNS": "ZM-VFNS",
    "smallx_res": 1,
    "RenScaleVar": True,
    "FactScaleVar": True,
}
xgrid = np.geomspace(1e-3, 1.0, 8).tolist()
sx_obs = {
    "interpolation_xgrid": xgrid,
    "interpolation_polynomial_degree": 3,
    "interpolation_is_log": True,
    "prDIS": "EM",
    "PolarizationDIS": 0.0,
    "ProjectileDIS": "electron",
    "TargetDIS": "proton",
    "PropagatorCorrection": 0.0,
    "NCPositivityCharge": None,
}


class TestRunner:
    # mc^2 < Q2 < mb^2, i.e. nf = 4
    kins = [dict(x=xgrid[1], Q2=10.0)]

    def run(self, names, **theory_update):
        obs = {**sx_obs, "observables": {n: self.kins for n in names}}
        return yadism.run_yadism({**sx_theory, **theory_update}, obs)

    def test_light(self, fake_hell):
        names = ["F2_total", "FL_total", "F3_total", "F2_bottom"]
        fo = self.run(names, smallx_res=0)
        res = self.run(names)
        pids = br.flavor_basis_pids
        ig = pids.index(21)
        nf = 4
        charges = {1: 1 / 9, 2: 4 / 9, 3: 1 / 9, 4: 4 / 9}
        for name in names:
            ofo = fo[name][0].orders
            ores = res[name][0].orders
            # no new order is generated: scale variations are not touched
            assert sorted(ofo) == sorted(ores)
            for o in ofo:
                if o != (0, 0, 0, 0):
                    np.testing.assert_allclose(ores[o][0], ofo[o][0])
            diff = ores[(0, 0, 0, 0)][0] - ofo[(0, 0, 0, 0)][0]
            # F3 is not affected and bottom is not active yet
            if name in ("F3_total", "F2_bottom"):
                np.testing.assert_allclose(diff, 0.0)
                continue
            assert np.abs(diff[ig]).max() > 0
            # color charge relation and flavor blindness of the resummed part
            for q in range(1, nf + 1):
                for pid in (q, -q):
                    np.testing.assert_allclose(
                        diff[pids.index(pid)], hell.CF_OVER_CA * diff[ig], rtol=1e-10
                    )
            # heavier flavors and the photon are not coupled
            for pid in (5, -5, 6, -6, 22):
                np.testing.assert_allclose(diff[pids.index(pid)], 0.0)
        # the single flavor contribution is weighted by its charge
        hl = self.run(["F2_charm", "F2_total"])
        hl_fo = self.run(["F2_charm", "F2_total"], smallx_res=0)
        d = {
            n: hl[n][0].orders[(0, 0, 0, 0)][0][ig]
            - hl_fo[n][0].orders[(0, 0, 0, 0)][0][ig]
            for n in hl.observables["observables"]
        }
        np.testing.assert_allclose(
            d["F2_charm"], charges[4] / sum(charges.values()) * d["F2_total"]
        )
        # matched to the right order with the right coupling
        fids, nfs, fos, alphas = zip(*fake_hell)
        assert set(fids) == {hell.C2G, hell.CLG}
        assert set(nfs) == {nf}
        assert set(fos) == {1}
        assert len(set(alphas)) == 1
        assert 0.2 < alphas[0] < 0.3

    def test_matching_order(self, fake_hell):
        self.run(["FL_total"], PTO=2, PTODIS=2)
        assert {c[2] for c in fake_hell} == {2}

    def test_errors(self, fake_hell, monkeypatch):
        with pytest.raises(ValueError, match="NLO"):
            self.run(["F2_total"], PTO=0)
        with pytest.raises(NotImplementedError, match="g1"):
            self.run(["g1_total"])
        monkeypatch.setattr(hell, "is_active", lambda: False)
        with pytest.raises(RuntimeError, match="configure"):
            self.run(["F2_total"])

    def diff(self, names, **theory_update):
        """Compute the resummed contribution to the gluon and the quarks."""
        res = self.run(names, **theory_update)
        fo = self.run(names, **theory_update, smallx_res=0)
        out = {}
        for name in names:
            ores = res[name][0].orders
            ofo = fo[name][0].orders
            assert sorted(ofo) == sorted(ores)
            for o in ofo:
                if o != (0, 0, 0, 0):
                    np.testing.assert_allclose(ores[o][0], ofo[o][0])
            out[name] = ores[(0, 0, 0, 0)][0] - ofo[(0, 0, 0, 0)][0]
        return out

    def test_heavy(self, fake_hell):
        pids = br.flavor_basis_pids
        ig = pids.index(21)
        names = ["F2_charm", "FL_charm", "F3_charm", "F2_bottom", "F2_top", "F2_light"]
        for fns, fids in (
            ("FFNS", {hell.MC2G, hell.MCLG}),
            ("FFN0", {hell.C2G, hell.CLG, hell.KHG}),
        ):
            fake_hell.clear()
            d = self.diff(names, FNS=fns, NfFF=3, PTO=2)
            for name in ("F2_charm", "FL_charm", "F2_bottom", "F2_light"):
                assert np.abs(d[name][ig]).max() > 0
                # only the 3 light flavors are active
                for q in (1, 2, 3):
                    for pid in (q, -q):
                        np.testing.assert_allclose(
                            d[name][pids.index(pid)],
                            hell.CF_OVER_CA * d[name][ig],
                            rtol=1e-10,
                        )
                for pid in (4, -4, 5, -5, 6, -6, 22):
                    np.testing.assert_allclose(d[name][pids.index(pid)], 0.0)
            # F3 is not affected, top is not available
            np.testing.assert_allclose(d["F3_charm"], 0.0)
            np.testing.assert_allclose(d["F2_top"], 0.0)
            # no axial coupling for the photon, F2_light calls the massless one
            assert {c[0] for c in fake_hell} == fids | {hell.C2G}
            assert {c[1] for c in fake_hell} == {3}
            assert {c[2] for c in fake_hell} == {2}
        # the total is the sum of all (available) parts
        names = ["F2_total", "F2_light", "F2_charm", "F2_bottom"]
        d = self.diff(names, FNS="FFNS", NfFF=3, PTO=2)
        np.testing.assert_allclose(
            d["F2_total"], d["F2_light"] + d["F2_charm"] + d["F2_bottom"]
        )

    def test_heavy_axial(self, fake_hell):
        """With a Z boson also the axial contributions are there."""
        obs = {**sx_obs, "prDIS": "NC", "observables": {"FL_charm": self.kins}}
        yadism.run_yadism({**sx_theory, "FNS": "FFNS", "NfFF": 3, "PTO": 2}, obs)
        assert {c[0] for c in fake_hell} == {hell.MCLG, hell.MCLAXG}

    def test_heavy_n3lo(self, fake_hell):
        with pytest.raises(ValueError, match="fixed order"):
            self.run(["F2_charm"], FNS="FFNS", NfFF=3, PTO=2, PTODIS=3)

    def test_heavy_cc(self, fake_hell):
        pids = br.flavor_basis_pids
        ig = pids.index(21)
        names = ["F2_charm", "FL_charm", "F3_charm", "F2_top"]
        for fns, fids in (
            ("FFNS", {hell.MC2CCG, hell.MCLCCG, hell.MC3CCG}),
            ("FFN0", {hell.C2G, hell.CLG, hell.KHG}),
        ):
            diffs = {}
            for projectile in ("positron", "electron"):
                fake_hell.clear()
                theory = {**sx_theory, "FNS": fns, "NfFF": 3, "PTO": 2}
                obs = {
                    **sx_obs,
                    "prDIS": "CC",
                    "ProjectileDIS": projectile,
                    "observables": {n: self.kins for n in names},
                }
                res = yadism.run_yadism(theory, obs)
                fo = yadism.run_yadism({**theory, "smallx_res": 0}, obs)
                d = {}
                for name in names:
                    ores = res[name][0].orders
                    ofo = fo[name][0].orders
                    assert sorted(ofo) == sorted(ores)
                    for o in ofo:
                        if o != (0, 0, 0, 0):
                            np.testing.assert_allclose(ores[o][0], ofo[o][0])
                    d[name] = ores[(0, 0, 0, 0)][0] - ofo[(0, 0, 0, 0)][0]
                diffs[projectile] = d
                # also F3 has a singlet component in massive CC
                for name in ("F2_charm", "FL_charm", "F3_charm"):
                    assert np.abs(d[name][ig]).max() > 0
                    for q in (1, 2, 3):
                        for pid in (q, -q):
                            np.testing.assert_allclose(
                                d[name][pids.index(pid)],
                                hell.CF_OVER_CA * d[name][ig],
                                rtol=1e-10,
                            )
                    for pid in (4, -4, 5, -5, 6, -6, 22):
                        np.testing.assert_allclose(d[name][pids.index(pid)], 0.0)
                np.testing.assert_allclose(d["F2_top"], 0.0)
                assert {c[0] for c in fake_hell} == fids
                # matched to NLO, as the fixed order
                assert {c[2] for c in fake_hell} == {1}
            # F3 flips sign with the charge of the W, F2 and FL do not
            for name, sign in (("F2_charm", 1), ("FL_charm", 1), ("F3_charm", -1)):
                np.testing.assert_allclose(
                    diffs["positron"][name][ig], sign * diffs["electron"][name][ig]
                )

    def test_fonll_fixed_order_thresholds(self):
        """Without resummation the physical thresholds are not needed."""
        theory = {**sx_theory, "smallx_res": 0}
        for k in ("kcThr", "kbThr", "ktThr"):
            del theory[k]
        obs = {**sx_obs, "observables": {"F2_total": [dict(x=xgrid[3], Q2=20.0)]}}
        for update in (
            dict(FNS="FONLL-FFN0", NfFF=3, FONLLParts="full"),
            dict(FNS="FONLL-FFNS", NfFF=4, FONLLParts="massless"),
        ):
            out = yadism.run_yadism({**theory, **update}, obs)
            assert np.all(np.isfinite(out["F2_total"][0].orders[(0, 0, 0, 0)][0]))

    def test_fonll_discarded(self, fake_hell, monkeypatch):
        """Below the matching scale the resummation is skipped only if the
        combination applies a step function there."""

        def out_of_range(*_args, **_kwargs):
            raise ValueError("hell: alpha_s out of range")

        monkeypatch.setattr(hell, "has_alphas", lambda _nf, _alphas: False)
        monkeypatch.setattr(hell, "check", out_of_range)
        # below mb^2
        kins = [dict(x=xgrid[1], Q2=10.0)]
        assert kins[0]["Q2"] < (sx_theory["kbThr"] * sx_theory["mb"]) ** 2
        obs = {**sx_obs, "observables": {"F2_light": kins}}
        for update in (
            dict(FNS="FONLL-FFNS", NfFF=5, FONLLParts="massless"),
            dict(FNS="FONLL-FFN0", NfFF=4, FONLLParts="full"),
        ):
            theory = {**sx_theory, **update, "PTO": 2}
            fo = yadism.run_yadism({**theory, "smallx_res": 0}, obs)
            for damp in (0, 1):
                res = yadism.run_yadism({**theory, "DAMP": damp}, obs)
                np.testing.assert_allclose(
                    res["F2_light"][0].orders[(0, 0, 0, 0)][0],
                    fo["F2_light"][0].orders[(0, 0, 0, 0)][0],
                )
            # no step function: the contribution enters the combination
            with pytest.raises(ValueError, match="out of range"):
                yadism.run_yadism({**theory, "DAMP": -1}, obs)
            # unknown combination
            no_damp = {k: v for k, v in theory.items() if k != "DAMP"}
            with pytest.raises(ValueError, match="out of range"):
                yadism.run_yadism(no_damp, obs)
            # above the matching scale it is always an error
            obs_above = {**sx_obs, "observables": {"F2_light": [dict(x=xgrid[1], Q2=50.0)]}}
            with pytest.raises(ValueError, match="out of range"):
                yadism.run_yadism({**theory, "DAMP": 0}, obs_above)

    def test_heavy_cc_flavor_sign(self, fake_hell):
        """A W+ produces c but bbar: F3 has opposite sign, F2 and FL do not."""
        ig = br.flavor_basis_pids.index(21)
        for fns in ("FFNS", "FFN0"):
            d = {}
            for hq, nf in (("charm", 3), ("bottom", 4)):
                names = [f"{k}_{hq}" for k in ("F2", "FL", "F3")]
                theory = {**sx_theory, "FNS": fns, "NfFF": nf, "PTO": 2}
                obs = {
                    **sx_obs,
                    "prDIS": "CC",
                    "ProjectileDIS": "positron",
                    "observables": {n: [dict(x=xgrid[1], Q2=50.0)] for n in names},
                }
                res = yadism.run_yadism(theory, obs)
                fo = yadism.run_yadism({**theory, "smallx_res": 0}, obs)
                for n in names:
                    d[n] = (
                        res[n][0].orders[(0, 0, 0, 0)][0][ig]
                        - fo[n][0].orders[(0, 0, 0, 0)][0][ig]
                    )
                    assert np.abs(d[n]).max() > 0
            for kind, sign in (("F2", 1), ("FL", 1), ("F3", -1)):
                c, b = d[f"{kind}_charm"], d[f"{kind}_bottom"]
                k = np.argmax(np.abs(c))
                assert np.sign(c[k]) == sign * np.sign(b[k])

    def test_provenance_and_coupling(self, fake_hell, tmp_path):
        """The output knows it is resummed, and refuses another coupling."""
        from yadism.output import Output
        from yadism.strong_coupling import StrongCoupling

        class ToyPDF:
            def xfxQ2(self, pid, x, _Q2):
                return (1.0 - x) ** 4 if pid == 21 else 0.0

            def hasFlavor(self, pid):
                return pid == 21

        res = self.run(["F2_light"], PTO=2)
        fo = self.run(["F2_light"], PTO=2, smallx_res=0)
        info = dict(res["smallx"])
        alphas = info.pop("alphas")
        assert info.pop("nf") == [[k["Q2"], 4] for k in self.kins]
        assert info.pop("discarded") == []
        assert info == hell.info()
        # the coupling which has been used, at each scale
        sc = StrongCoupling.from_theory(res.theory)
        assert [q2 for q2, _ in alphas] == [k["Q2"] for k in self.kins]
        np.testing.assert_allclose([a for _, a in alphas], [sc.alpha_s(10.0)])
        assert res.is_smallx_resummed
        assert "smallx" not in fo
        assert not fo.is_smallx_resummed
        # same coupling: fine
        val = res.apply_pdf(ToyPDF())["F2_light"][0]["result"]
        assert np.isfinite(val)
        # another coupling: only the fixed order accepts it
        other = {**res.theory, "alphas": 0.120}
        fo.apply_pdf_theory(ToyPDF(), other)
        with pytest.raises(ValueError, match="only valid for the strong coupling"):
            res.apply_pdf_theory(ToyPDF(), other)
        sc = StrongCoupling.from_theory(res.theory)
        for factor, ok in ((1.0, True), (1.001, True), (1.01, False)):
            alpha_s = lambda muR, f=factor: f * sc.alpha_s(muR**2)
            args = (ToyPDF(), alpha_s, lambda _muR: 0.0, 1.0, 1.0)
            if ok:
                res.apply_pdf_alphas_alphaqed_xir_xif(*args)
            else:
                with pytest.raises(ValueError, match="alpha_s="):
                    res.apply_pdf_alphas_alphaqed_xir_xif(*args)
        # it survives the serialization
        res.dump_tar(tmp_path / "out.tar")
        loaded = Output.load_tar(tmp_path / "out.tar")
        assert loaded["smallx"] == res["smallx"]
        with pytest.raises(ValueError, match="only valid for the strong coupling"):
            loaded.apply_pdf_theory(ToyPDF(), other)
        assert res.get_raw()["smallx"] == res["smallx"]
        # the reference is what has been used, not the editable theory card
        edited = Output.load_tar(tmp_path / "out.tar")
        edited.theory["alphas"] = 0.120
        with pytest.raises(ValueError, match="only valid for the strong coupling"):
            edited.apply_pdf(ToyPDF())
        res.apply_pdf_theory(ToyPDF(), dict(edited.theory, alphas=res.theory["alphas"]))
        # the input cards are snapshots
        theory = {**sx_theory, "PTO": 2}
        obs = {**sx_obs, "observables": {"F2_light": [dict(k) for k in self.kins]}}
        runner = yadism.Runner(theory, obs)
        theory["alphas"] = 0.2
        obs["observables"]["F2_light"][0]["Q2"] = 50.0
        late = runner.get_result()
        assert late.theory["alphas"] == sx_theory["alphas"]
        assert late["F2_light"][0].Q2 == self.kins[0]["Q2"]
        np.testing.assert_allclose(
            late["F2_light"][0].orders[(0, 0, 0, 0)][0],
            res["F2_light"][0].orders[(0, 0, 0, 0)][0],
        )
        # outputs computed before the coupling and the variant were recorded
        del loaded["smallx"]["alphas"]
        with pytest.raises(ValueError, match="only valid for the strong coupling"):
            loaded.apply_pdf_theory(ToyPDF(), other)
        loaded.apply_pdf(ToyPDF())
        del loaded["smallx"]
        assert loaded.is_smallx_resummed
        loaded.theory = None
        assert not loaded.is_smallx_resummed

    def test_reconfigured_library(self, fake_hell, monkeypatch):
        """A runner can not be evaluated with another library configuration."""
        obs = {**sx_obs, "observables": {"F2_light": self.kins}}
        runner = yadism.Runner({**sx_theory, "PTO": 2}, obs)
        fixed = yadism.Runner({**sx_theory, "PTO": 2, "smallx_res": 0}, obs)
        monkeypatch.setattr(hell, "_GENERATION", hell.generation() + 1)
        with pytest.raises(RuntimeError, match="configuration of the HELLx library"):
            runner.get_result()
        # fixed order does not care
        fixed.get_result()
        yadism.Runner({**sx_theory, "PTO": 2}, obs).get_result()

    @pytest.mark.parametrize("scheme", ["FFNS", "FFN0"])
    def test_heavy_cc_weight_nf(self, fake_hell, scheme):
        """The electroweak weight of a transition does not depend on the
        number of spectator flavors: with a permutation as CKM matrix only
        u-b, c-s and t-d are there."""
        theory = {**sx_theory, "FNS": scheme, "CKM": "0 0 1 0 1 0 1 0 0", "PTO": 2}
        expected = {"bottom": {"F2": 2.0, "F3": -2.0}, "top": {"F2": 2.0, "F3": 2.0}}
        for hq, nfs in (("bottom", (3, 4)), ("top", (3, 4, 5))):
            for kind in ("F2", "F3"):
                name = f"{kind}_{hq}"
                obs = {
                    **sx_obs,
                    "prDIS": "CC",
                    "ProjectileDIS": "positron",
                    "observables": {name: [dict(x=xgrid[1], Q2=100.0)]},
                }
                for nf in nfs:
                    # the top mass is not covered by HELL: fixed order kernels
                    smallx = hq != "top"
                    run = yadism.Runner({**theory, "NfFF": nf, "smallx_res": int(smallx)}, obs)
                    esf = run.observables[name].elements[0]
                    weights = [
                        k.partons[21]
                        for k in Combiner(esf).collect_elems()
                        if 21 in k.partons
                        and ("smallx" in type(k.coeff).__module__) == smallx
                    ]
                    assert len(weights) >= 1
                    np.testing.assert_allclose(
                        weights, expected[hq][kind], err_msg=f"{name} nf={nf}"
                    )

    def test_coupling_at_thresholds(self, fake_hell):
        """The reference coupling is found by the exact scale, and the scale
        is not moved across a flavor threshold by a square root."""

        class ToyPDF:
            def xfxQ2(self, pid, x, _Q2):
                return (1.0 - x) ** 4 if pid == 21 else 0.0

            def hasFlavor(self, pid):
                return pid == 21

        mb = 4.92
        thr = mb**2
        theory = {**sx_theory, "PTO": 2, "mb": mb, "kbThr": 1.0}
        # two scales closer than any tolerance, on the two sides
        q2s = [thr * (1 - 1e-11), thr * (1 + 1e-11)]
        obs = {**sx_obs, "observables": {"F2_light": [dict(x=xgrid[1], Q2=q) for q in q2s]}}
        out = yadism.run_yadism(theory, obs)
        (lo, a_lo), (hi, a_hi) = out["smallx"]["alphas"]
        assert [lo, hi] == q2s
        # NNLO matching: the coupling is discontinuous
        assert abs(a_hi / a_lo - 1) > 1e-4
        out.apply_pdf(ToyPDF())
        # the last point below the threshold: its square root squares onto it
        below = np.nextafter(thr, 0)
        assert below < thr <= np.sqrt(below) ** 2
        obs = {**sx_obs, "observables": {"F2_light": [dict(x=xgrid[1], Q2=below)]}}
        out = yadism.run_yadism(theory, obs)
        np.testing.assert_allclose(out["smallx"]["alphas"][0][1], a_lo, rtol=1e-8)
        res = out.apply_pdf(ToyPDF())["F2_light"][0]["result"]
        # also the fixed order terms use the coupling of the right side
        fo = yadism.run_yadism({**theory, "smallx_res": 0}, obs)
        sc = StrongCoupling.from_theory(theory)
        direct = fo.apply_pdf_alphas_alphaqed_xir_xif(
            ToyPDF(), lambda _mu: sc.alpha_s(below), lambda _mu: 0.0, 1.0, 1.0
        )["F2_light"][0]["result"]
        np.testing.assert_allclose(
            fo.apply_pdf(ToyPDF())["F2_light"][0]["result"], direct, rtol=1e-12
        )
        assert np.isfinite(res)
        # external callbacks keep the convention of a function of mu
        mus = []
        fo.apply_pdf_alphas_alphaqed_xir_xif(
            ToyPDF(), lambda mu: mus.append(mu) or 0.2, lambda _mu: 0.0, 2.0, 1.0
        )
        np.testing.assert_allclose(mus, [2.0 * np.sqrt(below)])

    def test_switch(self, fake_hell):
        """Only 0 and 1 are accepted, and "0" is not active."""
        fo = self.run(["F2_light"], PTO=2, smallx_res=0)
        for value in ("0", None, False):
            out = self.run(["F2_light"], PTO=2, smallx_res=value)
            assert not out.is_smallx_resummed
            assert "smallx" not in out
            # the saved card is normalized
            assert out.theory["smallx_res"] == 0
            np.testing.assert_allclose(
                out["F2_light"][0].orders[(0, 0, 0, 0)][0],
                fo["F2_light"][0].orders[(0, 0, 0, 0)][0],
            )
        res = self.run(["F2_light"], PTO=2, smallx_res="1")
        assert res.is_smallx_resummed and res.theory["smallx_res"] == 1
        for value in (2, -1, "NLL"):
            with pytest.raises(ValueError, match="smallx_res"):
                self.run(["F2_light"], PTO=2, smallx_res=value)
        # outputs with a card which has not been normalized
        res.theory["smallx_res"] = "0"
        del res["smallx"]
        assert not res.is_smallx_resummed

    def test_flavor_caps(self, fake_hell):
        """In a VFNS the resummed term can not have more flavors than what is
        used downstream to join the orders."""
        thr = (sx_theory["ktThr"] * sx_theory["mt"]) ** 2
        obs = {
            **sx_obs,
            "observables": {"F2_light": [dict(x=xgrid[1], Q2=q) for q in (0.5 * thr, 2 * thr)]},
        }
        theory = {**sx_theory, "PTO": 2}
        out = yadism.run_yadism(theory, obs)
        assert out.is_smallx_resummed
        for caps in (dict(MaxNfPdf=5), dict(MaxNfAs=5), dict(MaxNfPdf=5, MaxNfAs=5)):
            with pytest.raises(ValueError, match="MaxNfPdf/MaxNfAs = 5"):
                yadism.run_yadism({**theory, **caps}, obs)
            # fine below the threshold, at fixed order and in a FFNS
            below = {**sx_obs, "observables": {"F2_light": [dict(x=xgrid[1], Q2=0.5 * thr)]}}
            yadism.run_yadism({**theory, **caps}, below)
            yadism.run_yadism({**theory, **caps, "smallx_res": 0}, obs)
            yadism.run_yadism({**theory, **caps, "FNS": "FFNS", "NfFF": 5}, obs)
        # no caps given
        yadism.run_yadism({**theory, "MaxNfPdf": None, "MaxNfAs": None}, obs)

    def test_uncovered_charm_bottom(self, fake_hell, monkeypatch):
        """Top is never covered and is skipped; charm and bottom must not be
        dropped silently."""
        monkeypatch.setattr(hell, "has_mass", lambda _nf, _as, _m_Q: False)
        for fns in ("FFNS", "FFN0"):
            for name, ihq in (("F2_charm", 4), ("FL_bottom", 5)):
                with pytest.raises(ValueError, match=f"heavy quark {ihq} is not covered"):
                    self.run([name], FNS=fns, NfFF=3, PTO=2)
            res = self.run(["F2_top"], FNS=fns, NfFF=3, PTO=2)
            fo = self.run(["F2_top"], FNS=fns, NfFF=3, PTO=2, smallx_res=0)
            np.testing.assert_allclose(
                res["F2_top"][0].orders[(0, 0, 0, 0)][0],
                fo["F2_top"][0].orders[(0, 0, 0, 0)][0],
            )

    def test_vanishing_heavy_needs_no_coverage(self, fake_hell, monkeypatch):
        """No mass coverage is asked for heavy contributions which vanish."""
        monkeypatch.setattr(hell, "has_mass", lambda _nf, _as, _m_Q: False)
        mb2 = sx_theory["mb"] ** 2
        card = dict(FNS="FFNS", NfFF=4, PTO=2)
        # below the production threshold: Q2 (1-x)/x <= 4 mb^2
        q2 = 4.0 * mb2 * xgrid[-2] / (1.0 - xgrid[-2]) * 0.9
        closed = {**sx_obs, "observables": {"FL_bottom": [dict(x=xgrid[-2], Q2=q2)]}}
        out = yadism.run_yadism({**sx_theory, **card}, closed)
        fo = yadism.run_yadism({**sx_theory, **card, "smallx_res": 0}, closed)
        np.testing.assert_array_equal(
            out["FL_bottom"][0].orders[(0, 0, 0, 0)][0],
            fo["FL_bottom"][0].orders[(0, 0, 0, 0)][0],
        )
        # the massless limit has no threshold
        with pytest.raises(ValueError, match="heavy quark 5 is not covered"):
            yadism.run_yadism({**sx_theory, **card, "FNS": "FFN0"}, closed)
        # the boson does not couple to the heavy quark
        obs = {
            **sx_obs,
            "NCPositivityCharge": "d",
            "observables": {"FL_bottom": [dict(x=xgrid[1], Q2=100.0)]},
        }
        for fns in ("FFNS", "FFN0"):
            out = yadism.run_yadism({**sx_theory, **card, "FNS": fns}, obs)
            fo = yadism.run_yadism({**sx_theory, **card, "FNS": fns, "smallx_res": 0}, obs)
            np.testing.assert_array_equal(
                out["FL_bottom"][0].orders[(0, 0, 0, 0)][0],
                fo["FL_bottom"][0].orders[(0, 0, 0, 0)][0],
            )
            with pytest.raises(ValueError, match="heavy quark 5 is not covered"):
                yadism.run_yadism(
                    {**sx_theory, **card, "FNS": fns}, {**obs, "NCPositivityCharge": None}
                )

    def test_applied_theory(self, fake_hell, tmp_path):
        """A resummed output is neither applied nor exported with a card which
        the runner would refuse."""
        thr = (sx_theory["ktThr"] * sx_theory["mt"]) ** 2
        obs = {**sx_obs, "observables": {"F2_light": [dict(x=xgrid[1], Q2=0.5 * thr)]}}
        theory = {**sx_theory, "PTO": 2, "MaxNfPdf": 5, "MaxNfAs": 5}
        out = yadism.run_yadism(theory, obs)

        class Pdf:
            def hasFlavor(self, pid):
                return pid == 21

            def xfxQ2(self, pid, z, _mu2):
                return (1 - z) ** 4 if pid == 21 else 0.0

        out.apply_pdf(Pdf())
        # the varied renormalization scale crosses the top threshold
        with pytest.raises(ValueError, match="MaxNfPdf/MaxNfAs = 5"):
            out.apply_pdf_theory(Pdf(), {**out.theory, "XIR": 2.0})
        out.apply_pdf_theory(Pdf(), {**out.theory, "XIR": 2.0, "MaxNfPdf": 6, "MaxNfAs": 6})
        with pytest.raises(ValueError, match="smallx_res = 0"):
            out.apply_pdf_theory(Pdf(), {**out.theory, "smallx_res": "0"})
        # fixed order outputs are not concerned
        fo = yadism.run_yadism({**theory, "smallx_res": 0}, obs)
        fo.apply_pdf_theory(Pdf(), {**fo.theory, "XIR": 2.0})
        # export
        pytest.importorskip("pineappl")
        from yadbox.export import dump_pineappl_to_file

        for change in (dict(smallx_res="0"), dict(ktThr=0.1)):
            bad = copy.deepcopy(out)
            bad.theory.update(change)
            path = tmp_path / "bad.pineappl.lz4"
            with pytest.raises(ValueError, match="smallx_res = 0|MaxNfPdf/MaxNfAs"):
                dump_pineappl_to_file(bad, str(path), "F2_light")
            assert not path.exists()

    def test_asy_order(self, fake_hell):
        """The asymptotic terms are never matched beyond the order of the
        calculation."""
        for name in ("F2_charm", "F3_charm"):
            proc = dict(prDIS="CC") if name.startswith("F3") else {}
            for pto, ptodis, fo in ((2, 1, 1), (1, 2, 1), (2, 2, 2), (1, 1, 1)):
                del fake_hell[:]
                obs = {**sx_obs, **proc, "observables": {name: self.kins}}
                yadism.run_yadism(
                    {**sx_theory, "FNS": "FFN0", "NfFF": 3, "PTO": pto, "PTODIS": ptodis},
                    obs,
                )
                assert fake_hell
                # massive CC is only known at NLO
                assert {call[2] for call in fake_hell} == {min(fo, 1) if proc else fo}

    def test_flavors_of_applied_theory(self, fake_hell, tmp_path, monkeypatch):
        """The coupling alone can not tell two flavor schemes apart."""
        mb2 = sx_theory["mb"] ** 2
        obs = {**sx_obs, "observables": {"F2_light": [dict(x=xgrid[1], Q2=1.05 * mb2)]}}
        out = yadism.run_yadism({**sx_theory, "PTO": 2, "kbThr": 1.0}, obs)
        assert out["smallx"]["nf"] == [[1.05 * mb2, 5]]
        shifted = {**out.theory, "kbThr": 1.05}
        a5 = StrongCoupling.from_theory(out.theory).alpha_s(1.05 * mb2)
        a4 = StrongCoupling.from_theory(shifted).alpha_s(1.05 * mb2)
        # the couplings are close: make sure that the check of the coupling
        # would accept the card
        assert a4 != a5
        np.testing.assert_allclose(a4, a5, rtol=5e-3)
        monkeypatch.setattr(yadism.output, "SMALLX_ALPHAS_RTOL", 5e-3)

        class Pdf:
            def hasFlavor(self, pid):
                return pid == 21

            def xfxQ2(self, pid, z, _mu2):
                return (1 - z) ** 4 if pid == 21 else 0.0

        out.apply_pdf(Pdf())
        with pytest.raises(ValueError, match="number of flavors"):
            out.apply_pdf_theory(Pdf(), shifted)
        # outputs which do not store the flavors
        old = copy.deepcopy(out)
        del old["smallx"]["nf"]
        old.apply_pdf_theory(Pdf(), shifted)
        pytest.importorskip("pineappl")
        from yadbox.export import dump_pineappl_to_file

        out.theory = shifted
        path = tmp_path / "bad.pineappl.lz4"
        with pytest.raises(ValueError, match="number of flavors"):
            dump_pineappl_to_file(out, str(path), "F2_light")
        assert not path.exists()

    def test_export_varied_scale(self, fake_hell, tmp_path):
        """The card written next to a grid is checked at its own scales."""
        pytest.importorskip("pineappl")
        from yadbox.export import dump_pineappl_to_file

        thr = (sx_theory["ktThr"] * sx_theory["mt"]) ** 2
        obs = {**sx_obs, "observables": {"F2_light": [dict(x=xgrid[1], Q2=0.5 * thr)]}}
        out = yadism.run_yadism(
            {**sx_theory, "PTO": 2, "MaxNfPdf": 5, "MaxNfAs": 5, "XIR": 2.0}, obs
        )
        path = tmp_path / "bad.pineappl.lz4"
        with pytest.raises(ValueError, match="MaxNfPdf/MaxNfAs = 5"):
            dump_pineappl_to_file(out, str(path), "F2_light")
        assert not path.exists()

    def test_uncovered_discarded_fonll(self, fake_hell, monkeypatch):
        """An uncovered mass is not an error for the asymptotic term which
        FONLL discards."""
        monkeypatch.setattr(hell, "has_mass", lambda _nf, _as, _m_Q: False)
        mb2 = sx_theory["mb"] ** 2
        theory = {**sx_theory, "PTO": 2, "FNS": "FONLL-FFN0", "NfFF": 4, "FONLLParts": "full"}

        def run(q2, damp):
            obs = {**sx_obs, "observables": {"FL_bottom": [dict(x=xgrid[1], Q2=q2)]}}
            return yadism.run_yadism({**theory, "DAMP": damp}, obs)

        for damp in (0, 1):
            out = run(0.5 * mb2, damp)
            fo = yadism.run_yadism(
                {**theory, "DAMP": damp, "smallx_res": 0},
                {**sx_obs, "observables": {"FL_bottom": [dict(x=xgrid[1], Q2=0.5 * mb2)]}},
            )
            np.testing.assert_array_equal(
                out["FL_bottom"][0].orders[(0, 0, 0, 0)][0],
                fo["FL_bottom"][0].orders[(0, 0, 0, 0)][0],
            )
            with pytest.raises(ValueError, match="heavy quark 5 is not covered"):
                run(2.0 * mb2, damp)
        with pytest.raises(ValueError, match="heavy quark 5 is not covered"):
            run(0.5 * mb2, -1)
        with pytest.raises(ValueError, match="heavy quark 5 is not covered"):
            yadism.run_yadism(
                {**theory, "FNS": "FFN0", "DAMP": 0},
                {**sx_obs, "observables": {"FL_bottom": [dict(x=xgrid[1], Q2=0.5 * mb2)]}},
            )

    def test_threshold_side(self, fake_hell):
        """Coefficient functions, stored coupling and stored flavors agree
        for points which are exactly at a threshold."""
        from yadism.strong_coupling import matching_scales

        rng = np.random.default_rng(7)
        for mb in rng.uniform(4.0, 5.0, 12):
            theory = {**sx_theory, "PTO": 2, "mb": float(mb), "kbThr": 1.0}
            thr = matching_scales(theory)[1]
            for q2 in (float(mb) ** 2, float(mb * mb), thr, np.nextafter(thr, 0.0)):
                del fake_hell[:]
                obs = {**sx_obs, "observables": {"F2_light": [dict(x=xgrid[1], Q2=q2)]}}
                out = yadism.run_yadism(theory, obs)
                used = {(c[1], c[3]) for c in fake_hell}
                ref = out["smallx"]
                assert used == {(ref["nf"][0][1], ref["alphas"][0][1])}
                assert ref["nf"][0][1] == (5 if q2 >= thr else 4)

    def test_discarded_record(self, fake_hell, monkeypatch, tmp_path):
        """The terms skipped relying on the FONLL step function are recorded,
        and a card which keeps them is refused."""
        monkeypatch.setattr(hell, "has_mass", lambda _nf, _as, _m_Q: False)
        mb2 = sx_theory["mb"] ** 2
        theory = {
            **sx_theory,
            "PTO": 2,
            "FNS": "FONLL-FFN0",
            "NfFF": 4,
            "FONLLParts": "full",
            "DAMP": 0,
        }
        obs = {**sx_obs, "observables": {"FL_bottom": [dict(x=xgrid[1], Q2=0.5 * mb2)]}}
        out = yadism.run_yadism(theory, obs)
        assert out["smallx"]["discarded"] == [[0.5 * mb2, 5]]

        class Pdf:
            def hasFlavor(self, pid):
                return pid == 21

            def xfxQ2(self, pid, z, _mu2):
                return (1 - z) ** 4 if pid == 21 else 0.0

        out.apply_pdf(Pdf())
        out.apply_pdf_theory(Pdf(), {**out.theory, "DAMP": 1})
        for change in (dict(DAMP=-1), dict(DAMP=None), dict(kbThr=0.5)):
            with pytest.raises(ValueError, match="discards this term"):
                out.apply_pdf_theory(Pdf(), {**out.theory, **change})
        pytest.importorskip("pineappl")
        from yadbox.export import dump_pineappl_to_file

        out.theory["DAMP"] = -1
        path = tmp_path / "bad.pineappl.lz4"
        with pytest.raises(ValueError, match="discards this term"):
            dump_pineappl_to_file(out, str(path), "FL_bottom")
        assert not path.exists()

    def test_export_scope(self, fake_hell, tmp_path):
        """Only the scales of the exported observable are checked."""
        pytest.importorskip("pineappl")
        from yadbox.export import dump_pineappl_to_file

        thr = (sx_theory["ktThr"] * sx_theory["mt"]) ** 2
        obs = {
            **sx_obs,
            "observables": {
                "F2_light": [dict(x=xgrid[1], Q2=10.0)],
                "FL_light": [dict(x=xgrid[1], Q2=0.5 * thr)],
            },
        }
        out = yadism.run_yadism(
            {**sx_theory, "PTO": 2, "MaxNfPdf": 5, "MaxNfAs": 5, "XIR": 2.0}, obs
        )
        dump_pineappl_to_file(out, str(tmp_path / "f2.pineappl.lz4"), "F2_light")
        with pytest.raises(ValueError, match="MaxNfPdf/MaxNfAs = 5"):
            dump_pineappl_to_file(out, str(tmp_path / "fl.pineappl.lz4"), "FL_light")

    def test_nc_endpoint(self, fake_hell):
        """The massive NC convolution ends at the partonic endpoint."""
        from yadism.esf import conv

        q2 = 10.0
        m2 = sx_theory["mb"] ** 2
        zmax = 1.0 / (1.0 + 4.0 * m2 / q2)
        runner = yadism.Runner(
            {**sx_theory, "FNS": "FFNS", "NfFF": 4, "PTO": 2},
            {**sx_obs, "observables": {"F2_bottom": [dict(x=0.5 * zmax, Q2=q2)]}},
        )
        esf = runner.observables["F2_bottom"].elements[0]
        ch = sxpc.GluonVV(esf, 4, m2hq=m2)
        assert ch.convolution_point() == pytest.approx(0.5)
        reg = ch[0]().reg
        z = 0.7
        np.testing.assert_allclose(
            reg(z, None),
            zmax * fake_evaluate(hell.MC2G, 4, 2, ch.alphas, zmax * z, ch.m_Q),
        )
        # closed channel
        esf.x = 1.01 * zmax
        assert sxpc.GluonVV(esf, 4, m2hq=m2)[0]().reg is None

    def test_export_checks_coupling(self, fake_hell, tmp_path):
        """A grid is not written with a theory card which contradicts the
        coupling of its resummed terms."""
        pineappl = pytest.importorskip("pineappl")
        import json

        from yadbox.export import dump_pineappl_to_file

        out = self.run(["F2_light"], PTO=2, RenScaleVar=False, FactScaleVar=False)
        path = tmp_path / "ok.pineappl.lz4"
        dump_pineappl_to_file(out, str(path), "F2_light")
        meta = pineappl.grid.Grid.read(str(path)).metadata
        assert json.loads(meta["yadism_smallx"]) == out["smallx"]
        out.theory["alphas"] = 0.120
        with pytest.raises(ValueError, match="only valid for the strong coupling"):
            dump_pineappl_to_file(out, str(tmp_path / "bad.pineappl.lz4"), "F2_light")
        # fixed order outputs are not concerned
        fo = self.run(["F2_light"], PTO=2, smallx_res=0, RenScaleVar=False, FactScaleVar=False)
        fo.theory["alphas"] = 0.120
        dump_pineappl_to_file(fo, str(tmp_path / "fo.pineappl.lz4"), "F2_light")
