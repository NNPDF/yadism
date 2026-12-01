import collections
import contextlib
import dataclasses

import numpy as np
import pytest
import rich.progress
from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st

import yadism.input.compatibility
from yadism import log, runner, sf


ORDER = (0, 0, 0, 0)


@dataclasses.dataclass
class FakeESF:
    """Stand-in for an evaluated structure function (ESF) at one kinematic point."""

    x: float
    Q2: float
    orders: dict


def fake_esf(x, Q2, values, errors):
    return FakeESF(x, Q2, {ORDER: (np.array(values), np.array(errors))})


class DropRunner(runner.Runner):
    def __init__(self):
        class DropSF(sf.StructureFunction):
            def __init__(self):
                self.passed = False

            def drop_cache(self):
                self.passed = True

        class DropXS:
            def __init__(self):
                self.passed = True

        self.observables = dict(a=DropSF(), b=DropXS(), c=DropSF(), d=DropXS())


class GetRunner(runner.Runner):
    def __init__(self):
        self.observables = dict(a=None)


class ResultsRunner(runner.Runner):
    def __init__(self, observables):
        self.observables = observables
        self._observables = dict(observables={obs: [] for obs in observables})
        self._output = {}

        class FakeConsole:
            def __init__(self):
                self.content = []

            def print(self, *args):
                self.content.extend(args)

        self.console = FakeConsole()


class TestRunner:
    @given(st.data())
    @settings(
        suppress_health_check=[HealthCheck.function_scoped_fixture], deadline=None
    )
    def test_init(self, monkeypatch, data):
        def fake_update(*args):
            return args

        monkeypatch.setattr(yadism.input.compatibility, "update", fake_update)

        pto = data.draw(st.integers(0, 3))
        masses = {f"m{q}": v + 2.0 for v, q in enumerate("cbt")}
        kthr = {f"k{q}Thr": v + 2.0 for v, q in enumerate("cbt")}
        zm_masses = {f"ZM{q}": True for q in "cbt"}
        theory = dict(
            PTO=pto,
            PTODIS=pto,
            FNS="ZM-VFNS",
            NfFF=3,
            nfref=3,
            **masses,
            **kthr,
            **zm_masses,
            MaxNfPdf=6,
            MP=1.0,
            Qref=2.0,
            HQ="POLE",
            TMC=0,
            RenScaleVar=True,
            FactScaleVar=False,
            CKM="0.97428 0.22530 0.003470 0.22520 0.97345 0.041000 0.00862 0.04030 0.999152",
            MW=100.0,
            MZ=100.0,
            GF=1.0,
            FONLLParts="full",
            n3lo_cf_variation=(0, 0, 0, 0),
        )
        xgrid = np.geomspace(1e-5, 1.0, 6)
        observables = dict(
            interpolation_xgrid=xgrid,
            interpolation_polynomial_degree=len(xgrid) - 2,
            interpolation_is_log=True,
            prDIS="CC",
            TargetDIS=dict(Z=1.0, A=2.0),
            ProjectileDIS="electron",
            PolarizationDIS=0.0,
            PropagatorCorrection=0.0,
            NCPositivityCharge=None,
            observables={
                "F2_charm": [dict(x=0.1, Q2=10.0)],
                "XSCHORUSCC": [dict(x=0.1, y=0.5, Q2=10.0)],
            },
        )

        full_runner = runner.Runner(theory, observables)

        assert full_runner._theory["PTO"] == theory["PTO"]

        log.silent_mode = True

        full_runner = runner.Runner(theory, observables)

        assert full_runner.console.file is not None

    @given(st.text(min_size=2))
    @settings(suppress_health_check=[HealthCheck.function_scoped_fixture])
    def test_get_sf(self, monkeypatch, name):
        FakeName = collections.namedtuple("FakeName", ["name"])
        FakeSF = collections.namedtuple("FakeSF", ["obsname", "runner"])
        get_runner = GetRunner()

        assert get_runner.get_sf(FakeName("a")) is None
        monkeypatch.setattr(runner, "SF", FakeSF)
        assert get_runner.get_sf(FakeName(name)).obsname.name == name

    def test_drop(self):
        drop_runner = DropRunner()

        drop_runner.drop_cache()
        assert all(o.passed for o in drop_runner.observables.values())

    def test_replace_nans_with_0(self, caplog):
        out = {
            # metadata keys are not observables and must be left alone
            "xgrid": [0.1, 0.2],
            "_theory": dict(PTO=2),
            "F2_light": [
                fake_esf(0.1, 10.0, [1.0, np.nan, np.inf], [0.1, 0.2, 0.3]),
                None,
                fake_esf(0.2, 10.0, [1.0, 2.0, 3.0], [0.1, 0.2, 0.3]),
                fake_esf(0.3, 20.0, [1.0, 2.0, 3.0], [0.1, np.nan, 0.3]),
            ],
            "FL_light": [fake_esf(0.1, 10.0, [1.0, 2.0], [0.1, 0.2])],
        }

        with caplog.at_level("CRITICAL"):
            res = runner.Runner.replace_nans_with_0(runner.Runner, out)

        # non-finite values and errors are zeroed, finite ones are untouched
        np.testing.assert_allclose(res["F2_light"][0].orders[ORDER][0], [1.0, 0.0, 0.0])
        np.testing.assert_allclose(res["F2_light"][0].orders[ORDER][1], [0.1, 0.2, 0.3])
        np.testing.assert_allclose(res["F2_light"][2].orders[ORDER][0], [1.0, 2.0, 3.0])
        np.testing.assert_allclose(res["F2_light"][3].orders[ORDER][1], [0.1, 0.0, 0.3])
        np.testing.assert_allclose(res["FL_light"][0].orders[ORDER][0], [1.0, 2.0])
        # missing points and metadata are passed through
        assert res["F2_light"][1] is None
        assert res["xgrid"] == out["xgrid"]
        assert res["_theory"] == out["_theory"]
        # the input is not modified
        assert np.isnan(out["F2_light"][0].orders[ORDER][0][1])

        # one message, for the observable that held non-finite values, with
        # their number and the points where they were found
        assert len(caplog.records) == 1
        message = caplog.records[0].getMessage()
        assert "F2_light: 3 NaNs" in message
        assert "2 point(s)" in message
        assert "[0.1, 10.0]" in message
        assert "[0.3, 20.0]" in message
        assert "[0.2, 10.0]" not in message
        assert "FL_light" not in caplog.text
        assert "xgrid" not in caplog.text

    def test_replace_nans_with_0_all_finite(self, caplog):
        out = {"F2_light": [fake_esf(0.1, 10.0, [1.0, 2.0], [0.1, 0.2])]}
        with caplog.at_level("CRITICAL"):
            res = runner.Runner.replace_nans_with_0(runner.Runner, out)
        np.testing.assert_allclose(res["F2_light"][0].orders[ORDER][0], [1.0, 2.0])
        # nothing was replaced, so nothing is reported
        assert len(caplog.records) == 0

    def test_replace_nans_strict(self, caplog):
        class StrictRunner:
            strict_nans = True

        finite = {"F2_light": [fake_esf(0.1, 10.0, [1.0, 1.0], [0.1, 0.1])]}
        broken = {"F2_charm": [fake_esf(0.5, 2.0, [1.0, np.nan], [0.1, 0.1])]}

        # the default is to replace, not to raise
        assert runner.Runner.strict_nans is False
        # finite output passes through untouched
        res = runner.Runner.replace_nans_with_0(StrictRunner, finite)
        np.testing.assert_allclose(res["F2_light"][0].orders[ORDER][0], [1.0, 1.0])
        # a non-finite value raises instead of becoming a plausible zero
        with pytest.raises(ValueError, match="F2_charm: 1 non-finite") as error:
            runner.Runner.replace_nans_with_0(StrictRunner, broken)
        assert "[0.5, 2.0]" in str(error.value)

    @given(st.lists(st.text()))
    @settings(suppress_health_check=[HealthCheck.function_scoped_fixture])
    def test_result(self, monkeypatch, names):
        @dataclasses.dataclass
        class FakeESF:
            Q2: float

            def get_result(self):
                return None

        class FakeSF:
            def __init__(self, name):
                self.name = name
                self.elements = [FakeESF(Q2) for Q2 in range(1, 4)]

            def __len__(self):
                return len(self.elements)

        obss = {name: FakeSF(name) for name in names}
        results_runner = ResultsRunner(obss)

        @contextlib.contextmanager
        def fake_progress(*args, **kwargs):
            class FakeProgress:
                def add_task(self, *args, **kwargs):
                    return None

                def update(self, *args, **kwargs):
                    pass

            yield FakeProgress()

        monkeypatch.setattr(rich.progress, "Progress", fake_progress)
        assert results_runner.get_result() is not None

    def test_muon_projectile(self):
        theory = dict(
            PTO=0,
            PTODIS=0,
            FNS="ZM-VFNS",
            NfFF=3,
            nf0=3,
            Q0=2.0,
            mc=2.0,
            mb=3.0,
            mt=4.0,
            kcThr=1.0,
            kbThr=1.0,
            ktThr=1.0,
            ZMc=True,
            ZMb=True,
            ZMt=True,
            MaxNfPdf=6,
            MP=1.0,
            HQ="POLE",
            TMC=0,
            RenScaleVar=True,
            FactScaleVar=False,
            CKM="0.97428 0.22530 0.003470 0.22520 0.97345 0.041000 0.00862 0.04030 0.999152",
            MW=100.0,
            MZ=100.0,
            GF=1.0,
            FONLLParts="full",
            n3lo_cf_variation=(0, 0, 0, 0),
        )
        xgrid = np.geomspace(1e-5, 1.0, 6)
        observables = dict(
            interpolation_xgrid=xgrid,
            interpolation_polynomial_degree=len(xgrid) - 2,
            interpolation_is_log=True,
            prDIS="CC",
            TargetDIS=dict(Z=1.0, A=2.0),
            ProjectileDIS="muon",
            PolarizationDIS=0.0,
            PropagatorCorrection=0.0,
            NCPositivityCharge=None,
            observables={
                "F2_charm": [dict(x=0.1, Q2=10.0)],
            },
        )
        rn = runner.Runner(theory, observables)
        assert (
            rn.configs.managers["coupling_constants"].obs_config["projectilePID"] == 13
        )

    def test_legacy_q0_nf0_compatibility(self):
        theory = dict(
            PTO=0,
            PTODIS=0,
            FNS="ZM-VFNS",
            NfFF=3,
            nf0=3,
            Q0=2.0,
            mc=2.0,
            mb=3.0,
            mt=4.0,
            kcThr=1.0,
            kbThr=1.0,
            ktThr=1.0,
            ZMc=True,
            ZMb=True,
            ZMt=True,
            MaxNfPdf=6,
            MP=1.0,
            HQ="POLE",
            TMC=0,
            RenScaleVar=True,
            FactScaleVar=False,
            CKM="0.97428 0.22530 0.003470 0.22520 0.97345 0.041000 0.00862 0.04030 0.999152",
            MW=100.0,
            MZ=100.0,
            GF=1.0,
            FONLLParts="full",
            n3lo_cf_variation=(0, 0, 0, 0),
        )
        xgrid = np.geomspace(1e-5, 1.0, 6)
        observables = dict(
            interpolation_xgrid=xgrid,
            interpolation_polynomial_degree=len(xgrid) - 2,
            interpolation_is_log=True,
            prDIS="CC",
            TargetDIS=dict(Z=1.0, A=2.0),
            ProjectileDIS="electron",
            PolarizationDIS=0.0,
            PropagatorCorrection=0.0,
            NCPositivityCharge=None,
            observables={
                "F2_charm": [dict(x=0.1, Q2=10.0)],
            },
        )
        rn = runner.Runner(theory, observables)
        assert rn.configs.managers["threshold"].origin == (4.0, 3)

        # When Qref is explicitly given without nfref, do not mix Qref with legacy nf0
        theory_with_qref = theory | dict(Qref=5.0)
        rn_qref = runner.Runner(theory_with_qref, observables)
        assert rn_qref._theory["Qref"] == 5.0
        assert rn_qref._theory["nfref"] is None
        assert rn_qref.configs.managers["threshold"].origin == (25.0, 6)


class TestConfig:
    @given(st.text(), st.text())
    def test_init(self, theory, managers):
        config = runner.RunnerConfigs(theory, managers)

        assert config.theory == theory
        assert config.managers == managers

    @given(
        st.dictionaries(st.text(), st.floats()),
        st.dictionaries(st.text(), st.functions()),
        st.data(),
    )
    def test_getattribute(self, theory, managers, data):
        theory["mykey"] = None
        theory["anotherkey"] = data.draw(st.binary())
        managers["mykey"] = data.draw(st.integers())
        managers["yourkey"] = data.draw(st.characters())
        config = runner.RunnerConfigs(theory, managers)

        assert config.mykey == managers["mykey"]
        assert config.yourkey == managers["yourkey"]
        assert config.anotherkey == theory["anotherkey"]
        assert isinstance(config.theory, dict)

        managers["theory"] = data.draw(st.text())
        config = runner.RunnerConfigs(theory, managers)

        assert config.theory == managers["theory"]
        with pytest.raises(AttributeError):
            config.missing
