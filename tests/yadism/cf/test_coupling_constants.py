import numpy as np
import pytest

import yadism.coefficient_functions.coupling_constants as coupl

from .test_nc_kernels import MockCouplingConstants


class MockCouplingEMConstants(MockCouplingConstants):
    def __init__(self):
        self.charges = {1: -1 / 3, 2: 2 / 3, 3: -1 / 3, 4: 2 / 3, 5: -1 / 3, 6: 2 / 3}


class TestCouplingConstanst:
    def test_vectorial(self):
        th_d = dict(sin2theta_weak=1.0)
        obs_d = dict()
        assert coupl.CouplingConstants(th_d, obs_d).vectorial_coupling(21) == 0

    def test_get_weight(self):
        th_d = dict(sin2theta_weak=1.0)

        # EM
        obs_d = dict(
            projectilePID=11,
            polarization=0.0,
            process="EM",
            propagatorCorrection=0,
            nc_pos_charge=None,
        )
        assert coupl.CouplingConstants(th_d, obs_d).get_weight(1, 90, "VA") == 0
        assert coupl.CouplingConstants(th_d, obs_d).get_weight(1, 90, "AV") == 0
        assert coupl.CouplingConstants(th_d, obs_d).get_weight(1, 90, "AA") == 0
        # in NC at Q2=0 this actually is formally equal to EM
        th_d = dict(sin2theta_weak=0.5, MZ2=100)
        obs_d = dict(
            projectilePID=11,
            polarization=0.0,
            process="NC",
            propagatorCorrection=0.5,
            nc_pos_charge=None,
        )
        assert coupl.CouplingConstants(th_d, obs_d).get_weight(1, 0, "VA") == 0
        assert coupl.CouplingConstants(th_d, obs_d).get_weight(1, 0, "AV") == 0
        assert coupl.CouplingConstants(th_d, obs_d).get_weight(1, 0, "AA") == 0

        # CC - needs from_dict to convert CKM
        th_d = dict(
            MZ=91.1876,
            MW=80.398,
            CKM="0.97428 0.22530 0.003470 0.22520 0.97345 0.041000 0.00862 0.04030 0.999152",
        )
        obs_d = dict(
            prDIS="CC",
            PolarizationDIS=0.0,
            PropagatorCorrection=0,
            NCPositivityCharge=None,
        )
        assert (
            coupl.CouplingConstants.from_dict(th_d, obs_d).get_weight(
                1, 0, None, cc_mask="b"
            )
            == 0
        )

        # Unknown
        th_d = dict(sin2theta_weak=1.0)
        obs_d = dict(
            projectilePID=11,
            polarization=0.0,
            process="XX",
            propagatorCorrection=0,
            nc_pos_charge=None,
        )
        with pytest.raises(ValueError, match="Unknown"):
            coupl.CouplingConstants(th_d, obs_d).get_weight(1, 90, "VV")

    def test_pos(self):
        th_d = dict(sin2theta_weak=1.0)

        # EM
        obs_d = dict(
            projectilePID=11,
            polarization=0.0,
            process="EM",
            propagatorCorrection=0,
            nc_pos_charge="up",
        )
        assert coupl.CouplingConstants(th_d, obs_d).get_weight(1, 90.0, "VV") == 0.0
        assert (
            coupl.CouplingConstants(th_d, obs_d).get_weight(2, 90.0, "VV") == 4.0 / 9.0
        )
        assert coupl.CouplingConstants(th_d, obs_d).get_weight(3, 90.0, "VV") == 0.0

        # must have no effect in CC
        th_d = dict(
            MZ=91.1876,
            MW=80.398,
            CKM="0.97428 0.22530 0.003470 0.22520 0.97345 0.041000 0.00862 0.04030 0.999152",
        )
        obs_d = dict(
            prDIS="CC",
            PolarizationDIS=0.0,
            PropagatorCorrection=0,
            NCPositivityCharge="up",
        )
        assert not np.isclose(
            coupl.CouplingConstants.from_dict(th_d, obs_d).get_weight(
                1, 90.0, None, cc_mask="dus"
            ),
            0.0,
        )

    def test_from_dict(self):
        # MW = MZ / sqrt(2), so that sin^2(theta_W) = 1 - MW^2/MZ^2 = 0.5
        MZ = 80
        MW = MZ / np.sqrt(2)
        sin2tw = 1 - MW**2 / MZ**2
        th_d = dict(
            MZ=MZ,
            MW=MW,
            CKM="0.97428 0.22530 0.003470 0.22520 0.97345 0.041000 0.00862 0.04030 0.999152",
        )
        obs_d = dict(
            PolarizationDIS=0.0,
            prDIS="EM",
            PropagatorCorrection=0,
            NCPositivityCharge=None,
        )
        coupl_const = coupl.CouplingConstants.from_dict(th_d, obs_d)

        assert coupl_const.theory_config["MZ2"] == MZ**2
        assert coupl_const.theory_config["MW2"] == MW**2
        assert np.isclose(coupl_const.theory_config["sin2theta_weak"], 0.5)

        new_th_ckm = dict(
            MZ=MZ,
            MW=MW,
            CKM=[
                0.97428,
                0.22530,
                0.003470,
                0.22520,
                0.97345,
                0.041000,
                0.00862,
                0.04030,
                0.999152,
            ],
        )
        new_coupl_const = coupl.CouplingConstants.from_dict(new_th_ckm, obs_d)
        assert coupl_const.theory_config["CKM"] == new_coupl_const.theory_config["CKM"]

        # Muon projectiles and aliases
        obs_d["ProjectileDIS"] = "muon"
        assert (
            coupl.CouplingConstants.from_dict(th_d, obs_d).obs_config["projectilePID"]
            == 13
        )
        obs_d["ProjectileDIS"] = "antimuon"
        assert (
            coupl.CouplingConstants.from_dict(th_d, obs_d).obs_config["projectilePID"]
            == -13
        )
        obs_d["ProjectileDIS"] = "mu-"
        assert (
            coupl.CouplingConstants.from_dict(th_d, obs_d).obs_config["projectilePID"]
            == 13
        )
        obs_d["ProjectileDIS"] = "mu+"
        assert (
            coupl.CouplingConstants.from_dict(th_d, obs_d).obs_config["projectilePID"]
            == -13
        )
        obs_d["ProjectileDIS"] = "anti-neutrino"
        assert (
            coupl.CouplingConstants.from_dict(th_d, obs_d).obs_config["projectilePID"]
            == -12
        )
        obs_d["ProjectileDIS"] = 13
        assert (
            coupl.CouplingConstants.from_dict(th_d, obs_d).obs_config["projectilePID"]
            == 13
        )
        obs_d["ProjectileDIS"] = -13
        assert (
            coupl.CouplingConstants.from_dict(th_d, obs_d).obs_config["projectilePID"]
            == -13
        )

        # Unknown projectile (including unsupported tau)
        for unsupported in ["unknown_particle", "tau", "antitau", 15, -15, 16, -16]:
            obs_d["ProjectileDIS"] = unsupported
            with pytest.raises(ValueError, match="Unknown projectile"):
                coupl.CouplingConstants.from_dict(th_d, obs_d)

    def test_muon_scattering(self):
        th_d = dict(
            MZ=91.1876,
            MW=80.398,
            CKM="0.97428 0.22530 0.003470 0.22520 0.97345 0.041000 0.00862 0.04030 0.999152",
        )
        for proj_e, proj_mu in [
            ("electron", "muon"),
            ("positron", "antimuon"),
            ("electron", "mu-"),
            ("positron", "mu+"),
        ]:
            for proc in ["EM", "NC", "CC"]:
                obs_e = dict(
                    ProjectileDIS=proj_e,
                    PolarizationDIS=0.0,
                    prDIS=proc,
                    PropagatorCorrection=0,
                    NCPositivityCharge=None,
                )
                obs_mu = dict(
                    ProjectileDIS=proj_mu,
                    PolarizationDIS=0.0,
                    prDIS=proc,
                    PropagatorCorrection=0,
                    NCPositivityCharge=None,
                )
                cc_e = coupl.CouplingConstants.from_dict(th_d, obs_e)
                cc_mu = coupl.CouplingConstants.from_dict(th_d, obs_mu)
                for q in range(1, 6):
                    w_e = cc_e.get_weight(
                        q, 90.0, "VV" if proc != "CC" else None, cc_mask="dus"
                    )
                    w_mu = cc_mu.get_weight(
                        q, 90.0, "VV" if proc != "CC" else None, cc_mask="dus"
                    )
                    assert np.isclose(w_e, w_mu)

    def test_partonic_coupling_fl11(self):
        th_d = dict(
            MZ=80,
            MW=80 / np.sqrt(2),  # sin^2(theta_W) = 0.5
            CKM="0.97428 0.22530 0.003470 0.22520 0.97345 0.041000 0.00862 0.04030 0.999152",
        )
        obs_d = dict(
            projectilePID=11,
            PolarizationDIS=0.0,
            prDIS="EM",
            PropagatorCorrection=0,
            NCPositivityCharge=None,
        )
        coupl_const = coupl.CouplingConstants.from_dict(th_d, obs_d)
        eq = np.array(list(MockCouplingEMConstants().charges.values()), dtype=float)
        for pid in range(1, 7):
            mean_e = np.mean(eq[:pid])

            # quark coupling type is the average * charge
            np.testing.assert_allclose(
                coupl_const.partonic_coupling_fl11("phph", pid, pid, "VV"),
                coupl_const.electric_charge[pid] * mean_e,
            )


class TestLeptonicHadronic:
    def test_cc(self):
        th_d = dict(
            MZ=91.1876,
            MW=80.398,
            CKM="0.97428 0.22530 0.003470 0.22520 0.97345 0.041000 0.00862 0.04030 0.999152",
        )
        obs_d = dict(
            prDIS="EM",
            projectilePID=11,
            PolarizationDIS=0.0,
            PropagatorCorrection=0,
            NCPositivityCharge=None,
        )
        coupl_const = coupl.CouplingConstants.from_dict(th_d, obs_d)

        assert coupl_const.leptonic_coupling("WW", None) == 2

    def test_pure_em(self):
        th_d = dict(sin2theta_weak=1.0)

        for projPID in [-12, -11, 11, 12]:
            obs_d = dict(
                prDIS="EM",
                projectilePID=projPID,
                polarization=0.0,
                propagatorCorrection=0,
                nc_pos_charge=None,
            )
            coupl_const = coupl.CouplingConstants(th_d, obs_d)

            assert coupl_const.leptonic_coupling("phph", "VA") == 0
            if abs(projPID) == 12:  # VV for neutrinos is still 0 in pure EM
                assert coupl_const.leptonic_coupling("phph", "VV") == 0
            else:
                assert coupl_const.leptonic_coupling("phph", "VV") != 0

            assert coupl_const.partonic_coupling("phph", 1, "VA") == 0
            assert coupl_const.partonic_coupling("phph", 1, "VV") != 0

    def test_nc_interference(self):
        th_d = dict(sin2theta_weak=1.0)

        obs_d_em = dict(
            process="EM",
            projectilePID=11,
            polarization=0.5,
            propagatorCorrection=0,
            nc_pos_charge=None,
        )
        coupl_const_em = coupl.CouplingConstants(th_d, obs_d_em)
        obs_d_ep = dict(
            process="EM",
            projectilePID=-11,
            polarization=-0.5,
            propagatorCorrection=0,
            nc_pos_charge=None,
        )
        coupl_const_ep = coupl.CouplingConstants(th_d, obs_d_ep)

        assert coupl_const_em.leptonic_coupling(
            "phZ", "VA"
        ) == coupl_const_ep.leptonic_coupling("phZ", "VA")
        assert coupl_const_em.partonic_coupling(
            "phZ", 1, "VA"
        ) == coupl_const_ep.partonic_coupling("phZ", 1, "VA")

    def test_pure_z(self):
        th_d = dict(sin2theta_weak=1.0)

        obs_d_nu = dict(
            process="EM",
            projectilePID=12,
            polarization=0.7,
            propagatorCorrection=0,
            nc_pos_charge=None,
        )
        coupl_const_nu = coupl.CouplingConstants(th_d, obs_d_nu)
        obs_d_nubar = dict(
            process="EM",
            projectilePID=-12,
            polarization=-0.7,
            propagatorCorrection=0,
            nc_pos_charge=None,
        )
        coupl_const_nubar = coupl.CouplingConstants(th_d, obs_d_nubar)

        assert coupl_const_nu.leptonic_coupling(
            "ZZ", "VA"
        ) == coupl_const_nubar.leptonic_coupling("ZZ", "VA")
        assert coupl_const_nu.partonic_coupling(
            "ZZ", 1, "VA"
        ) == coupl_const_nubar.partonic_coupling("ZZ", 1, "VA")

    def test_unknown(self):
        th_d = dict(sin2theta_weak=1.0)
        obs_d = dict(
            process="EM",
            projectilePID=12,
            polarization=0.7,
            propagatorCorrection=0,
            nc_pos_charge=None,
        )
        coupl_const = coupl.CouplingConstants(th_d, obs_d)
        with pytest.raises(ValueError, match="Unknown"):
            coupl_const.leptonic_coupling("XX", "VV")
        with pytest.raises(ValueError, match="Unknown"):
            coupl_const.partonic_coupling("XX", 1, "VV")


class TestPropagator:
    def test_cc(self):
        th_d = dict(sin2theta_weak=0.5, MZ2=100, MW2=80**2)
        obs_d = dict(process="EM", propagatorCorrection=0, nc_pos_charge=None)
        coupl_const = coupl.CouplingConstants(th_d, obs_d)

        assert coupl_const.propagator_factor("WW", 0.0) == 0.0

    def test_pure_em(self):
        th_d = dict(sin2theta_weak=0.5, MZ2=80, MW2=100**2)
        obs_d = dict(process="EM", propagatorCorrection=0, nc_pos_charge=None)
        coupl_const = coupl.CouplingConstants(th_d, obs_d)

        assert coupl_const.propagator_factor("phph", 91.2) == 1.0

    def test_nc_interference(self):
        th_d = dict(sin2theta_weak=0.5, MZ2=100, MW2=80**2)
        obs_d = dict(process="EM", propagatorCorrection=0, nc_pos_charge=None)
        coupl_const = coupl.CouplingConstants(th_d, obs_d)

        assert coupl_const.propagator_factor("phZ", 0.0) == 0.0

    def test_pure_z(self):
        th_d = dict(sin2theta_weak=0.5, MZ2=80, MW2=100**2)
        obs_d = dict(process="EM", propagatorCorrection=0, nc_pos_charge=None)
        coupl_const = coupl.CouplingConstants(th_d, obs_d)

        assert coupl_const.propagator_factor(
            "phZ", 91.2
        ) ** 2 == coupl_const.propagator_factor("ZZ", 91.2)

    def test_unknown(self):
        th_d = dict(sin2theta_weak=0.5, MZ2=91.1876)
        obs_d = dict(process="EM", propagatorCorrection=0, nc_pos_charge=None)
        coupl_const = coupl.CouplingConstants(th_d, obs_d)

        with pytest.raises(ValueError, match="Unknown"):
            coupl_const.propagator_factor("XX", 10)


class TestCKM2Matrix:
    def test_init(self):
        coupl.CKM2Matrix(np.arange(9))
        # it is mandatory a 3x3 matrix (so deserves len=9 input)
        with pytest.raises(ValueError, match="reshape"):
            coupl.CKM2Matrix(np.arange(4))

    def test_getitem(self):
        ckm = coupl.CKM2Matrix(np.arange(9))
        # tuple = !tuple
        assert (ckm[2] == ckm[(2,)]).all()
        # rank = 2
        with pytest.raises(KeyError, match="3x3"):
            _ = ckm[2, 1, 0]
        # names available
        assert ckm[2, 1] == 0
        assert ckm["c", 1] == ckm[4, 1]
        assert ckm["t", "b"] == 8
        assert ckm[2, 1] == ckm[2][0] == ckm[:, 1][0]

    def test_call(self):
        ckm = coupl.CKM2Matrix(np.arange(9))
        assert (ckm[2] == ckm(2)).all()
        assert (ckm[:, 1] == ckm(1)).all()

    def test_masked(self):
        ckm = coupl.CKM2Matrix(np.ones(9))
        # number of active elements
        assert ckm.masked("dus").m.sum() == 2
        assert ckm.masked("c").m.sum() == 2
        assert ckm.masked("b").m.sum() == 2
        assert ckm.masked("t").m.sum() == 3

    def test_from_str(self):
        ra = (0.5 * np.random.rand(9) + 1.0) / 1.5
        ra_s = " ".join([str(x) for x in ra])
        np.testing.assert_allclose(
            coupl.CKM2Matrix(ra**2).m, coupl.CKM2Matrix.from_str(ra_s).m
        )


class TestSin2ThetaWeak:
    """sin^2(theta_W): SIN2TW of the card if given, else 1 - MW^2/MZ^2 (G_mu scheme)."""

    MZ = 91.1880
    MW = 80.3692

    def test_derived(self, caplog):
        assert np.isclose(
            coupl.sin2theta_weak(dict(MZ=self.MZ, MW=self.MW)),
            1 - self.MW**2 / self.MZ**2,
        )
        assert "inconsistent" not in caplog.text

    @pytest.mark.parametrize("missing", ["MW", "MZ"])
    def test_missing_mass(self, missing):
        th_d = dict(MZ=self.MZ, MW=self.MW, SIN2TW=0.22321)
        del th_d[missing]
        with pytest.raises(ValueError, match=missing):
            coupl.sin2theta_weak(th_d)

    def test_consistent_card_value(self, caplog):
        sin2tw = round(1 - self.MW**2 / self.MZ**2, 6)
        th_d = dict(MZ=self.MZ, MW=self.MW, SIN2TW=sin2tw)
        assert coupl.sin2theta_weak(th_d) == sin2tw
        assert "inconsistent" not in caplog.text

    def test_inconsistent_card_value(self, caplog):
        # the NNPDF4.1 theory cards: SIN2TW = 0.22348, while 1 - MW^2/MZ^2 = 0.22321;
        # the card value is kept, with a warning
        th_d = dict(MZ=self.MZ, MW=self.MW, SIN2TW=0.22348)
        assert coupl.sin2theta_weak(th_d) == 0.22348
        assert "inconsistent" in caplog.text
