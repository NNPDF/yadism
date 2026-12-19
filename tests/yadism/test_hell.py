import math

import pytest

from yadism import hell


class FakeDSO:
    """Mimic the shim: alpha_s in [0.1, 0.3], nf in [3, 6], massive up to NNLO."""

    missing = None
    """alpha_s above which a table is pretended to be missing."""

    @staticmethod
    def hellx_shim_load(path, llp):
        FakeDSO.llp = llp
        # the path is made absolute
        return 0 if path.endswith(b"good") else 1

    @staticmethod
    def hellx_shim_last_error():
        return b"can not read the table fake.table"

    @staticmethod
    def hellx_shim_version():
        return b"HELLx_fake"

    @staticmethod
    def hellx_shim_xmin(nf, lo):
        if not 3 <= nf <= 6:
            return 1
        lo._obj.value = 1e-3
        return 0

    @staticmethod
    def hellx_shim_alphas_range(nf, lo, hi):
        if not 3 <= nf <= 6:
            return 1
        lo._obj.value = 0.1
        hi._obj.value = 0.3
        return 0

    @staticmethod
    def hellx_shim_check(fid, nf, fo, alphas):
        if not 0 <= fid <= 9:
            return 4
        if not 3 <= nf <= 6:
            return 1
        if not 0.1 <= alphas <= 0.3:
            return 2
        if fo < 1 or fo > (3 if fid < 2 else 2):
            return 3
        if FakeDSO.missing is not None and alphas > FakeDSO.missing:
            return 6
        return 0

    @staticmethod
    def hellx_shim_mass_range(nf, lo, hi):
        if not 3 <= nf <= 5:
            return 1
        lo._obj.value = 1.2
        hi._obj.value = 5.0
        return 0

    @staticmethod
    def hellx_shim_check_mass(nf, alphas, m_Q):
        """Pretend Q = 10 GeV."""
        if not 3 <= nf <= 5:
            return 1
        if not 1.2 <= m_Q * 10.0 <= 5.0:
            return 5
        if not 0.1 <= alphas <= 0.3:
            return 2
        return 0

    def hellx_shim_eval(self, fid, nf, fo, alphas, x, m_Q):
        if self.hellx_shim_check(fid, nf, fo, alphas) != 0 or not 0 < x <= 1:
            return math.nan
        if fid >= 2 and self.hellx_shim_check_mass(nf, alphas, m_Q) != 0:
            return math.nan
        return alphas * nf / x


@pytest.fixture
def fake_hell(monkeypatch):
    monkeypatch.setattr(hell, "_DSO", FakeDSO())
    monkeypatch.setattr(hell, "_ACTIVE", True)


def test_inactive(monkeypatch):
    monkeypatch.setattr(hell, "_DSO", None)
    monkeypatch.setattr(hell, "_ACTIVE", False)
    assert not hell.is_active()
    with pytest.raises(RuntimeError, match="configure"):
        hell.check(hell.C2G, 4, 1, 0.2)
    with pytest.raises(RuntimeError, match="configure"):
        hell.alphas_range(4)


def test_configure(monkeypatch):
    monkeypatch.setattr(hell, "_DSO", None)
    monkeypatch.setattr(hell, "_ACTIVE", False)
    monkeypatch.setattr(hell, "_load_shim", lambda _shim: FakeDSO())
    with pytest.raises(RuntimeError, match="tables"):
        hell.configure("shim", "bad")
    with pytest.raises(RuntimeError, match="LL' variant.*fake.table"):
        hell.configure("shim", "bad", llp=True)
    assert not hell.is_active()
    hell.configure("shim", "good")
    assert hell.is_active()
    assert FakeDSO.llp == 0
    hell.configure("shim", "good", llp=True)
    assert FakeDSO.llp == 1
    with pytest.raises(OSError):
        monkeypatch.undo()
        hell._load_shim("/non/existing/libhellx_shim.so")


def test_check(fake_hell):
    hell.check(hell.C2G, 4, 3, 0.2)
    hell.check(hell.MC2G, 4, 2, 0.2)
    with pytest.raises(ValueError, match="nf=7"):
        hell.check(hell.C2G, 7, 1, 0.2)
    with pytest.raises(ValueError, match="alpha_s=0.5"):
        hell.check(hell.C2G, 4, 1, 0.5)
    with pytest.raises(ValueError, match="fixed order 0"):
        hell.check(hell.C2G, 4, 0, 0.2)
    with pytest.raises(ValueError, match="fixed order 3"):
        hell.check(hell.MC2G, 4, 3, 0.2)
    with pytest.raises(ValueError, match="unknown"):
        hell.check(42, 4, 1, 0.2)


def test_missing_table(fake_hell, monkeypatch):
    """A missing table is an exception, with the name of the file."""
    monkeypatch.setattr(FakeDSO, "missing", 0.25)
    hell.check(hell.C2G, 4, 2, 0.2)
    with pytest.raises(ValueError, match="missing or incompatible.*fake.table"):
        hell.check(hell.C2G, 4, 2, 0.28)
    with pytest.raises(ValueError, match="missing or incompatible.*fake.table"):
        hell.evaluate(hell.C2G, 4, 2, 0.28, 0.5)


def test_alphas_range(fake_hell):
    assert hell.alphas_range(4) == (0.1, 0.3)
    with pytest.raises(ValueError, match="nf=2"):
        hell.alphas_range(2)


def test_evaluate(fake_hell):
    assert hell.evaluate(hell.CLG, 4, 2, 0.2, 0.5) == pytest.approx(0.2 * 4 / 0.5)
    # never return NaN
    with pytest.raises(ValueError, match="alpha_s=0.5"):
        hell.evaluate(hell.CLG, 4, 2, 0.5, 0.5)
    with pytest.raises(ValueError, match="x=2"):
        hell.evaluate(hell.CLG, 4, 2, 0.2, 2.0)


def test_mass(fake_hell):
    assert hell.mass_range(4) == (1.2, 5.0)
    with pytest.raises(ValueError, match="nf=6"):
        hell.mass_range(6)
    # charm and bottom are there, top is not
    assert hell.has_mass(4, 0.2, 0.15)
    assert hell.has_mass(4, 0.2, 0.45)
    assert not hell.has_mass(4, 0.2, 17.3)
    # also outside the alpha_s range
    assert not hell.has_mass(4, 0.5, 17.3)
    # a covered mass outside the alpha_s range: reported by check
    assert hell.has_mass(4, 0.5, 0.15)
    with pytest.raises(ValueError, match="alpha_s=0.5"):
        hell.check(hell.MC2G, 4, 2, 0.5, 0.15)
    # no massive tables: the mass can not be checked, which is not "covered"
    with pytest.raises(ValueError, match="no massive HELLx tables.*nf=6.*fake.table"):
        hell.has_mass(6, 0.2, 0.15)
    assert hell.has_alphas(4, 0.2)
    assert not hell.has_alphas(4, 0.5)
    hell.check(hell.MC2G, 4, 2, 0.2, 0.15)
    with pytest.raises(ValueError, match="m/Q=17.3"):
        hell.check(hell.MC2G, 4, 2, 0.2, 17.3)
    # the fixed order is checked first
    with pytest.raises(ValueError, match="fixed order 3"):
        hell.check(hell.KHG, 4, 3, 0.2, 17.3)
    # no massive tables
    with pytest.raises(ValueError, match="nf=6"):
        hell.check(hell.MC2G, 6, 2, 0.2, 0.15)
    assert hell.evaluate(hell.MCLG, 4, 2, 0.2, 0.5, 0.15) == pytest.approx(1.6)
    with pytest.raises(ValueError, match="m/Q=17.3"):
        hell.evaluate(hell.MCLG, 4, 2, 0.2, 0.5, 17.3)
    # massless functions do not care about the mass
    assert hell.evaluate(hell.CLG, 4, 2, 0.2, 0.5, 17.3) == pytest.approx(1.6)


def test_info_and_reconfigure(monkeypatch):
    """A failed configuration leaves the previous one untouched."""
    for name, value in (("_DSO", None), ("_ACTIVE", False), ("_LLP", False), ("_VERSION", None)):
        monkeypatch.setattr(hell, name, value)
    monkeypatch.setattr(hell, "_load_shim", lambda _shim: FakeDSO())
    assert hell.info() == dict(resummation="NLL", variant="default", hellx_version=None)
    generation = hell.generation()
    hell.configure("shim", "good", llp=True)
    assert hell.generation() == generation + 1
    dso = hell._DSO
    assert hell.info() == dict(
        resummation="NLL", variant="LLp", hellx_version="HELLx_fake"
    )
    with pytest.raises(RuntimeError, match="tables"):
        hell.configure("shim", "bad")
    assert hell.is_active()
    assert hell._DSO is dso
    assert hell.info()["variant"] == "LLp"
    # a failed configuration does not count
    assert hell.generation() == generation + 1
    hell.configure("shim", "good")
    assert hell.generation() == generation + 2
    assert hell.info()["variant"] == "default"


def test_x_min(fake_hell, monkeypatch, caplog):
    monkeypatch.setattr(hell, "_XMIN", {})
    monkeypatch.setattr(hell, "_warned_xmin", set())
    assert hell.x_min(4) == 1e-3
    with pytest.raises(ValueError, match="nf=7"):
        hell.x_min(7)
    with caplog.at_level("WARNING", logger="yadism.hell"):
        hell.evaluate(hell.CLG, 4, 2, 0.2, 0.5)
        assert "smallest x" not in caplog.text
        hell.evaluate(hell.CLG, 4, 2, 0.2, 1e-4)
        assert caplog.text.count("smallest x") == 1
        assert "nf=4" in caplog.text
        # only once per number of flavors
        hell.evaluate(hell.CLG, 4, 2, 0.2, 1e-5)
        assert caplog.text.count("smallest x") == 1
        hell.evaluate(hell.CLG, 5, 2, 0.2, 1e-5)
        assert caplog.text.count("smallest x") == 2


def test_parse_switch():
    for value in (None, 0, False, 0.0, "0", " 0 "):
        assert hell.parse_switch(value) == 0
    for value in (1, True, 1.0, "1"):
        assert hell.parse_switch(value) == 1
    for value in (2, -1, 0.5, "2", "yes", "", [1], "NLL"):
        with pytest.raises(ValueError, match="smallx_res"):
            hell.parse_switch(value)
