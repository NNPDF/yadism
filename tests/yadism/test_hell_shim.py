"""Tests of the compiled HELLx shim.

They need a HELLx installation, which is not shipped with yadism: they are
skipped unless ``YADISM_HELL_SHIM`` and ``YADISM_HELL_DATA`` point to the
shim library and to the HELLx tables.

HELLx terminates the process when a table is missing, also with a vanishing
exit status: every scenario is run in a subprocess, which has to catch a
python exception and to print a marker afterwards. Checking the exit status
alone would miss the failure.
"""

import os
import pathlib
import shutil
import subprocess
import sys
import textwrap

import pytest

SHIM = os.environ.get("YADISM_HELL_SHIM")
DATA = os.environ.get("YADISM_HELL_DATA")

pytestmark = pytest.mark.skipif(
    not (SHIM and DATA and pathlib.Path(SHIM).exists() and pathlib.Path(DATA).exists()),
    reason="needs YADISM_HELL_SHIM and YADISM_HELL_DATA",
)

MARKER = "alive after the call"

SCRIPT = textwrap.dedent(
    f"""
    import sys
    from yadism import hell
    shim, data, llp, fid, alphas = sys.argv[1:]
    try:
        hell.configure(shim, data, llp=bool(int(llp)))
        m_Q = None if int(fid) in (hell.C2G, hell.CLG) else 0.5
        hell.check(int(fid), 4, 2, float(alphas), m_Q)
        print("value", hell.evaluate(int(fid), 4, 2, float(alphas), 0.01, m_Q or 0.0))
    except Exception as e:
        print("caught", type(e).__name__, e)
    print("{MARKER}")
    """
)


def run(data, llp=False, fid=0, alphas=0.2):
    env = {k: v for k, v in os.environ.items() if not k.startswith("YADISM_HELL")}
    res = subprocess.run(
        [sys.executable, "-c", SCRIPT, SHIM, str(data), str(int(llp)), str(fid), str(alphas)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    lines = res.stdout.splitlines()
    # the process survived and python kept the control
    assert res.returncode == 0, res.stderr
    assert lines and lines[-1] == MARKER, res.stdout
    return lines[-2]


def copy_tables(dst, prefix, variant="NLL"):
    (dst / variant).mkdir(exist_ok=True)
    for f in (pathlib.Path(DATA) / variant).glob(f"{prefix}_NLL_nf4_*"):
        shutil.copy(f, dst / variant)


@pytest.fixture
def data(tmp_path):
    shutil.copy(pathlib.Path(DATA) / "NLL_nf4.info", tmp_path)
    return tmp_path


def test_full_installation():
    for llp in (False, True):
        for fid in (0, 3):
            out = run(DATA, llp=llp, fid=fid)
            assert out.startswith("value"), out
    assert run(DATA).split()[1] != run(DATA, llp=True).split()[1]


def test_no_data(tmp_path):
    assert "RuntimeError" in run(tmp_path)
    assert "RuntimeError" in run(tmp_path / "missing")


def test_info_only(data):
    out = run(data)
    assert "RuntimeError" in out and "xtableC_NLL_nf4" in out


def test_bad_info(data):
    for content in ("", "0.1 0.2 0.3\n", "0.1 0.2 0.2 0.3 0.4\n", "0.1 0.2 abc 0.4 0.5\n"):
        (data / "NLL_nf4.info").write_text(content)
        out = run(data)
        assert "RuntimeError" in out and "NLL_nf4.info" in out, content


def test_missing_variant(data):
    copy_tables(data, "xtableC")
    assert run(data).startswith("value")
    out = run(data, llp=True)
    assert "RuntimeError" in out and "NLL-LLp" in out


def test_missing_massive(data):
    """The massless tables alone are not enough for the massive functions."""
    copy_tables(data, "xtableC")
    assert run(data, fid=0).startswith("value")
    out = run(data, fid=3)
    assert "caught" in out and "xtableCm_NLL_nf4" in out


def test_missing_node(data):
    """The tables are read lazily: only the nodes around alpha_s matter."""
    copy_tables(data, "xtableC")
    (data / "NLL" / "xtableC_NLL_nf4_alphas0190.table").unlink()
    out = run(data, alphas=0.2)
    assert "ValueError" in out and "alphas0190" in out
    # far from the missing node
    assert run(data, alphas=0.3).startswith("value")


def test_wrong_version(data):
    copy_tables(data, "xtableC")
    table = data / "NLL" / "xtableC_NLL_nf4_alphas0190.table"
    table.write_text(table.read_text().replace("HELLx_3_0", "HELLx_2_0", 1))
    out = run(data, alphas=0.2)
    assert "ValueError" in out and "version" in out
    table.write_text("HELLx_3_0\n")
    out = run(data, alphas=0.2)
    assert "ValueError" in out and "corrupted" in out


def test_reconfigure_and_limits(tmp_path):
    """A failed configuration keeps the previous one; x is frozen below x_min."""
    code = textwrap.dedent(
        f"""
        import sys
        from yadism import hell
        shim, data, bad = sys.argv[1:]
        hell.configure(shim, data, llp=True)
        ref = hell.evaluate(hell.C2G, 4, 2, 0.2, 0.01)
        try:
            hell.configure(shim, bad)
        except RuntimeError:
            print("caught")
        assert hell.is_active() and hell.info()["variant"] == "LLp"
        assert hell.evaluate(hell.C2G, 4, 2, 0.2, 0.01) == ref
        assert hell.info()["hellx_version"].startswith("HELLx")
        xmin = hell.x_min(4)
        assert 0 < xmin < 1e-6
        frozen = [x * hell.evaluate(hell.C2G, 4, 2, 0.2, x) for x in (xmin, xmin / 10, xmin / 100)]
        assert abs(frozen[1] / frozen[0] - 1) < 1e-6 and abs(frozen[2] / frozen[0] - 1) < 1e-6
        print("{MARKER}")
        """
    )
    env = {k: v for k, v in os.environ.items() if not k.startswith("YADISM_HELL")}
    res = subprocess.run(
        [sys.executable, "-c", code, SHIM, DATA, str(tmp_path / "missing")],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    lines = [l for l in res.stdout.splitlines() if l in ("caught", MARKER)]
    assert res.returncode == 0, res.stderr
    assert lines == ["caught", MARKER], res.stdout + res.stderr


def test_truncated_table(data):
    """HELLx does not notice a truncated table and returns wrong numbers."""
    copy_tables(data, "xtableC")
    copy_tables(data, "xtableCm")
    ref = {fid: run(data, fid=fid) for fid in (1, 3)}
    assert all(v.startswith("value") for v in ref.values())
    for prefix, fid, keep in (("xtableC", 1, 100), ("xtableCm", 3, 500)):
        table = data / "NLL" / f"{prefix}_NLL_nf4_alphas0200.table"
        content = table.read_text()
        lines = content.splitlines(keepends=True)
        # a table cut in the middle, and one with a missing last value
        for broken in ("".join(lines[:keep]), content.rstrip().rsplit(None, 1)[0] + "\n"):
            table.write_text(broken)
            out = run(data, fid=fid)
            assert "ValueError" in out and "truncated" in out, out
        # non-numeric and non-finite entries
        for bad in ("abc", "nan", "inf"):
            head, last = content.rstrip().rsplit(None, 1)
            table.write_text(f"{head} {bad}\n")
            assert "truncated" in run(data, fid=fid)
        # trailing garbage
        table.write_text(content + "1.0\n")
        assert "truncated" in run(data, fid=fid)
        table.write_text(content)
        assert run(data, fid=fid) == ref[fid]


def test_relative_path(tmp_path):
    """The tables are found also after a change of the working directory."""
    (tmp_path / "other").mkdir()
    code = textwrap.dedent(
        f"""
        import os, sys
        from yadism import hell
        shim, data = sys.argv[1:]
        hell.configure(shim, os.path.relpath(data))
        hell.check(hell.C2G, 4, 2, 0.2)
        os.chdir("other")
        print("value", hell.evaluate(hell.C2G, 4, 2, 0.2, 0.01))
        print("{MARKER}")
        """
    )
    env = {k: v for k, v in os.environ.items() if not k.startswith("YADISM_HELL")}
    res = subprocess.run(
        [sys.executable, "-c", code, os.path.abspath(SHIM), os.path.abspath(DATA)],
        capture_output=True,
        text=True,
        env=env,
        cwd=tmp_path,
        check=False,
    )
    lines = res.stdout.splitlines()
    assert res.returncode == 0, res.stderr
    assert lines and lines[-1] == MARKER, res.stdout
    assert lines[-2].startswith("value")


def test_missing_massive_is_not_covered(data):
    """Without massive tables the mass of a heavy quark can not be checked:
    it must not be taken as covered, since the asymptotic FL only needs the
    massless tables and would then get a top contribution."""
    copy_tables(data, "xtableC")
    code = textwrap.dedent(
        f"""
        import sys
        from yadism import hell
        hell.configure(sys.argv[1], sys.argv[2])
        hell.check(hell.CLG, 4, 2, 0.2)
        try:
            print("covered", hell.has_mass(4, 0.2, 5.0))
        except ValueError as e:
            print("caught", e)
        print("{MARKER}")
        """
    )
    env = {k: v for k, v in os.environ.items() if not k.startswith("YADISM_HELL")}
    res = subprocess.run(
        [sys.executable, "-c", code, SHIM, str(data)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    lines = res.stdout.splitlines()
    assert res.returncode == 0 and lines[-1] == MARKER, res.stdout + res.stderr
    assert lines[-2].startswith("caught") and "xtableCm_NLL_nf4" in lines[-2], lines[-2]


def test_window_and_xmin(tmp_path):
    """Configuring needs four consecutive nodes and the grid HELLx reads;
    the smallest x does not depend on a table which is not used."""
    src = pathlib.Path(DATA)
    tables = sorted((src / "NLL").glob("xtableC_NLL_nf4_*.table"))
    # a single table; all tables but an info file which HELLx reads short;
    # all tables but the first one
    single, short, nofirst = (tmp_path / n for n in ("single", "short", "nofirst"))
    for d, sel in ((single, tables[:1]), (short, tables), (nofirst, tables[1:])):
        (d / "NLL").mkdir(parents=True)
        shutil.copy(src / "NLL_nf4.info", d)
        for f in sel:
            shutil.copy(f, d / "NLL")
    info = short / "NLL_nf4.info"
    info.write_text(info.read_text().rstrip())
    code = textwrap.dedent(
        f"""
        import sys
        from yadism import hell
        shim, data, single, short, nofirst = sys.argv[1:]
        hell.configure(shim, data)
        ref = hell.evaluate(hell.C2G, 4, 2, 0.2, 0.01)
        hell.configure(shim, data, llp=True)
        llp = hell.evaluate(hell.C2G, 4, 2, 0.2, 0.01)
        gen = hell.generation()
        try:
            hell.configure(shim, single)
        except RuntimeError:
            print("caught")
        assert hell.generation() == gen and hell.info()["variant"] == "LLp"
        assert hell.evaluate(hell.C2G, 4, 2, 0.2, 0.01) == llp
        try:
            hell.configure(shim, short)
            assert hell.evaluate(hell.C2G, 4, 2, 0.2, 0.01) == ref
        except RuntimeError:
            assert hell.generation() == gen
            assert hell.evaluate(hell.C2G, 4, 2, 0.2, 0.01) == llp
        hell.configure(shim, nofirst)
        try:
            hell.check(hell.C2G, 4, 2, 0.05)
        except ValueError:
            print("caught")
        hell.check(hell.C2G, 4, 2, 0.2)
        assert hell.evaluate(hell.C2G, 4, 2, 0.2, 0.01) == ref
        assert 0 < hell.x_min(4) < 1e-6
        print("{MARKER}")
        """
    )
    env = {k: v for k, v in os.environ.items() if not k.startswith("YADISM_HELL")}
    res = subprocess.run(
        [sys.executable, "-c", code, SHIM, DATA, str(single), str(short), str(nofirst)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    lines = [l for l in res.stdout.splitlines() if l in ("caught", MARKER)]
    assert res.returncode == 0, res.stderr
    assert lines == ["caught", "caught", MARKER], res.stdout + res.stderr
