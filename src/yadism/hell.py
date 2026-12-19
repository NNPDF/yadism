r"""Bridge to the |HELL| library for small-x (|NLL|) resummation.

This module connects yadism to HELLx, the x-space incarnation of the library
`HELL <https://www.roma1.infn.it/~bonvini/hell/>`_, which provides the
resummed contributions to the |DIS| coefficient functions
:cite:`Bonvini:2016wki,Bonvini:2017ogt`, i.e. the all-order resummed result
*minus* its expansion up to the fixed order it is matched to.

HELLx is C++ and lives *outside* yadism: the user compiles the thin C shim in
``extras/hell/`` against their HELLx installation once
(``HELLX_DIR=... bash extras/hell/build_shim.sh``) and wires it up::

    import yadism
    import yadism.hell

    yadism.hell.configure(
        shim="/path/to/yadism/extras/hell/libhellx_shim.so",
        data="/path/to/HELLx/data",
    )
    theory["smallx_res"] = 1  # the physics switch lives in the theory card
    out = yadism.run_yadism(theory, observables)

Alternatively, if the environment variables ``YADISM_HELL_SHIM`` and
``YADISM_HELL_DATA`` are set, the bridge is configured at import time
(``YADISM_HELL_LLP=1`` selects the :math:`LL'` variant).

The *physics* switch is the theory-card field ``smallx_res`` (0 = off, 1 =
|NLL|); :func:`configure` only wires up the library (paths are process
configuration, not physics).

Conventions of the functions returned by :func:`evaluate`:

* they are functions of the *physical* :math:`\alpha_s(Q)` (not
  :math:`a_s = \alpha_s/4\pi`) in the scheme with ``nf`` active flavors, and
  they are all-order in it: no power of the coupling has to be supplied;
* only the gluon channel is exposed: the quark (pure singlet) channel is
  obtained by multiplying with :data:`CF_OVER_CA`;
* the massless coefficient functions contain a factor ``nf``, as the fixed
  order light coefficient functions do; the massive ones refer to a single
  heavy flavor;
* they are computed at :math:`\mu_F = \mu_R = Q`.
"""

import ctypes
import logging
import math
import os

from eko import constants

logger = logging.getLogger(__name__)

CF_OVER_CA = constants.CF / constants.CA
"""Color-charge relation between the quark and the gluon channel."""

# identifiers of the available functions (keep in sync with hellx_shim.cc)
C2G = 0
"""Massless :math:`F_2` gluon coefficient function."""
CLG = 1
"""Massless :math:`F_L` gluon coefficient function."""
KHG = 2
"""Heavy-quark matching function :math:`K_{hg}`."""
MC2G = 3
"""Massive |NC| :math:`F_2` gluon coefficient function."""
MCLG = 4
"""Massive |NC| :math:`F_L` gluon coefficient function."""
MC2AXG = 5
"""Extra axial contribution to the massive |NC| :math:`F_2` gluon coefficient function."""
MCLAXG = 6
"""Extra axial contribution to the massive |NC| :math:`F_L` gluon coefficient function."""
MC2CCG = 7
"""Massive |CC| :math:`F_2` gluon coefficient function."""
MCLCCG = 8
"""Massive |CC| :math:`F_L` gluon coefficient function."""
MC3CCG = 9
"""Massive |CC| :math:`F_3` gluon coefficient function."""

_CHECK_MESSAGES = {
    1: "the HELLx tables for nf={nf} are not available",
    2: "alpha_s={alphas} is outside the range tabulated by HELLx for nf={nf}",
    3: "HELLx can not match function {fid} to the fixed order {fo} (1=NLO, 2=NNLO, 3=N3LO)",
    4: "unknown HELLx function {fid}",
    5: "the heavy quark mass (m/Q={m_Q}) is not covered by the HELLx tables for nf={nf}",
    6: "a HELLx table needed for nf={nf} at alpha_s={alphas} is missing or incompatible",
}

_DSO = None
_ACTIVE = False
_LLP = False
_VERSION = None
_GENERATION = 0
_XMIN = {}
_warned_xmin = set()


def is_active():
    """Return whether the |HELL| bridge has been wired up.

    Returns
    -------
    bool
        True after a successful :func:`configure`.
    """
    return _ACTIVE


def _load_shim(shim):
    """Load the shim library and declare its interface."""
    dso = ctypes.CDLL(str(shim))
    dso.hellx_shim_load.argtypes = [ctypes.c_char_p, ctypes.c_int]
    dso.hellx_shim_load.restype = ctypes.c_int
    dso.hellx_shim_alphas_range.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    dso.hellx_shim_alphas_range.restype = ctypes.c_int
    dso.hellx_shim_check.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
    ]
    dso.hellx_shim_check.restype = ctypes.c_int
    dso.hellx_shim_mass_range.argtypes = dso.hellx_shim_alphas_range.argtypes
    dso.hellx_shim_mass_range.restype = ctypes.c_int
    dso.hellx_shim_check_mass.argtypes = [
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
    ]
    dso.hellx_shim_check_mass.restype = ctypes.c_int
    dso.hellx_shim_eval.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
    ]
    dso.hellx_shim_eval.restype = ctypes.c_double
    dso.hellx_shim_last_error.argtypes = []
    dso.hellx_shim_last_error.restype = ctypes.c_char_p
    dso.hellx_shim_version.argtypes = []
    dso.hellx_shim_version.restype = ctypes.c_char_p
    dso.hellx_shim_xmin.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_double)]
    dso.hellx_shim_xmin.restype = ctypes.c_int
    return dso


def _last_error(dso):
    """Return the description of the last failure reported by the shim."""
    msg = dso.hellx_shim_last_error()
    return msg.decode(errors="replace") if msg else ""


def configure(shim, data, llp=False):
    r"""Wire up the HELLx shim.

    Parameters
    ----------
    shim : str or os.PathLike
        path to ``libhellx_shim.so`` (see ``extras/hell/build_shim.sh``)
    data : str or os.PathLike
        path to the HELLx data tables (the ``data/`` directory of the HELLx
        installation)
    llp : bool
        use the variant of the resummation based on the :math:`LL'` anomalous
        dimension (the approach of :cite:`Bonvini:2017ogt`) instead of the
        HELLx default; the difference between the two is used to estimate the
        uncertainty of the resummation

    Raises
    ------
    RuntimeError
        if no usable set of tables is found: a previous successful
        configuration, if any, is then left untouched (and still active)
    """
    global _DSO, _ACTIVE, _LLP, _VERSION, _GENERATION  # pylint: disable=global-statement
    dso = _load_shim(shim)
    # HELLx opens its tables lazily: a relative path would be resolved against
    # the working directory at that time
    data = os.path.abspath(os.fspath(data))
    if dso.hellx_shim_load(os.fspath(data).encode(), int(bool(llp))) != 0:
        variant = " (LL' variant)" if llp else ""
        raise RuntimeError(
            f"hell: no usable HELLx NLL tables{variant} found in '{data}':"
            f" {_last_error(dso)}"
        )
    _DSO = dso
    _ACTIVE = True
    _LLP = bool(llp)
    _GENERATION += 1
    version = dso.hellx_shim_version()
    _VERSION = version.decode(errors="replace") if version else None
    _XMIN.clear()
    _warned_xmin.clear()
    logger.info(
        "hell: small-x NLL resummation wired up (data=%s%s)",
        data,
        ", LL' variant" if llp else "",
    )


def parse_switch(value):
    """Normalize the theory card entry ``smallx_res``.

    The supported values are 0 (no resummation) and 1 (|NLL|). As eko does,
    also their string representation is accepted, and ``None`` is 0: a plain
    truth test would instead read ``"0"`` as active.

    Parameters
    ----------
    value : any
        entry of the theory card

    Returns
    -------
    int
        0 or 1

    Raises
    ------
    ValueError
        if the value is not one of the supported ones
    """
    if value is None:
        return 0
    parsed = None
    if isinstance(value, (bool, int)):
        parsed = int(value)
    elif isinstance(value, float) and value.is_integer():
        parsed = int(value)
    elif isinstance(value, str):
        try:
            parsed = int(value.strip())
        except ValueError:
            parsed = None
    if parsed not in (0, 1):
        raise ValueError(
            f"smallx_res = {value!r} is not supported: use 0 (no small-x"
            " resummation) or 1 (NLL)"
        )
    return parsed


def info():
    """Describe the resummation provided by the configured library.

    The variant of the resummation is a setting of the library and not of the
    theory card: this is what is stored in the output to keep track of it.

    Returns
    -------
    dict
        logarithmic accuracy (``resummation``), variant of the resummed
        anomalous dimension (``variant``: ``"default"`` or ``"LLp"``) and
        version of the HELLx code (``hellx_version``)
    """
    return {
        "resummation": "NLL",
        "variant": "LLp" if _LLP else "default",
        "hellx_version": _VERSION,
    }


def generation():
    """Return a counter of the successful configurations of the library.

    The library is a process-global: a calculation which has been set up
    with one configuration (e.g. variant of the resummation) must not be
    evaluated with another one. The counter changes at every successful
    :func:`configure` and is left untouched by a failed one.

    Returns
    -------
    int
        number of successful configurations so far
    """
    return _GENERATION


def x_min(nf):
    r"""Return the smallest :math:`x` tabulated by HELLx.

    Below it HELLx does not extrapolate: the tabulated part of the result is
    frozen at its value at this point.

    Parameters
    ----------
    nf : int
        number of active flavors

    Returns
    -------
    float
        smallest tabulated :math:`x`
    """
    if nf not in _XMIN:
        lo = ctypes.c_double()
        if _dso().hellx_shim_xmin(int(nf), ctypes.byref(lo)) != 0:
            raise ValueError(f"hell: the HELLx tables for nf={nf} are not available")
        _XMIN[nf] = lo.value
    return _XMIN[nf]


def _dso():
    if not _ACTIVE:
        raise RuntimeError(
            "hell: small-x resummation requires yadism.hell.configure(shim=..., data=...)"
        )
    return _DSO


def alphas_range(nf):
    r"""Return the range of :math:`\alpha_s` tabulated by HELLx.

    Parameters
    ----------
    nf : int
        number of active flavors

    Returns
    -------
    tuple(float, float)
        minimum and maximum value of :math:`\alpha_s`
    """
    lo = ctypes.c_double()
    hi = ctypes.c_double()
    if _dso().hellx_shim_alphas_range(int(nf), ctypes.byref(lo), ctypes.byref(hi)) != 0:
        raise ValueError(f"hell: the HELLx tables for nf={nf} are not available")
    return lo.value, hi.value


def has_alphas(nf, alphas):
    r"""Check whether :math:`\alpha_s` is inside the range tabulated by HELLx.

    Parameters
    ----------
    nf : int
        number of active flavors
    alphas : float
        :math:`\alpha_s(Q)`

    Returns
    -------
    bool
        is the coupling inside the tabulated range?
    """
    lo, hi = alphas_range(nf)
    return lo <= alphas <= hi


def mass_range(nf):
    r"""Return the range of heavy quark masses tabulated by HELLx.

    Parameters
    ----------
    nf : int
        number of active flavors

    Returns
    -------
    tuple(float, float)
        minimum and maximum heavy quark mass in GeV
    """
    lo = ctypes.c_double()
    hi = ctypes.c_double()
    if _dso().hellx_shim_mass_range(int(nf), ctypes.byref(lo), ctypes.byref(hi)) != 0:
        raise ValueError(f"hell: no massive HELLx tables are available for nf={nf}")
    return lo.value, hi.value


def has_mass(nf, alphas, m_Q):
    r"""Check whether HELLx covers a heavy quark mass.

    The massive tables of HELLx are computed for a set of physical charm and
    bottom masses only, e.g. the top quark is not available.

    Parameters
    ----------
    nf : int
        number of active flavors
    alphas : float
        :math:`\alpha_s(Q)`
    m_Q : float
        ratio :math:`m/Q` of the heavy quark mass to the hard scale

    Returns
    -------
    bool
        is the heavy quark available?

    Raises
    ------
    ValueError
        if the massive tables are missing or incomplete, so that the mass
        can not be checked
    """
    code = _dso().hellx_shim_check_mass(int(nf), float(alphas), float(m_Q))
    if code == 5:
        return False
    # 0: covered; 2: covered, but alpha_s is outside the tables, which is
    # reported when the function is requested
    if code in (0, 2):
        return True
    # No massive tables, or one of them missing or incomplete: the mass can
    # not be checked. This must not be taken as "covered": the functions
    # which only need the massless tables would then be evaluated.
    msg = (
        f"no massive HELLx tables are available for nf={nf}"
        if code == 1
        else _CHECK_MESSAGES.get(code, f"error {code}").format(
            fid="", nf=nf, fo="", alphas=alphas, m_Q=m_Q
        )
    )
    detail = _last_error(_DSO)
    raise ValueError(f"hell: {msg}" + (f" ({detail})" if detail else ""))


def check(fid, nf, fo, alphas, m_Q=None):
    r"""Check that HELLx can provide the requested function.

    HELLx terminates the process on invalid input or missing tables (in the
    latter case even with a vanishing exit status), so everything is checked
    here beforehand, including the presence and the version of the table
    files it is going to read.

    Parameters
    ----------
    fid : int
        function identifier, e.g. :data:`C2G`
    nf : int
        number of active flavors
    fo : int
        fixed order the resummation is matched to (1 = |NLO|, 2 = |NNLO|,
        3 = |N3LO|)
    alphas : float
        :math:`\alpha_s(Q)`
    m_Q : float or None
        ratio :math:`m/Q` of the heavy quark mass to the hard scale, to be
        given for the massive functions

    Raises
    ------
    ValueError
        if the configuration is not supported
    """
    code = _dso().hellx_shim_check(int(fid), int(nf), int(fo), float(alphas))
    if code == 0 and m_Q is not None:
        code = _DSO.hellx_shim_check_mass(int(nf), float(alphas), float(m_Q))
    if code != 0:
        msg = _CHECK_MESSAGES[code].format(
            fid=fid, nf=nf, fo=fo, alphas=alphas, m_Q=m_Q
        )
        if code in (1, 6):
            detail = _last_error(_DSO)
            if detail:
                msg += f" ({detail})"
        raise ValueError("hell: " + msg)


def evaluate(fid, nf, fo, alphas, x, m_Q=0.0):
    r"""Evaluate a resummed contribution.

    Parameters
    ----------
    fid : int
        function identifier, e.g. :data:`C2G`
    nf : int
        number of active flavors
    fo : int
        fixed order the resummation is matched to (1 = |NLO|, 2 = |NNLO|,
        3 = |N3LO|)
    alphas : float
        :math:`\alpha_s(Q)`
    x : float
        partonic momentum fraction
    m_Q : float
        ratio :math:`m/Q` of the heavy quark mass to the hard scale (ignored
        for massless functions)

    Returns
    -------
    float
        resummed result minus its expansion up to the order ``fo``

    Notes
    -----
    Below the smallest tabulated :math:`x` (see :func:`x_min`) HELLx freezes
    the tabulated part of the result: a warning is logged, once per number of
    flavors.
    """
    res = _DSO.hellx_shim_eval(fid, nf, fo, alphas, x, m_Q)
    if nf not in _warned_xmin and not math.isnan(res) and x < x_min(nf):
        _warned_xmin.add(nf)
        logger.warning(
            "hell: x=%g is below the smallest x=%g tabulated by HELLx for nf=%d:"
            " the resummed contribution is frozen there and not extrapolated",
            x,
            x_min(nf),
            nf,
        )
    if math.isnan(res):
        # give a meaningful error (and never propagate NaNs silently)
        check(fid, nf, fo, alphas, None if fid in (C2G, CLG) else m_Q)
        raise ValueError(f"hell: can not evaluate function {fid} at x={x}")
    return res


# automatic wiring at import
_env_shim = os.environ.get("YADISM_HELL_SHIM")
_env_data = os.environ.get("YADISM_HELL_DATA")
if _env_shim and _env_data:  # pragma: no cover - environment dependent
    configure(
        _env_shim,
        _env_data,
        llp=os.environ.get("YADISM_HELL_LLP", "0") not in ("", "0"),
    )
