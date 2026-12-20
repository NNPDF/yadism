# Small-x (NLL) resummation in yadism via HELLx

This directory contains the glue between yadism and **HELLx**, the x-space
incarnation of the [HELL](https://www.roma1.infn.it/~bonvini/hell/) library,
which provides the small-x resummed contributions to the DIS coefficient
functions (arXiv:1607.02153, arXiv:1708.07510). HELLx is C++ and is **not
shipped with yadism**: the user compiles the thin C shim in this directory
against their own HELLx installation once, and yadism loads the resulting
shared library at runtime.

## Building the shim

Download HELLx (code and data tables, version 3.0) from the HELL web page, then

```sh
HELLX_DIR=/path/to/HELLx bash extras/hell/build_shim.sh
```

`HELLX_DIR` must contain the HELLx source tree (`include/hell-x.hh`,
`src/*.cc`), which is compiled here with `-fPIC`. The result is
`extras/hell/libhellx_shim.so`; the data tables are expected in
`$HELLX_DIR/data` (the path is passed at runtime, see below).

## Usage

The interface has two independent switches:

1. **the physics switch** is the theory-card field `smallx_res` (`0` = off,
   `1` = NLL resummation). It defaults to `0`, so existing runcards are
   unaffected;
2. **the library wiring** (paths) is process configuration done through
   `yadism.hell.configure`.

```python
import yadism
import yadism.hell

yadism.hell.configure(
    shim="/path/to/yadism/extras/hell/libhellx_shim.so",
    data="/path/to/HELLx/data",
)

theory["smallx_res"] = 1
out = yadism.run_yadism(theory, observables)
```

Alternatively, set the environment variables `YADISM_HELL_SHIM` and
`YADISM_HELL_DATA`: the bridge is then configured when `yadism.hell` is
imported.

`yadism.hell.configure(..., llp=True)` (or `YADISM_HELL_LLP=1`) selects the
variant of the resummation based on the LL' anomalous dimension (tables in
`data/NLL-LLp`, the approach of arXiv:1708.07510); the difference with respect
to the default is the usual estimate of the uncertainty of the resummation.

`smallx_res` accepts 0 and 1 only (also as strings, as eko does); anything
else is an error, and `"0"` is off.

The resummation is matched to the order of the coefficient functions
(`PTODIS`): NLO+NLL, NNLO+NLL and (massless only) N3LO+NLL. The asymptotic
(FFN0) terms are matched to the lower of `PTODIS` and `PTO`.

Since the resummed contribution is not polynomial in the strong coupling,
yadism computes `alpha_s(Q^2)` from the theory card (keys `alphas`, `Qref`,
`nfref`, `ModEv`, masses and thresholds, as used by eko) and stores the
resummed contribution, coupling included, together with the `O(alpha_s^0)`
terms. **The output is then only valid for the `alpha_s` of the theory card**:
applying a PDF with another coupling (by more than 0.2% at any scale of the
output) raises an error, and so does a card with a different number of active
flavours at any `Q^2` (entry `nf` of `smallx`; the coupling alone does not
identify the scheme next to a threshold). This protects yadism's own `apply_pdf*` methods only:
a PineAPPL grid can still be convolved with any coupling.

The variant of the resummation is a setting of the library, not of the theory
card: yadism stores it, with the version of HELLx, in the output (entry
`smallx`) and in the metadata of the exported PineAPPL grid (key
`yadism_smallx`), e.g. `{"resummation": "NLL", "variant": "LLp",
"hellx_version": "HELLx_3_0"}`.

## The C shim (`hellx_shim.cc`)

| symbol | role |
|---|---|
| `hellx_shim_load(datapath, llp)` | stores the table directory and selects the default (`llp = 0`) or the LL' (`llp = 1`) variant; on success drops any table loaded before; fails, leaving the previous configuration untouched, unless for at least one `nf` the info file is valid, HELLx reads the same `alpha_s` grid from it, and the massless tables of four consecutive nodes (what an interpolation needs) are usable |
| `hellx_shim_version()` | version of the HELLx code the shim has been compiled against |
| `hellx_shim_xmin(nf, &xmin)` | smallest `x` of the tables for `nf` flavours |
| `hellx_shim_last_error()` | description of the last failure of `load` or of a check (e.g. the name of the missing table) |
| `hellx_shim_alphas_range(nf, &min, &max)` | `alpha_s` range tabulated for `nf` flavours |
| `hellx_shim_mass_range(nf, &min, &max)` | heavy-quark masses (GeV) covered by the massive tables for `nf` flavours |
| `hellx_shim_check_mass(nf, alphas, m/Q)` | `0` if the heavy-quark mass is covered by the massive tables |
| `hellx_shim_check(id, nf, fo, alphas)` | `0` if the point can be evaluated, else an error code |
| `hellx_shim_eval(id, nf, fo, alphas, x, m/Q)` | resummed contribution minus its expansion up to the fixed order `fo` (1 = NLO, 2 = NNLO, 3 = N3LO); NaN on invalid input |

`id` selects the function (see `yadism/hell.py`): massless `C2g`, `CLg`; the
matching function `Khg`; massive NC `MC2g`, `MCLg` and their extra axial parts;
massive CC `MC2CCg`, `MCLCCg`, `MC3CCg`. Only the gluon channel is exposed, the
quark (pure-singlet) one being `CF/CA` times the gluon.

HELLx terminates the process on invalid input (unsupported order, `alpha_s`
outside the tables, `nf` outside [3,6], missing info files or tables, tables
of another version), in some cases **with exit status 0**, so that a batch
job would look successful. The shim checks all of this beforehand, so that
yadism raises a python exception instead:

- the `alpha_s` grid in the info file has to consist of at least four
  increasing values (HELLx trusts it blindly);
- HELLx reads its tables lazily, the four `alpha_s` nodes around the requested
  value at a time: before any evaluation the shim verifies that exactly those
  files exist, for the selected variant (`NLL` or `NLL-LLp`), number of
  flavours and kind of function (`xtableC` for the massless ones, also
  `xtableCm` for the massive ones and the matching function), start with the
  version of the code and are complete: the whole table is parsed, and it has
  to contain the expected number of finite values (and increasing mass
  ratios) and nothing else. HELLx itself does not check the extraction of
  the values, so that a truncated table would give finite, wrong results.
  Successful checks are cached;
- the data directory is made absolute when configuring, since HELLx would
  resolve a relative path when it opens a table, possibly after a change of
  the working directory.

One `HELLxnf` object is cached per `nf`; the state is process-global and not
thread safe.

The tests of the compiled shim (`tests/yadism/test_hell_shim.py`) run only if
`YADISM_HELL_SHIM` and `YADISM_HELL_DATA` are set; each scenario runs in a
subprocess which has to survive and catch a python exception.

The tables start at `x = 1e-9` (HELLx 3.0). Below, HELLx does not extrapolate:
the tabulated part of the result is frozen at its value there (`x * deltaC` is
constant), silently since the shim runs HELLx in quiet mode. yadism logs a
warning, once per `nf`, when a convolution reaches below this point.

The massive tables of HELLx are computed for a discrete set of physical charm
and bottom masses (1.2-1.8 GeV and 4.1-4.95 GeV in HELLx 3.0), and HELLx
silently extrapolates outside. Moreover HELLx identifies the hard scale with
its own internal `Q(alpha_s)`, so the mass it looks up is `m/Q * Q(alpha_s)`.
The shim accepts a heavy quark if this mass lies within the tabulated range, up
to a tolerance of 20%, and refuses it otherwise (e.g. top). If the massive
tables are missing or incomplete the mass can not be checked: this is an error
and not "covered", since the asymptotic `FL`, which only needs the massless
tables, would otherwise receive a contribution from that quark.

## Conventions

- **Coupling**: HELLx takes the physical `alpha_s(Q)`, in the scheme with `nf`
  active flavours, and is all-order in it.
- **Normalisation**: the massless functions contain a factor `nf`, exactly as
  yadism's fixed-order light gluon and pure-singlet coefficient functions, so
  the resummed kernels inherit the parton weights of the fixed-order ones.
- **Scales**: `mu_F = mu_R = Q` only.
- **Scheme**: Q0MSbar, which coincides with MSbar up to NNLO.

## Status and known limitations

- Implemented: massless `F2` and `FL` (NC and CC), including the single-flavour
  ("heavylight") contributions; massive NC `F2` and `FL` (FFNS), with the extra
  axial contribution for Z exchange, and their massless limit (FFN0), which
  contains the resummed matching function `Khg`. These are the building blocks
  of FONLL.
  Massive CC `F2`, `FL` and `F3` (FFNS) and their massless limit (FFN0, with
  half of `Khg`), written in the rescaled variable `x (1 + m^2/Q^2)` of the
  fixed-order ones.
- Massive NC coefficient functions and `Khg` can be matched to NLO and NNLO
  only. Massive CC ones are always matched to NLO, since yadism's fixed-order
  massive CC coefficient functions stop there.
- For `m/Q < 0.002` HELLx 3.0 replaces the massive functions by their massless
  limit, but for CC it does so with the full `Khg` in `F2` (instead of half of
  it) and with zero in `F3` (instead of minus half of it). yadism builds the
  massless limit of the CC functions itself in that region.
- No resummed contribution is added for top, which the massive tables do not
  cover: a warning is logged. For charm and bottom a mass which is not covered
  is an error, since the contribution would otherwise be dropped silently, and
  possibly for some kinematic points only. This can happen for masses far from
  the tabulated ones, but also for a strong coupling far from the one HELLx
  assumes, through the internal `Q(alpha_s)`: e.g. with `alpha_s(MZ) = 0.1137`
  and `mb = 4.92 GeV` bottom leaves the tables between `Q^2 = 25` and
  `100 GeV^2` for `nf = 4`. The coverage is only asked for contributions
  which do not vanish: not if the boson does not couple to the heavy quark
  and, for the massive functions (not for their massless limit), not below
  the production threshold.
- The extra axial contribution to the massive NC `FL` (Z exchange) is used as
  HELLx provides it, but it is uncertain: the `O(alpha_s^2)` term of its
  expansion does not reproduce the exact fixed-order coefficient at small `x`
  (ratio to LeProHQ at `x = 1e-7`, `Q^2 = 8 GeV^2`: 1.200 for the axial-axial
  coupling, against 0.999 for the vector-vector one), which is traced to a
  coefficient in the HELLx code. This is a comparison of coefficients: it
  does not quantify the effect on the observable.
- In a ZM-VFNS yadism activates a flavour at its threshold whatever `MaxNfPdf`
  and `MaxNfAs` say, while pineko honours them when joining the orders. Since
  the resummed term contains coupling and HELL coefficient for the number of
  flavours yadism uses, a resummed ZM-VFNS run with points above such a cap
  is refused: move the threshold (e.g. `ktThr`) above the kinematics or raise
  the caps. FONLL is not concerned (explicit `NfFF`). The same conditions
  (resummation switched on, flavours within the caps) are asked of a theory
  card applied to a resummed output with `apply_pdf_theory`, there also at
  the varied scale `XIR^2 Q^2`, and of the card of an exported grid. At fixed
  order the mismatch with pineko above a cap is still there.
- With target-mass corrections (`TMC` 1 or 3) yadism needs the structure
  functions at interpolation nodes below the physical point. If a massive
  heavy-quark channel is closed at the physical point but open at a node, and
  the mass is not covered there, the run stops although the term vanishes
  (e.g. bottom in the `nf = 4` massive piece at `x = 0.12`, `Q^2 = 10 GeV^2`
  with `alpha_s(MZ) = 0.113`). It needs charm or bottom outside the tables, so
  not with `alpha_s(MZ) = 0.118`.
- FONLL-B (NLO evolution, NNLO massive): the double-counting term uses
  `Delta_1 (C(0) + Khg)` as in Sec. 2.2.3 of arXiv:1708.07510, on top of the
  fixed-order asymptotic term, which keeps the mass logarithms at
  `O(alpha_s^2)`. The `O(alpha_s^2)` part of `Delta_1 Khg` contains the
  small-x limit of the same logarithms (`-8 L^2 + 80/3 L` in units of
  `z C_2g / e_h^2 / a_s^2`), so they are subtracted twice. Open point for the
  HELL authors; FONLL-C is not affected.
- Not yet implemented: intrinsic heavy-quark contributions.
- Scale variations are not applied to the resummed contribution.
- `alpha_s` ranges of HELLx 3.0: `nf = 3, 4`: [0.05, 0.35]; `nf = 5`:
  [0.006, 0.29]; `nf = 6`: [0.035, 0.15]. Points outside raise.
- N3LO+NLL is in a mixed MSbar/Q0MSbar scheme (yadism logs a warning).
