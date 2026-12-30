# AGENTS.md

Guidance for the coding agents working in this repository.

If a `CLAUDE.md` is ever added to this repository, it should contain `@AGENTS.md` and a
link to `.agents/skills/`, so that Claude Code keeps loading this file and the skills.

## What this is

**yadism** (Yet Another Deep-Inelastic Scattering Module) computes DIS structure functions
and the cross sections built from them, as PDF-independent coefficient function grids. It is
an NNPDF project and it is tied closely to [EKO](https://github.com/NNPDF/eko), which
provides the interpolation, the flavour basis, the thresholds and the couplings, and to
[PineAPPL](https://github.com/NNPDF/pineappl), the format the grids are exported in to build
FK tables. A silent bug here propagates into every fit that uses those tables.

Three packages live under `src/`:

- `yadism`: the physics and the calculation. The only one always installed.
- `yadbox`: export of the output, PineAPPL above all. Needs the `box` extra (`pineappl`).
- `yadmark`: benchmarks against external codes and the `yadnav` navigator. Needs the `mark`
  extra (`banana-hep`, `sqlalchemy`).

There is no CLI to run a calculation: yadism is a library, called with two dictionaries, the
theory card and the observable card. `yadnav` is the only console script, and it belongs to
yadmark.

## Environment

```bash
poetry install --with test -E mark -E box   # test and docs are optional groups, dev is not
pre-commit install
```
```bash
pip install -e .                            # install using pip
pre-commit install
```

The two extras are only needed for PineAPPL export (`box`) and for the benchmarks (`mark`);
`eko` and the coefficient function libraries `adani` and `LeProHQ` are plain dependencies.

A `flake.nix` with `direnv` is provided for a nix shell; it is not required.

## Commands

```bash
pytest                 # or: poe test
poe lint               # pylint src/ -E ; poe lint-warnings for the full report
poe sandbox            # benchmarks/runners/sandbox.py, the scratch runner
poe navigator          # yadnav --config benchmarks/banana.yaml
poe docs               # sphinx, in docs/
```

Format with `black` and `isort --profile black`; `pre-commit` runs both, plus `pyupgrade`
and `pycln`. Tests run with `NUMBA_DISABLE_JIT=1`, set in `pyproject.toml`.

## Architecture

**Note.** This file describes the current integration branch (`cgl`). Statements about
features that are themselves in flight there (e.g. `Runner.strict_nans`) hold on that
branch, and on master once the corresponding pull request has merged.

### The flow of one run

`run_yadism(theory, observables)` builds a `Runner` and asks it for the result: two plain
dicts in, an `Output` out. The runner creates one `StructureFunction` or `CrossSection` per
requested observable, each holding one `EvaluatedStructureFunction` per kinematic point. An
ESF asks the `Combiner` for the kernels that apply to it, each kernel being partons with
their weights plus a mathematical coefficient function, convolves every coefficient function
with the interpolation basis, adds the scale varied copies, and sums into an array indexed by
(pid, x node) for each perturbative order. Nothing in this chain knows about a PDF: the PDF
is applied afterwards, on the `Output`.

### Top level

- `yadism/__init__.py`: `run_yadism`, the one-call entry point, and `Runner`.
- `yadism/runner.py`: `Runner` is the whole setup. It normalises both cards through
  `input.compatibility.update`, builds the eko `XGrid` and `InterpolatorDispatcher`, the
  `CouplingConstants`, the `ScaleVariations` manager and the `matchings.Atlas` of thresholds,
  and packs them into `RunnerConfigs`, whose `__getattribute__` exposes every manager and
  every theory key as an attribute (`configs.interpolator`, `configs.pto`, `configs.scheme`).
  An observable whose kind is in `observable_name.xs` becomes an `XS`, every other one an
  `SF`. `get_result` prints the banner and the plan with `rich`, iterates the points sorted
  by Q2 and drops the cache whenever Q2 changes, then runs `replace_nans_with_0`.
  `Runner.strict_nans`, off by default, raises on a non-finite value instead of replacing it
  with zero; the zeros come from LeProHQ at small x. Note that the runner writes
  `n3lo_cf_variation` back into the caller's `theory` dict: a single int is expanded to the
  four variations, ordered `(C2g, C2q, CLg, CLq)`.
- `yadism/sf.py`: `StructureFunction`, the manager of one observable. It holds its ESFs and
  the cache that makes the TMC integrals affordable. `get_esf` builds the `ESFTMCmap` object
  of the kind when `TMC != 0` and the plain ESF otherwise, delegates to the runner when the
  name is not its own, and with `force_local` skips the cache to break the circular
  dependency TMC would otherwise create.
- `yadism/xs.py`: `CrossSection`, the same for an observable that is a combination of
  structure functions; it asks the runner for the SFs it needs.
- `yadism/observable_name.py`: an observable name is `kind_flavor`, with `total` implied when
  the flavor is missing. `sfs` are F2, FL, F3, g1, gL, g4 and `xs` the cross sections
  (XSHERANC, XSCHORUSCC, XSFPFCC, F1, FW, g5, ...); flavors are light, total, the heavy ones
  and their `*light` counterparts, plus the internal family `heavy`. Everything that asks a
  question about a name lives here: `is_heavy`, `is_parity_violating`, `flavor_family`,
  `hqnumber` (4, 5, 6), `mass_label`, `is_valid`.
- `yadism/output.py`: `Output`, a dict observable -> list of `ESFResult`. `apply_pdf_theory`
  builds alpha_s from the theory card with eko (fixed `NfFF` for the FFNS-like schemes, the
  running nf for ZM-VFNS) and hands over to `apply_pdf_alphas_alphaqed_xir_xif`, which
  returns a `PDFOutput`: numbers, with `tables` as pandas DataFrames. Serialisation is
  `dump_tar`/`load_tar` (the preferred native format, numpy arrays plus metadata),
  `dump_yaml`/`load_yaml`, and nothing is loaded back from PineAPPL. `MaskedPDF` zeroes the
  pids outside a given list.
- `yadism/log.py`: logging through `rich`, configured by the `YADISM_LOG_LEVEL`,
  `YADISM_LOG_STDOUT`, `YADISM_LOG_FILE` and `YADISM_SILENT_MODE` environment variables; it
  also attaches the handlers to eko's logger.

### Runcards

- `yadism/input/compatibility.py`: the only place where runcard keys are interpreted, and
  the first thing a run does. `update` returns upgraded copies of both cards: `update_fns`
  turns `FNS` into the per-flavour `k{c,b,t}Thr` and `ZM{c,b,t}` flags and defaults `PTODIS`
  to `PTO` and `FONLLParts` to `full`; `update_scale_variations` defaults `RenScaleVar` and
  `FactScaleVar` to True; `update_target` maps a `TargetDIS` string to `{Z, A}` and a
  `TargetDISid`. The known schemes are `ZM-VFNS`, `FFNS`, `FFN0`, `FONLL-FFNS` and
  `FONLL-FFN0`, and anything else raises; the known targets are proton, neutron, isoscalar,
  iron (the NuTeV steel, Z=23.403, A=49.618), lead, neon and marble. `FONLLParts` is
  `massless`, `massive` or `full`, and it is what lets a FONLL combination be assembled from
  separate runs without double counting.
- `yadism/input/__init__.py`: records the deliberate choice of having no defaults for the
  cards, so that the input is always fully explicit. `yadmark/data/observables.py` holds the
  default observable card used by the benchmarks, not by the library.

### Evaluated structure functions, `yadism/esf/`

- `esf.py`: `EvaluatedStructureFunction` is one observable at one (x, Q2). It refuses an x
  outside (0,1] or below the xgrid, and a non-positive Q2. `compute_local` is the core loop:
  for every kernel of the `Combiner` and every active order it evaluates the `RSL`, convolves
  it with the interpolation basis at `coeff.convolution_point()`, multiplies by the x of the
  left hand side, extends the scale varied kernels, and accumulates `partons @ values` into
  `res.orders`. Factorization scale variation is denied for the intrinsic channel, even the
  part generated by the difference of the two scales. `ESFInfo` forwards every unknown
  attribute to the `RunnerConfigs`, which is why the coefficient functions can write
  `esf.info.m2hq` or `esf.info.theory["pto"]`.
- `result.py`: `ESFResult` holds `orders`, a dict keyed by the four-tuple
  `(alpha_s power, alpha_em power, ln mu_R power, ln mu_F power)` with `(values, errors)`
  arrays of shape `(pids, x nodes)`. `apply_pdf` contracts them with a PDF on the x grid and
  with the couplings and the scale logs; `get_raw`/`from_document` are the serialisation, and
  the arithmetic operators let cross sections be built as linear combinations. `EXSResult`
  adds `y`.
- `conv.py`: the numerical convolution. `convolution(rsl, x, pdf_func)` integrates the
  regular and singular pieces against an interpolation polynomial with `scipy.integrate`,
  with the interpolation areas as breakpoints; `convolve_vector` does it for all basis
  functions of a point and `convolve_operator` for the full matrix (used by the scale
  variations). The module level `eps_integration_border` and `eps_integration_abs` set the
  domain restriction and the target absolute error.
- `scale_variations.py`: `build_orders(order)` enumerates all the order tuples a given
  perturbative order produces. `ScaleVariations` convolves the splitting functions once per
  nf and caches the operators, builds the `fact_matrices` of the factorization logs and the
  `ren_coeffs` of the renormalization ones from the beta function, and
  `apply_common_scale_variations` / `apply_diff_scale_variations` return the extra kernels;
  the second expands `ln(xi_F/xi_R)^2` binomially into the two independent logs, and filters
  out whichever variation the user switched off.
- `tmc.py`: target mass corrections. `EvaluatedStructureFunctionTMC` is the abstract base
  holding the shifted kinematics xi, mu and rho and the h2, g2, h3, k2 integrals;
  `ESFTMC_F2`, `ESFTMC_FL`, `ESFTMC_F3` and `ESFTMC_g1` are registered in `ESFTMCmap`, keyed
  by kind. The `TMC` theory key selects between the APFEL, the approximate and the exact
  expressions. These are the objects that need the ESF cache of `sf.py`, since they evaluate
  the uncorrected structure function at many shifted points.
- `exs.py`: `EvaluatedCrossSection` combines the structure functions it needs.
  `xs_coeffs_unpolarized(kind, y, ...)` returns the coefficients on the basis `(F2, FL, xF3)`
  and `xs_coeffs_polarized(kind)` those on `(g4, gL, 2xg1)`. The sign of the F3 term follows
  the projectile charge. `GEV_CM2_CONV` is the conversion to 10^-38 cm^2.

### Coefficient functions, `yadism/coefficient_functions/`

- `__init__.py`: `Combiner`, which decides what contributes to a given observable. From the
  ESF it takes nf at that Q2, the scheme, `FONLLParts` and the per-flavour ZM flags, and
  collects `Component`s: the light one (the massless kernels plus, for each flavour still
  missing, either the massive or, for an `FFN0` scheme, the asymptotic kernels), the
  heavylight ones, and the heavy ones (intrinsic plus massive, or their asymptotic limits
  under `FFN0`). `apply_isospin` then rotates u and d with the target's Z and A, and
  `drop_empty` removes the kernels with zero weight or an `EmptyPartonicChannel`. The scheme
  is read as a string: `"FFN0" in self.scheme` is what distinguishes the asymptotic branch,
  so `FFN0` and `FONLL-FFN0` take it together.
- `kernels.py`: `Kernel` is a dict pid -> weight plus a `PartonicChannel`, with an optional
  `min_order`/`max_order` silencing; its `channel` property classifies by class name
  (non-singlet, singlet, gluon, valence, intrinsic) and that classification is what the ESF
  uses to deny factorization scale variation for intrinsic. The module also holds the charged
  current weights, `cc_weights`, `cc_weights_even` and `cc_weights_odd`, the parity sign
  conventions marked `@F3-sign@`, `is_w_plus_projectile`, `generate_single_flavor_light` for
  the heavylight components, and `import_local`, which imports the `<kind>_<process>` module
  of a subpackage, mapping `em` onto `nc`.
- `partonic_channel.py`: `RSL`, the representation of a distribution as a regular, a singular
  and a local piece, each a numba function with its own argument array;
  `RSL.from_distr_coeffs` builds the plus distributions from their coefficients and
  `RSL.from_delta` a pure Dirac delta. `PartonicChannel` is a dict order -> callable, with
  `LO`, `NLO`, `NNLO` and `N3LO` all returning None by default, so a channel only overrides
  what it has; `decorator` is the hook a subclass uses to switch itself off (the heavy ones
  use it for the hadronic threshold) and `convolution_point` the hook for a shifted
  convolution point (the intrinsic ones use it).
- `coupling_constants.py`: `CouplingConstants` holds the electric charges, the weak isospins
  and the propagator factors, and `get_weight(pid, Q2, quark_coupling_type, cc_mask)` is what
  every kernel asks for its weights; `get_fl11_weight` is the N3LO fl11 flavour class.
  `CKM2Matrix` holds the squared CKM elements and can be masked to a single flavour.
  `from_dict` builds the theory and observable configs from the cards, including the mapping
  of `ProjectileDIS` to a PID (electron, positron, muon, antimuon, neutrino, antineutrino,
  their short forms, or the PID itself).
- `light/`, `heavy/`, `asy/`, `intrinsic/`: one subpackage per class of contribution, each
  with the same two parts. `<kind>_<process>.py`, one module per observable and process
  (`f2_nc.py`, `f3_cc.py`, `g1_nc.py`, ...), defines the partonic channels as classes
  (`NonSinglet`, `Gluon`, `Singlet`, `Valence`, `NonSingletEven`/`NonSingletOdd` for CC,
  `QuarkFL11`/`GluonFL11` at N3LO), each method returning the `RSL` of one order.
  `kernels.py` of the subpackage attaches the weights to those classes and returns the
  `Kernel`s; `partonic_channel.py` holds the base class with what the group has in common
  (the threshold decorator and the xi, eta variables for heavy; the log of Q2/m2 for asy;
  the kinematic deltas for intrinsic).
  - `light/nlo/`, `light/nnlo/`, `light/n3lo/`: the expressions themselves, mostly
    transcribed from the published fortran, keeping its names (`xc2ns3p`, `xclsg2p`, ...).
  - `heavy/n3lo/`: tabulated grids instead of expressions, `grids/<coeff>_nf<nf>_var<v>.npy`,
    read once and interpolated with a `RectBivariateSpline` in (xi, eta); the variation index
    is the `n3lo_cf_variation` of the theory card.
  - `asy/`: the massless limit of the massive coefficient functions, used by the `FFN0`
    schemes to build FONLL without double counting.
  - Two external libraries supply expressions directly: `LeProHQ` the massive ones in
    `heavy/`, `adani` the asymptotic ones in `asy/`. They are pinned in `pyproject.toml`,
    and a result that changes with their version is their result, not yadism's.
- `splitting_functions/`: the LO and NLO splitting functions and their convolutions. They are
  not a physics result of yadism: they exist for the scale variation logs and the matching.
- `special/`: Nielsen polylogarithms, dilogarithm and zeta values, in numba.

### yadbox

- `yadbox/export.py`: `dump_pineappl_to_file(output, filename, obsname)`, the bridge to
  PineAPPL. It builds one channel per pid, one order per key of `ESFResult.orders`, one bin
  per kinematic point, and sets `polarized` from the observable name starting with `g`.
  It is the way out of yadism towards the FK tables, so a change to the grid layout is a
  change that reaches the fits.
- `yadbox/kinematics.py`: `W2(x, Q2, MP)`. `yadbox/runcards/theory.py`: `ffns(nf)`, the
  threshold and ZM flags of a fixed flavour number scheme.

### yadmark and benchmarks

- `yadmark/benchmark/runner.py`: a `banana` `BenchmarkRunner` that runs yadism and an
  external code on the same cards and logs the comparison;
  `alphas_from_lhapdf` switches the alpha_s source.
- `yadmark/benchmark/external/`: the adapters, one per code: APFEL, apfelpy, QCDNUM,
  xspace_bench. They map the yadism scheme and observable names onto the other code's.
- `yadmark/data/`: the default observable card, the kinematics used by the benchmarks, the
  PineAPPL x grid, and the sqlalchemy tables.
- `yadmark/navigator/`: `yadnav`, the interactive shell over the benchmark database.
- `benchmarks/`: the runner scripts (`apfel_.py`, `qcdnum_.py`, `pineappl_grid.py`,
  `sandbox.py`, ...) and `banana.yaml`. `pyproject.toml` puts `benchmarks/runners/` in
  `testpaths`, so a plain `pytest` collects them, but the ones against an external code
  carry `@pytest.mark.skip` and do not run; the declared markers are `quick_check`,
  `commit_check`, `full`, `regression`, `eko` and `fonll`. They need the external codes and
  LHAPDF sets installed, and they are slow: propose one, do not start it as part of an
  ordinary change.

### docs and extras

- `docs/`: sphinx sources. `theory/` is the physics (factorization, coefficient functions,
  the flavour number schemes, scale variations, TMC), `implementation/` is the code, and
  `dev-tools/` the benchmarks and the navigator. `shared/abbreviations.rst` defines the
  `|DIS|`, `|NLO|`, `|PDF|` substitutions, and `_ext/` the custom roles. References live in
  `refs.bib`.
- `extras/`: working material that is not part of the package and is neither installed nor
  tested: Mathematica notebooks, the fortran sources the light coefficient functions were
  transcribed from, grid generation scripts, profiling notes.

## Conventions

- An order is always the four-tuple `(alpha_s, alpha_em, ln mu_R, ln mu_F)`, in that order.
- pids are eko's flavour basis (`eko.basis_rotation.flavor_basis_pids`), 21 the gluon,
  negative the antiquarks; nf is the number of light flavours at that scale.
- A coefficient function carries the reference to the equation it implements, in the
  docstring of the method:
  ``|ref| implements :eqref:`4.3`, :cite:`vogt-f2nc`.`` Keep it when you add one, and add the
  entry to `docs/source/refs.bib` if it is new.
- Numpy docstring style, as in the
  [numpydoc guide](https://numpydoc.readthedocs.io/en/latest/format.html).
- The integrands are `@nb.njit(cache=True)` without explicit signatures, and their arguments
  arrive as a numpy array built by `RSL`.
- Tests live in `tests/`, mirroring `src/`, one file per module; the shared mocks of the
  coefficient functions are `tests/yadism/cf/utils.py`. There is no root `conftest.py`.
- Every user visible change gets an entry in `CHANGELOG.md`, under `Unreleased`, in the right
  section, with the PR link.

## Working style

Make small, explicit changes and do not add scope beyond what was asked.

This code produces the DIS grids behind NNPDF fits, so treat a change to a number as a change
to physics: do not touch a coefficient function, a weight, a threshold or a default without
the reference that justifies it, and say which equation you followed. Prefer a failing case
over an argument.

Fast checks are yours to run: `pytest`, `pre-commit`, `poe lint`, a short snippet. Heavy ones
are not: regenerating grids or FK tables, running the external benchmarks, any comparison
that needs APFEL, QCDNUM or a full LHAPDF set. Propose those, with the rough cost, and wait.

The encouraged way to work with an agent has three stages, each with its skill of
`.agents/skills/`:

1. `yad-plan`: before any code, design the work with the agent and write its plan to
   `PLAN.md`, which is not committed.
2. `yad-implement`: implement the plan step by step, each step in its own commit.
3. `yad-review`: always run a first review, from a clear context, before requesting one from
   someone else.

Do not make any commits, do not make any pushes, and do not make branches - this is the user's 
responsibility. 
