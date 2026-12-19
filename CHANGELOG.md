# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased](https://github.com/NNPDF/yadism/compare/v0.13.12...HEAD)

### Added
- Add the opt-in `Runner.strict_nans` attribute to raise on non-finite output instead of replacing it with zero. ([#416](https://github.com/NNPDF/yadism/pull/416))
- Allow muon projectiles (e.g. `"muon"`, `"antimuon"`, `"mu-"`, `"mu+"`, and their respective PIDs) in `ProjectileDIS` defined in the observable card. ([#399](https://github.com/NNPDF/yadism/pull/399))

### Changed
- Add documentation for TMCs. ([#404](https://github.com/NNPDF/yadism/pull/404))
- Strip ahead-of-time type signatures from `@nb.njit` kernels to recover true just-in-time compilation behavior. ([#394](https://github.com/NNPDF/yadism/pull/394))

### Fixed
- Fix the normalization of the gluon and singlet contributions to charged-current heavy quark production when the heavy quark is not the first inactive flavor (e.g. bottom with `NfFF = 3`, top with `NfFF = 4`), which was a factor 2 too small. Transitions between two inactive quarks are still counted from the end of the produced quark only (e.g. $t$-$b$ for top with `NfFF = 3`).
- When a theory card is applied to an output, evaluate the strong coupling at $Q^2 \xi_R^2$ directly instead of squaring its square root, which could move a scale across a flavor threshold.
- Fix the sign of the gluon and singlet contributions to the charged-current $F_3$ for heavy bottom production, which depends on the heavy flavor (a $W^+$ produces $c$ but $\bar b$) and not only on the charge of the $W$.
- Fix factorization scale variations for quarks at NNLO. ([#415](https://github.com/NNPDF/yadism/pull/415))
- Report NaNs replaced by zero in the output only when there are any, once per observable, with their number and kinematic points; the message was previously logged for every point. ([#416](https://github.com/NNPDF/yadism/pull/416))
- Fix documentation build on Read the Docs. ([#397](https://github.com/NNPDF/yadism/pull/397))
- Fix bug for coupling of fl11-type diagrams. Thank you Alexander Karlberg (@alexanderkarlberg). ([#396](https://github.com/NNPDF/yadism/pull/396))
- Remove N3LO contributions for heavy AA diagrams. Thank you Tanishq Sharma (@t7phy). ([#414](https://github.com/NNPDF/yadism/pull/414))

## [0.13.12](https://github.com/NNPDF/yadism/compare/v0.13.11...v0.13.12) - 2026-10-12

### Changed
- Decorrelated N3LO coefficient functions IHOUs. ([#388](https://github.com/NNPDF/yadism/pull/388))
- Fixed a numpy/scipy dependency bug. ([#389](https://github.com/NNPDF/yadism/pull/389))

## [0.13.11](https://github.com/NNPDF/yadism/compare/v0.13.10...v0.13.11) - 2026-06-29

### Changed
- Drop support for Python 3.10, support Python 3.14 ([#383](https://github.com/NNPDF/yadism/pull/383))
- Update the tabulated heavy coefficient functions using Adani 1.1.0 ([#377](https://github.com/NNPDF/yadism/pull/377))
- Drop support for Python 3.9 ([#351](https://github.com/NNPDF/yadism/pull/351))

## [0.13.10](https://github.com/NNPDF/yadism/compare/v0.13.9...v0.13.10) - 2026-02-24

### Fixed
- Fix coefficient functions computed using `adani` (see [adani#77](https://github.com/niclaurenti/adani/pull/77) for more details) ([#347](https://github.com/NNPDF/yadism/pull/347))

## [0.13.9](https://github.com/NNPDF/yadism/compare/v0.13.8...v0.13.9) - 2026-01-26
Re-release of v0.13.8 (see comment below), else unchanged.

## [0.13.8](https://github.com/NNPDF/yadism/compare/v0.13.7...v0.13.8) - 2026-01-16
Due to the misalignment of the tag, this version did not release properly on PyPI. Use v0.13.9 instead.

### Changed
- Add support for Python 3.13, lift minimum NumPy version to 2, and eko to 0.15 ([#340](https://github.com/NNPDF/yadism/pull/340))

## [0.13.7](https://github.com/NNPDF/yadism/compare/v0.13.6...v0.13.7) - 2025-09-15

### Changed
- Increase PineAPPL version to >= 1.1.0 ([#326](https://github.com/NNPDF/yadism/pull/326))

## [0.13.6](https://github.com/NNPDF/yadism/compare/v0.13.5...v0.13.6) - 2025-05-27

### Fixed
- Fix bug in the parity-violating CC structure functions ([#322](https://github.com/NNPDF/yadism/pull/322))
