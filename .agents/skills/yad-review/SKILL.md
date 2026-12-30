---
name: yadism-review
description: Use this skill to review a change to yadism, in two cases. The author checks their own branch before requesting a human review, or a reviewer wants help reviewing a pull request. It checks the scope, the design, the necessity, the correctness, the tests and the documentation of the change, and gives a concise report. It fixes nothing and leaves the approval to the human.
---

# Reviewing a change to yadism

The skill has two uses: the check of an author on their own branch, before a human review is
requested, and the help given to the reviewer of a pull request. In both it gives a report. It
fixes nothing, and it does not approve: that decision is the human's.

## Review from a clear context

If the code under review was planned or written in this conversation, do not start. Tell the
user to clear the context, or to open a new session, and to call the skill again, and say why:
whoever wrote the code reads what they meant and not what is written, and defends the choices
they took part in. A review in the same context finds little.

Go on in the same context only if the user says explicitly that they want it, and then write at
the top of the report that the review is not independent.

## Use 1: the author, before requesting a review

The change is the commits of the branch that are not in `master`, the default branch:

```bash
git status
git fetch origin
git log --oneline origin/master..HEAD
git diff origin/master...HEAD
```

If there are uncommitted changes, say that they are not reviewed.

What was agreed is in the issue and in `PLAN.md`, at the root of the repository. What the plan
states as settled, or as left out, is not argued again. Without a plan, the scope is that of
the issue.

`PLAN.md` is not committed, so it may be left from work that is already merged. Its title names
its issue: if the plan is not that of this branch, say so and review without it.

If the author asks for a description of the pull request, write one as short as it can be, for
a person who reads it in a few seconds: a few sentences on what the change does and on what was
left out, and the issue it closes. No headers and no checklists. Show it before it goes to
GitHub, with `gh pr create` or `gh pr edit`.

## Use 2: helping the reviewer of a pull request

```bash
gh pr view <number>
gh pr view <number> --comments
gh pr diff <number>
gh pr checks <number>
```

There is no `PLAN.md` here: what was agreed is in the description of the pull request and in
the issue it closes.

Ask the user before `gh pr checkout <number>`, since it changes the branch of their working
tree. With the branch, the code around the change can be read and a pair of cards can be run.
If they decline, work from the diff and say in the report what could not be checked.

The report starts with what the reviewer needs to find their way: what the pull request does,
how it fits in yadism as `AGENTS.md` describes it (where it sits in the flow of a run, the
kernels, the coefficient functions and the runcard keys it touches), and where to look first.
The findings follow, each written as a comment the reviewer can post. Post nothing on GitHub
unless they ask.

Do not say whether to approve. End with what you could not judge.

## What to check

- **Scope**: the change does what was agreed, all of it and nothing more.
- **Design**: it extends yadism the way `AGENTS.md` describes, and does not go around it.
- **Necessity**: is each piece really necessary? An option nobody asked for, a check for a case
  that cannot happen, a helper used once, generality for later, what eko, LeProHQ or adani
  already provide.
- **Correctness**: the bugs, and the physics: the order tuple and the powers of the logs, the
  pids and the weights, the nf and the thresholds at the scale, the convolution point and the
  factor x, the sign conventions of F3, a contribution counted twice in a FONLL combination.
  A changed number needs the equation it follows.
- **Tests**: each new behaviour has a test that fails without it.
- **Documentation**: the new docstrings are in the numpy style and concise, with every
  parameter, and a new coefficient function carries the reference to the equation it
  implements; the entry of `AGENTS.md` is short and true; `CHANGELOG.md` has the entry under
  `Unreleased` with the link to the pull request, and the pages of `docs/` are up to date. The
  length of a docstring that was there before is not a finding.

The checks of the CI are read with `gh pr checks` when the pull request exists. Otherwise run
them:

```bash
pytest                  # or: poe test
poe lint                # pylint src/ -E
pre-commit run --all-files
```

These are the checks of the CI: it runs `poe lint` and `poe test` on every supported python
version, and pre-commit.ci runs the hooks on the pull request without fixing it. `pytest` needs
no flags, since `pyproject.toml` already sets the coverage of `yadism` and `yadbox`,
`--strict-markers` and `NUMBA_DISABLE_JIT=1`; the coverage goes to Codecov and no threshold is
set in the repository. `pytest` also collects `benchmarks/runners/`, whose benchmarks against
an external code are skipped. The documentation is not built by the CI: run `poe docs` yourself
when the change touches `docs/`.

The first two change no source file, though `pytest` writes `htmlcov/` and `coverage.xml`.
The hooks of pre-commit (black, isort, pyupgrade, pycln and the small ones) rewrite the files
they fail on: report the hooks that failed and the files they changed, and leave the changes
uncommitted, for the author to look at.

When the change touches a number, show it on a case: a few lines calling `run_yadism` with a
theory and an observable card that reach the code changed, before and after. The benchmarks
against APFEL, QCDNUM or xspace_bench, `poe sandbox` and the runners of `benchmarks/`, need
those codes and the LHAPDF sets installed and are slow: propose one, do not run it.

Confirm a finding before it is reported: read the code around it, and run a test or a few lines
when it says that something is wrong. One that cannot be confirmed is put as a question. A
false finding costs the human more than a missed one.

## The report

The findings, the most serious first. Each has the file and the line, what is wrong and why, in
a sentence or two. Then what a human has to judge. Nothing else: no praise, and no list of what
is right. If nothing was found, say so.
