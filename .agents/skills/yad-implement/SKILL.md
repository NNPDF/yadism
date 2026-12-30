---
name: yad-implement
description: Use this skill to write code in yadism, when asked to implement the plan of `PLAN.md`, one of its steps or the next one, or a feature or a fix. It implements one step at a time with its tests, keeps the code minimal and the docstrings concise, and stops after each step for it to be committed.
---

# Implementing a plan in yadism

The work is the steps of `PLAN.md`, at the root of the repository, written with the
`yad-plan` skill. One step is implemented per turn, and each step is one commit.

## Start from the plan

Read `PLAN.md`. If there is none, say so and propose to write one with `yad-plan`. If the user
prefers to go without, take what they ask as a single step.

`PLAN.md` is not committed, so it may be left from work that is already merged. Its title names
its issue: if the plan is not that of the work asked for, say so and ask before going on.

Run `git status`. If the changes of the previous step are not committed, say it and wait: two
steps in the same working tree cannot be committed separately.

Take the first step whose heading does not end with `(done)`, and read the code it touches and
`AGENTS.md`.

## Implement the step

Write what the step says, with its tests, and nothing else.

- If the step needs something the plan does not have, or the plan turns out to be wrong, stop
  and ask the user. Once it is agreed, update `PLAN.md`.
- A problem found outside the step is reported, not fixed.

## Is this really necessary?

When the step works, go over the whole diff and ask of each piece of it: is this really
necessary? Remove what is not. Look for

- an option or an argument that nobody asked for,
- a check for a case that cannot happen,
- a helper that is used once,
- generality meant for a later step,
- what eko, LeProHQ or adani already provide,
- a comment that repeats the code.

The question goes to the plan too: if something planned turns out to be unnecessary, say so and
propose to drop it.

Two things are always necessary: the tests, and an error for a mistake a user can make in a
runcard. That error is a `ValueError` naming the key and the value it was given, as the ones
already there do, and it is raised where the card is read: `input/compatibility.py` for a
theory or an observable key, `observable_name.py` for the name of an observable.

## Docstrings

Docstrings are in the numpy style, and concise: a summary line, every parameter with its type
and one line of description, and what is returned. No reference to other functions, and no
account of where an argument comes from.

```python
def convolution(rsl, x, pdf_func):
    """
    Convolve a distribution with a function, from x to 1.

    Parameters
    ----------
    rsl : RSL
        the regular, the singular and the local piece of the distribution
    x : float
        the point the convolution is evaluated at
    pdf_func : callable
        the function convolved with rsl, an interpolation polynomial

    Returns
    -------
    float
        the value of the convolution
    float
        the integration error
    """
```

A coefficient function is the exception: its docstring carries the reference to the equation
it implements, as `AGENTS.md` prescribes.

The docstring of a module says what the module holds, in a few lines.

Many docstrings of the code are longer than this. Do not take their length as the example, and
do not modify them unless the user asks.

## Documentation

Update what the step makes out of date: `AGENTS.md`, the pages of `docs/`, the README. Every
user visible change also gets its entry in `CHANGELOG.md`, under `Unreleased`, in the right
section, with the link to the pull request.

An entry of `AGENTS.md` is a sentence or two: what the new module, kernel or coefficient
function is and where it lives. The detail is in the docstrings. As for the docstrings, the
entries already there are longer: do not copy their length, and do not shorten them unless the
user asks.

## End the step

Mark the step as done in `PLAN.md`, with `(done)` at the end of its heading:

```markdown
## Step 1: <what the step does> (done)
```

Then report in a few lines:

- what changed,
- the result of the checks, with what fails if something does,
- what was found outside the step, if anything,
- a message for the commit.

The message is one line, in the past tense, with no body, as those of the history: "Added the asymptotic".

Do not commit: by default the user does. If they ask you to, add the files of the step by name,
without `PLAN.md` unless they ask for it too, and commit with the one-line message followed by
your `Co-Authored-By` line. Never push.

Then stop. The next step starts in another turn, once this one is committed. After the last
step, say that the plan is done, and tell the user to clear the context and to run the
`yad-review` skill before they request a review.
