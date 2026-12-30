---
name: yad-plan
description: Use this skill to scope and plan a piece of work on yadism before any code is written, when asked to look at a GitHub issue, to address or plan one, to implement something that has no issue yet, or to decide what goes in a pull request. It checks that the GitHub CLI (`gh`) is available, that the work has an issue and that no open pull request overlaps with it or blocks it, discusses the design with the user, proposes the steps of the implementation, one commit each, and writes the plan once they are agreed.
---

# Planning work on yadism

Work on yadism starts from a GitHub issue. A plan is built from the issue, from the issues
and pull requests related to it and from the code concerned, so the first thing to have is
access to GitHub.

## Check that `gh` is available

The issues and the pull requests are read with the GitHub CLI, `gh`. Before anything else, run

```bash
gh --version
gh auth status
```

If `gh` is not installed, say so and encourage the user to install it, giving the command for
their system:

| System | Command |
| --- | --- |
| macOS | `brew install gh` |
| conda, on any system | `conda install -c conda-forge gh` |
| other | see <https://cli.github.com> |

If `gh` is installed and not logged in, ask the user to run `gh auth login`.

Do not install `gh` or log in yourself: both change the machine and the account of the user,
and the login is interactive. Wait for the user, then run the check again.

Do not work around a missing `gh` without saying it. Without it the plan rests on what the user
pastes, and an issue or a pull request that overlaps with the work goes unseen. If the user
prefers not to install it, carry on from what they give, and say in the plan what could not be
checked.

## Find the issue

A plan is for one issue. If the user names it, read it and its comments. These are two
commands: outside a terminal, `--comments` prints the comments without the issue.

```bash
gh issue view <number>
gh issue view <number> --comments
```

If the user describes the work without naming an issue, look for an open one that covers it:

```bash
gh issue list --search "<words of the request>"
```

If one does, show it to the user and check that it is the one they mean.

If none does, encourage the user to open one for what they want to implement, before the
planning goes further. The issue is where the scope is discussed and agreed, what the pull
request closes, and what tells the others that the work is taken. Offer a title and a
description drawn from what the user said, for them to open it. Open it yourself, with
`gh issue create`, only if they ask. If the user prefers to go without an issue, carry on from
their description.

Write the description for a person who reads it in a few seconds, and make it as short as it
can be: a title that names the work, then a few sentences on what is wanted and why. The issues
of the repository are a title and a paragraph, so match them. Leave out the headers, the
checklists, the steps of an implementation, which is not designed yet, and what the reader
finds in the code.

## Look at the open pull requests

Before the design is discussed, check that no open pull request overlaps with the work or
blocks it:

```bash
gh pr list
gh pr view <number>
gh pr diff <number> --name-only
```

Read the list, then the description and the files of those that may be concerned. A pull
request overlaps when it does part of the work already, or changes the code the work would
change. It blocks when the work needs what it brings, or when it changes what the work is to be
built on, a rename for instance.

Tell the user what you found, and that you found nothing when it is so. For an overlap or a
block, give the ways out: wait for the pull request to be merged, build on its branch, or leave
a part of the work out. The user chooses.

## Discuss the design

No plan is written at this stage: no list of steps, no file, no comment on the issue. The
design is discussed first, and a plan comes only once it is settled.

Ask the user to describe, in their own words, how they want to implement the work: the big
picture, not the details. Do not put a design of your own in front of them to approve. A design
the user has put into words is one they understand and can defend when the pull request is
reviewed, and one they only approved may not be.

Read the code the work touches, and `AGENTS.md`, so that the discussion is about the code as it
is. Then discuss critically what the user described:

- Say plainly where it does not hold: what it breaks, what it leaves out, where it goes against
  the design of the code.
- If a better or a simpler method exists, or an alternative worth weighing, give it, with what
  it gains and what it costs. Look at what eko already provides, the interpolation, the
  flavour basis, the thresholds and the couplings, at what LeProHQ and adani supply, and at
  the open pull requests.
- If their approach is the right one, say so. Do not invent alternatives, and do not agree to
  be agreeable.
- Ask about what they did not say, when the design depends on it.

The choice is the user's. Once they have heard the objections, the design they settle on is the
one to plan.

## Propose the steps

Once the design is settled, propose how to implement it step by step, and say explicitly that
this is the proposal to agree on. Each step is committed separately, so each is a change that
stands on its own: the tests pass after it, and it comes with its tests and with the
documentation it changes. Order the steps so that each builds on the ones before it.

The plan follows the spirit of the design yadism already has, which `AGENTS.md` describes:
read it again before proposing the steps. New work extends the library the way it is built,
and does not go around it. A coefficient function is a partonic channel class in the
`<kind>_<process>` module of `light/`, `heavy/`, `asy/` or `intrinsic/`, with its weights
attached in the `kernels.py` of that subpackage and the reference to the equation in its
docstring; a new observable is a kind or a flavor of `observable_name.py` before it is
anything else; a runcard key is read in `input/compatibility.py` and reaches the code through
`RunnerConfigs`. These are examples, and `AGENTS.md` is the reference. If a step cannot be
done without departing from that design, say it to the user before the steps are agreed: a
departure is their decision, and the plan states it.

Give the steps as a short list in your reply, a line or two each: what the step does and what
it touches. This is not the plan yet. The user may split a step, merge two, reorder them or
drop one: go on until they agree.

## Write the plan

Once the steps are agreed, write the plan in markdown to `PLAN.md`, at the root of the
repository:

```markdown
# <title of the issue> (#<number>)

<The design that was settled, in a few sentences.>

## Step 1: <what the step does>

<What changes and how: the modules, the functions, the runcard keys.>

- Files: <those changed or added, with the tests and the documentation>
- Tests: <what they check>

## Step 2: <what the step does>

...

## Not in this pull request

<What was discussed and left out, if anything.>
```

The plan holds what was agreed and nothing that was not discussed: a question that comes up
while it is written goes back to the user. The skill ends with the plan, and no code is written
here.

`PLAN.md` is a working file, and by default it is not committed: git ignores it. Do not add it
to a commit unless the user asks. If the file already holds the plan of another piece of work,
ask before replacing it.
