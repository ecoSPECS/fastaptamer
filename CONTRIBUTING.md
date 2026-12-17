# Contributing

Thanks for helping with fastaptamer. We want it to be useful to anyone who
works with selection data, and that only happens with feedback from the
people who use it. You don't need to be an expert in Python or in SELEX to
help, and no contribution is too small.

## Ways to help

Code is only one of them:

- Use fastaptamer on your own data and tell us how it went, good or bad.
- Report a bug, or something that confused you.
- Improve the docs and tutorials. A clearer sentence or a fixed typo helps the
  next person as much as new code.
- Answer a question in an issue if you know the answer.
- Fix a bug or add a feature.
- If fastaptamer helped your work, cite it and tell colleagues about it.

## Where to start

Issues labelled
[good first issue](https://github.com/ecoSPECS/fastaptamer/labels/good%20first%20issue)
are small and well described, a good way to get to know the code. Those
labelled [help wanted](https://github.com/ecoSPECS/fastaptamer/labels/help%20wanted)
are things we'd especially like a hand with. Leave a comment on the issue
before you start, so two people don't work on the same thing, and feel free to
open a draft pull request early and ask questions there.

## Reporting a problem or asking a question

Open an [issue](https://github.com/ecoSPECS/fastaptamer/issues). For a bug,
say what you ran, what you expected and what happened instead; the version
(`fastaptamer --version`) and a few lines of the input that shows the problem
help a lot.

For a new feature or a bigger change, please open an issue first. We agree on
the design there (the function signature, what the returned table looks like,
a small worked example) before any code is written, which saves everyone a
round of rewriting.

## Setting up

You need Python 3.13 or newer and [uv](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/ecoSPECS/fastaptamer
cd fastaptamer
uv venv --python 3.13
source .venv/bin/activate
uv pip install -e ".[dev,docs]"
pre-commit install
```

Keep the environment activated when you commit: one of the pre-commit hooks
runs `ty`, which has to be on your `PATH`. There is no lock file; the
dependencies come from `pyproject.toml`.

## Checks

Run these before you open a pull request; CI runs the same:

```bash
pytest
ruff check .
ruff format --check .
ty check
sphinx-build -W -b html docs docs/_build/html
```

`pytest` also runs the examples in the docstrings, and the docs build runs
the code on the home page and in Getting started, so a broken example fails
either one.

## Where the code goes

- `src/fastaptamer/analyses/`: the analyses. They take tables or paths and
  return tables; they never read or write files themselves, and never print.
- `src/fastaptamer/formats/`: reading and writing files, and trimming.
- `src/fastaptamer/plots/`: the plots.
- `src/fastaptamer/cli/`: the `fastaptamer` command.

Plots and the command line only call the analyses; they don't compute
anything of their own. Each outside library is used in one place: dnaio only
in `formats/_reads.py`, RapidFuzz only in `analyses/_cluster.py`, cutadapt
only in `formats/_trim.py`.

## Writing code

- Analyses return pandas DataFrames with the default index. Column names are
  plain lowercase strings (`"sequence"`, `"reads"`, ...). A function that
  needs certain columns checks for them first with `require_columns`.
- Keep it simple and readable top to bottom. No module-level constants and no
  one-line helper used once: keep one-off data in the function that uses it.
  A real step of an algorithm can be its own private function, with a
  docstring that says what goes in and what comes out, defined above the
  function that uses it.
- Every public function has a short [numpydoc](https://numpydoc.readthedocs.io)
  docstring with an example. Examples run as doctests and take one step per
  line; a line that reads or writes a user's file uses a plain file name and
  `# doctest: +SKIP`.
- Every file under `src/` starts with the three-line licence header from
  `src/fastaptamer/__init__.py`.

## Writing tests

- Tests use pytest and go through the public API, `import fastaptamer as fa`;
  they never import a name that starts with `_`.
- One behaviour per test, with a short name that says which.
- Inputs are small and written in the test, and so is the expected table.
  Expected values are worked out by hand from the definition, never copied
  from what a program printed.

## Pull requests

Every pull request is read by a maintainer before it's merged. That can take a
few days; if you hear nothing for a week, a friendly ping on the pull request
is welcome. Expect some back and forth: it's how the code stays consistent,
not a judgement of your work.

- Work on a branch, one pull request per issue, with few commits.
- Fill in the pull request template. Titles start with `[ENH]` (new or better
  code), `[BUG]` (a fix), `[MNT]` (CI, tooling, tests) or `[DOC]`
  (documentation).
- If the change touches a plot, show the plot in the description.

## The original tools

fastaptamer reimplements the Perl FASTAptamer scripts and FASTAptameR 2.0.
Their code is not in this repository. To compare with them, clone them next
to the code, into a folder git ignores:

```bash
git clone https://github.com/FASTAptamer/FASTAptamer legacy
git clone https://github.com/SkylerKramer/FASTAptameR-2.0 legacy/FASTAptameR-2.0
```

Where fastaptamer gives a different answer on purpose, and where the old tools
have bugs, is written up in issues
[#32](https://github.com/ecoSPECS/fastaptamer/issues/32) (Perl),
[#33](https://github.com/ecoSPECS/fastaptamer/issues/33) (FASTAptameR 2.0) and
[#11](https://github.com/ecoSPECS/fastaptamer/issues/11) (a second data set).

## Being kind

Be friendly and patient with each other, in issues, reviews and everywhere
else. People come to this project with different backgrounds and amounts of
experience, and everyone should feel welcome to ask and to help.
