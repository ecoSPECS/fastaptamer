# Contributing

Thanks for helping with fastaptamer. Bug reports, questions, fixes to the docs
and new code are all welcome.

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
