# Working on fastaptamer

fastaptamer is a Python package and command-line tool for analysing sequencing
data from combinatorial selections (SELEX): count, cluster, enrich and search.
It reimplements FASTAptamer and FASTAptameR 2.0 (see `NOTICE`).
`legacy/` holds the old tools for reference and is not in git. Get it with
`git clone https://github.com/FASTAptamer/FASTAptamer legacy` and
`git clone https://github.com/SkylerKramer/FASTAptameR-2.0 legacy/FASTAptameR-2.0`.
The Perl tests run with `cd legacy && prove t/*.t`. Do not edit anything there.

## Setup

```bash
uv venv
uv pip install -e ".[dev]"
source .venv/bin/activate   # the pre-commit ty hook needs ty on PATH
pre-commit install
```

There is no lock file. Do not run `uv lock` or `uv sync`.

## Checks before any commit

```bash
pytest
ruff check .
ruff format --check .
ty check
```

## Layout

- Analyses in `src/fastaptamer/analyses/`, file handling only in `formats/`,
  plots in `plots/`, the CLI in `cli/`.
- Faces (CLI, plots) never compute. Analyses never read or write files or print.
- Only `formats/_reads.py` imports dnaio; only `analyses/_cluster.py` imports
  rapidfuzz; only `formats/_trim.py` runs cutadapt.

## Tables and code

- Analyses return pandas DataFrames with the default index.
- Column names are plain lowercase strings (`"sequence"`, `"reads"`, ...);
  a function that needs columns checks them first with `require_columns`.
- No module-level private constants and no one-line wrapper functions used once:
  keep one-off data inside the function that uses it. A real step of an
  algorithm is its own private function, with a docstring saying what goes in
  and what comes out.
- Private helper functions are defined above the function that uses them, in
  order of use.
- Docstring examples take one step per line: load the data into a variable,
  then use it.
- numpydoc docstrings with an example on every public function; examples run as
  doctests, except lines that read or write a user's file, which use a plain
  file name and `# doctest: +SKIP`.
- Docstrings are short; several returned things or accepted forms go in
  bullets; Returns does not repeat the description.
- Every file under `src/` starts with the three-line license header used in
  `src/fastaptamer/__init__.py`.

## Tests

- pytest, one behaviour per test, through the public API (`import fastaptamer
  as fa`); never import a name starting with `_`.
- Small inputs visible in the test, with the expected table written out.
- Expected values come from the definition, worked out by hand; never copied
  from what an old tool printed.

## Git

- Work on a branch. Stage files by path; never `git add -A` or `git add .`.
- Never commit `docs/superpowers/`, `legacy/` or `temp/`.
- No AI attribution lines (`Co-Authored-By`, "Generated with") in commits.
- Pull request descriptions fill in `.github/PULL_REQUEST_TEMPLATE.md` and add no
  other headings; titles start with [ENH], [MNT], [DOC] or [BUG].

Deliberate differences from the old tools are listed in the comments of issues
#32 (Perl) and #33 (FASTAptameR 2.0), and #11 for a second data set.
