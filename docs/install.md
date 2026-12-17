# Install

## Requirements

fastaptamer needs Python 3.13 or later. It runs on Linux, macOS and Windows.
pip installs these packages along with it:

- [pandas](https://pandas.pydata.org) and [NumPy](https://numpy.org), for the
  tables
- [dnaio](https://github.com/marcelm/dnaio), to read FASTQ and FASTA files
- [RapidFuzz](https://github.com/rapidfuzz/RapidFuzz), to compare sequences
  when clustering
- [Matplotlib](https://matplotlib.org), for the plots

`trim` also needs [cutadapt](https://cutadapt.readthedocs.io), which is not
installed by default; see below.

## Installing with uv

We recommend [uv](https://docs.astral.sh/uv/). It makes a separate
environment for fastaptamer, so its packages don't clash with those of other
projects, and it fetches Python 3.13 for you if your computer has an older
one.

Install uv once. On Linux and macOS:

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
```

On Windows, in PowerShell:

```powershell
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
```

Other ways, such as `pip install uv` or Homebrew, are in the
[uv documentation](https://docs.astral.sh/uv/getting-started/installation/).

Then, in the folder where you want to work, make an environment with Python
3.13 and install fastaptamer into it:

```bash
uv venv --python 3.13
source .venv/bin/activate     # on Windows: .venv\Scripts\activate
uv pip install "fastaptamer @ git+https://github.com/ecoSPECS/fastaptamer"
```

If you only want the `fastaptamer` command and not the Python package, uv
can install it as a tool, in an environment of its own, with the command on
your `PATH`:

```bash
uv tool install "fastaptamer @ git+https://github.com/ecoSPECS/fastaptamer"
```

## Installing with pip

With pip, install into a virtual environment you made with
[venv](https://docs.python.org/3/library/venv.html) or conda:

```bash
pip install "fastaptamer @ git+https://github.com/ecoSPECS/fastaptamer"
```

## Trimming primers (optional)

{func}`fastaptamer.trim` cuts the primers off the reads with
[cutadapt](https://cutadapt.readthedocs.io), which is not installed by
default. If your reads still have their primers, install the `trim` extra
as well:

```bash
uv pip install "fastaptamer[trim] @ git+https://github.com/ecoSPECS/fastaptamer"
```

With pip, it is the same command without `uv`. cutadapt comes ready-built
for Python up to 3.13; on a newer Python, installing it may need a C
compiler.

## Checking the installation

Both the Python package and the `fastaptamer` command should now work, and
print the version:

```bash
python -c "import fastaptamer; print(fastaptamer.__version__)"
fastaptamer --version
```

## Installing for development

To work on fastaptamer itself, clone the repository and install it in
editable mode with the development tools:

```bash
git clone https://github.com/ecoSPECS/fastaptamer
cd fastaptamer
uv venv --python 3.13
source .venv/bin/activate
uv pip install -e ".[dev]"
```

The `docs` extra installs what is needed to build this documentation.
