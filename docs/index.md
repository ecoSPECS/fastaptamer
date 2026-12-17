---
file_format: mystnb
kernelspec:
  name: python3
html_theme.sidebar_secondary.remove: true
---

# fastaptamer

```{raw} html
<div class="fa-hero">
  <img src="_static/logo/logo.svg" class="only-light" alt="fastaptamer">
  <img src="_static/logo/logo-dark.svg" class="only-dark" alt="fastaptamer">
  <p>Sequence analysis for SELEX</p>
</div>
```

fastaptamer is for anyone who has sequenced the pool of a selection after each
round and wants to know which sequences are there, how they are related and
which ones the selection favours. Every result is a pandas DataFrame, so it can
be filtered, sorted or saved with the pandas you already know.

## Install

`````{tab-set}
````{tab-item} uv
:sync: uv

[uv](https://docs.astral.sh/uv/) makes an environment of its own and fetches
Python 3.13 if you need it. Skip the steps you have already done.

**1. Install uv**, once. On Linux and macOS:

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
```

**2. Make an environment** with Python 3.13 in the folder you work in, and
activate it:

```bash
uv venv --python 3.13
source .venv/bin/activate
```

**3. Install fastaptamer:**

```bash
uv pip install "fastaptamer @ git+https://github.com/ecoSPECS/fastaptamer"
```
````

````{tab-item} pip
:sync: pip

In a virtual environment of your own, with Python 3.13 or newer:

```bash
pip install "fastaptamer @ git+https://github.com/ecoSPECS/fastaptamer"
```
````
`````

To trim primers, add the optional `trim` extra; this, Windows, the command
line on its own and development installs are on the [install page](install.md).

## A first look

Count two rounds and see which sequences went up. This runs on the two small
sample rounds that come with fastaptamer; with your own data, pass the path of
your FASTQ or FASTA file instead.

```{code-cell} ipython3
import fastaptamer as fa

round1 = fa.count(fa.datasets.sample_fastq(1))
round2 = fa.count(fa.datasets.sample_fastq(2))
enriched = fa.enrich({"r1": round1, "r2": round2})

enriched.sort_values("enrichment", ascending=False).head(3)
```

`enrichment` is a sequence's rpm in a round divided by its rpm in the round
before: ACGTAA went up threefold from r1 to r2.

The same on the command line:

```bash
fastaptamer count round1.fastq.gz -o r1.csv
fastaptamer count round2.fastq.gz -o r2.csv
fastaptamer enrich r1.csv r2.csv --names r1,r2 -o enriched.csv
```

`enriched.csv` then holds the same table.

## Where to go next

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} Getting started
:link: getting-started
:link-type: doc

A whole analysis on a small example, one step at a time, with what each
table means.
:::

:::{grid-item-card} Tutorials
:link: tutorials/index
:link-type: doc

Four full rounds of a real selection, from raw reads to enriched sequences,
clusters and motifs.
:::

:::{grid-item-card} Install
:link: install
:link-type: doc

What fastaptamer needs, and how to install it with uv or pip.
:::

:::{grid-item-card} Command line
:link: cli
:link-type: doc

Every `fastaptamer` command and its options.
:::

:::{grid-item-card} API reference
:link: api
:link-type: doc

Every function, its parameters and an example.
:::
::::

## Plots

```{figure} ../assets/readme-plots.png
:alt: Cumulative reads of rounds 3 to 6, and the read lengths and enrichment of round 6
:width: 90%

Rounds 3 to 6 of an RNA aptamer selection against human integrin αVβ3, public
on ENA as [PRJDB9111](https://www.ebi.ac.uk/ena/browser/view/PRJDB9111),
trimmed and drawn with the plot functions of fastaptamer.
```

## Citing

fastaptamer reimplements [FASTAptamer](https://github.com/FASTAptamer/FASTAptamer)
and [FASTAptameR 2.0](https://github.com/SkylerKramer/FASTAptameR-2.0). If you
use it, please cite their papers: Alam, Chang & Burke (2015),
<https://doi.org/10.1038/mtna.2015.4>, and Kramer et al. (2022),
<https://doi.org/10.1016/j.omtn.2022.08.030>.

```{toctree}
:hidden:
:maxdepth: 1

install
getting-started
tutorials/index
cli
api
contributing
```
