<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/ecoSPECS/fastaptamer/main/assets/logo/logo-dark.svg">
    <img src="https://raw.githubusercontent.com/ecoSPECS/fastaptamer/main/assets/logo/logo.svg" alt="fastaptamer" height="72">
  </picture>
</h1>

[![CI](https://github.com/ecoSPECS/fastaptamer/actions/workflows/ci.yml/badge.svg)](https://github.com/ecoSPECS/fastaptamer/actions/workflows/ci.yml)
[![Documentation](https://readthedocs.org/projects/fastaptamer/badge/?version=latest)](https://fastaptamer.readthedocs.io/en/latest/)
[![Python](https://img.shields.io/badge/python-3.13%20%7C%203.14%20%7C%203.15-blue)](https://github.com/ecoSPECS/fastaptamer#install)
[![Licence](https://img.shields.io/badge/licence-GPL--3.0-blue)](https://github.com/ecoSPECS/fastaptamer/blob/main/LICENSE.txt)

fastaptamer is a Python package and command-line tool for analysing the
sequencing data of selection experiments such as SELEX.

It is a reimplementation of
[FASTAptamer](https://github.com/FASTAptamer/FASTAptamer) and
[FASTAptameR 2.0](https://github.com/SkylerKramer/FASTAptameR-2.0). If you
use it, please cite their papers, see [How to cite](#how-to-cite).

![Cumulative reads of rounds 3 to 6, and the read lengths and enrichment of round 6](https://raw.githubusercontent.com/ecoSPECS/fastaptamer/main/assets/readme-plots.png)

*Rounds 3 to 6 of an RNA aptamer selection against human integrin αVβ3,
public on ENA as [PRJDB9111](https://www.ebi.ac.uk/ena/browser/view/PRJDB9111),
trimmed and drawn with the plot functions of fastaptamer.*

## What it does

fastaptamer takes the reads of each round of a selection and

- trims the primers off,
- counts the unique sequences,
- searches them for motifs, IUPAC codes included,
- clusters them into families of similar sequences,
- follows each sequence from round to round, over any number of rounds,
- plots the results.

| | **fastaptamer** | FASTAptamer (Perl) | FASTAptameR 2.0 (R, web app) |
| --- | :---: | :---: | :---: |
| Trim primers | ✓ | ✗ | ✗ |
| Count | ✓ | ✓ | ✓ |
| Motif search | ✓ | ✓ | ✓ |
| Cluster | ✓ | ✓ | ✓ |
| Enrich | ✓ any number of rounds | ✓ 2-3 rounds | ✓ 2 rounds |
| Plots | ✓ | ✗ | ✓ |
| Command line | ✓ | ✓ | ✗ |
| Python | ✓ | ✗ | ✗ |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/ecoSPECS/fastaptamer/main/assets/benchmark-dark.png">
  <img src="https://raw.githubusercontent.com/ecoSPECS/fastaptamer/main/assets/benchmark.png" alt="Time for the full analysis of the FASTAptamer paper's data: fastaptamer 1.8 s, FASTAptameR 2.0 6.7 s, FASTAptamer 99 s">
</picture>

*The analysis from the FASTAptamer paper, run on its sample data. Steps and
settings are in [#34](https://github.com/ecoSPECS/fastaptamer/issues/34).*

The rest of FASTAptameR 2.0 comes next: sequence distance, translation,
motif discovery, mutation networks, tracking clusters and motifs across rounds
and more ([#24](https://github.com/ecoSPECS/fastaptamer/issues/24)).

## Install

fastaptamer needs Python 3.13 or newer and runs on Linux, macOS and Windows.

**With [uv](https://docs.astral.sh/uv/)**, which also fetches Python 3.13 if
you need it:

```bash
uv venv --python 3.13
source .venv/bin/activate
uv pip install "fastaptamer @ git+https://github.com/ecoSPECS/fastaptamer"
```

No uv yet? Install it with `curl -LsSf https://astral.sh/uv/install.sh | sh`,
or see [its install guide](https://docs.astral.sh/uv/getting-started/installation/)
for Windows.

**With pip**, in a virtual environment:

```bash
pip install "fastaptamer @ git+https://github.com/ecoSPECS/fastaptamer"
```

To cut the primers off the reads with `trim`, also install the optional
`trim` extra, which adds [cutadapt](https://cutadapt.readthedocs.io):

```bash
uv pip install "fastaptamer[trim] @ git+https://github.com/ecoSPECS/fastaptamer"
```

The [install guide](https://fastaptamer.readthedocs.io/en/latest/install.html)
has more, such as installing just the command with `uv tool install`.

## Usage

In Python, on the two small sample rounds that come with the package:

```python
import fastaptamer as fa

path1 = fa.datasets.sample_fastq(1)
path2 = fa.datasets.sample_fastq(2)
counts1 = fa.count(path1)
counts2 = fa.count(path2)

enriched = fa.enrich({"r1": counts1, "r2": counts2})
print(enriched)

ax = fa.plot_enrichment(enriched)
fa.write_table(enriched, "enriched.csv")
```

```text
  round sequence  reads  rank       rpm  enrichment  log2_enrichment
0    r1   ACGTAC      3     1  600000.0         NaN              NaN
1    r1   ACGTAA      1     2  200000.0         NaN              NaN
2    r1   TTGTAC      1     2  200000.0         NaN              NaN
3    r2   ACGTAA      3     1  600000.0    3.000000         1.584963
4    r2   ACGTAC      1     2  200000.0    0.333333        -1.584963
5    r2   GGGTAC      1     2  200000.0         NaN              NaN
```

The same on the command line, with the rounds in `r1.fastq` and `r2.fastq`:

```bash
fastaptamer count r1.fastq -o r1.csv
fastaptamer count r2.fastq -o r2.csv
fastaptamer enrich r1.csv r2.csv --names r1,r2 -o enriched.csv
```

`fastaptamer --help` lists the commands, and `fastaptamer count --help` the
options of one.

Longer walk-throughs on real data are in the
[tutorials](https://fastaptamer.readthedocs.io/en/latest/tutorials/index.html).

## Contributing

fastaptamer is open to everyone, and we'd like it to be useful to as many labs
as possible. If you use it, we'd love to hear how it went. Bug reports,
questions, ideas, fixes to the docs and pull requests are all welcome; see
[CONTRIBUTING.md](https://github.com/ecoSPECS/fastaptamer/blob/main/CONTRIBUTING.md)
for how to get started.

## How to cite

fastaptamer reimplements the methods of FASTAptamer and FASTAptameR 2.0. If
you use it, please cite:

- Alam KK, Chang JL, Burke DH. FASTAptamer: A Bioinformatic Toolkit for
  High-throughput Sequence Analysis of Combinatorial Selections. *Molecular
  Therapy - Nucleic Acids* 4, e230 (2015).
  <https://doi.org/10.1038/mtna.2015.4>
- Kramer ST, Gruenke PR, Alam KK, Xu D, Burke DH. FASTAptameR 2.0: A web tool
  for combinatorial sequence selections. *Molecular Therapy - Nucleic Acids*
  29, 862-870 (2022). <https://doi.org/10.1016/j.omtn.2022.08.030>

Licensed under GPL-3.0-only; see
[LICENSE.txt](https://github.com/ecoSPECS/fastaptamer/blob/main/LICENSE.txt),
and [NOTICE](https://github.com/ecoSPECS/fastaptamer/blob/main/NOTICE) for the
credit to FASTAptamer and FASTAptameR 2.0.
