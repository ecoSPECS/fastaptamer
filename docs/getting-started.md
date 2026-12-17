---
file_format: mystnb
kernelspec:
  name: python3
---

# Getting started

This page walks through a whole analysis in Python, one step at a time, and
explains what each table holds. It assumes you know some Python; if you are
new to it, the [Python tutorial](https://docs.python.org/3/tutorial/) is a
good place to start. Every table fastaptamer returns is a
{class}`pandas.DataFrame`, so a little pandas helps too;
[10 minutes to pandas](https://pandas.pydata.org/docs/user_guide/10min.html)
covers what you need. The same steps on the command line are at the end of
the page.

Every example on this page runs as shown, and its output is printed below it.

## The example data

fastaptamer comes with two tiny rounds of a selection, five reads each, so
the tables here fit on the screen. {func}`fastaptamer.datasets.sample_fastq`
gives the path of each file:

```{code-cell} ipython3
import fastaptamer as fa

path1 = fa.datasets.sample_fastq(1)
path2 = fa.datasets.sample_fastq(2)
```

With your own data, use the path of your FASTQ or FASTA file instead, for
example `"round1.fastq.gz"`. Gzipped files are read as they are.

## Counting a round

After a round of selection the pool is sequenced, and the sequencer reads
each molecule it picks up. Sequences the selection favours are read many
times, others once. {func}`fastaptamer.count` turns a file of reads into a
*count table*, with one row per unique sequence, most-read first:

```{code-cell} ipython3
counts1 = fa.count(path1)
counts1
```

- `reads` is how many times the sequence was read.
- `rank` is its place in the round, 1 for the most-read. Sequences with the
  same number of reads share a rank.
- `rpm` is reads per million: its reads divided by all reads of the round,
  times 1,000,000. Rounds are rarely sequenced to the same depth, so rpm,
  not reads, is what you compare between rounds.

If your reads are the reverse complement of the sequences you want, pass
`reverse_complement=True`.

## Comparing rounds

A selection keeps the sequences that bind and amplifies them, so from round
to round they make up more of the pool. {func}`fastaptamer.enrich` compares
each round with the round before it. It takes the rounds as a dictionary of
name to count table, in the order they were selected:

```{code-cell} ipython3
counts2 = fa.count(path2)
enriched = fa.enrich({"r1": counts1, "r2": counts2})
enriched
```

The result has one row per sequence and round, with the columns of the count
tables and two more:

- `enrichment` is the sequence's rpm in this round divided by its rpm in the
  round before. 3 means it went up threefold, 0.33 that it fell to a third.
  It is missing (NaN) in the first round, and for a sequence that was not in
  the round before.
- `log2_enrichment` is the same on a log2 scale: 0 is no change, 1 doubled,
  -1 halved.

Since the table is a DataFrame, pandas does the rest. The sequences of round
2 that went up, most enriched first:

```{code-cell} ipython3
up = enriched[(enriched["round"] == "r2") & (enriched["enrichment"] > 1)]
up.sort_values("enrichment", ascending=False)
```

## Plotting

Each plot function takes a table, draws it on a matplotlib axes and returns
the axes, so you can add a title or draw several tables on one plot. The
share of all reads held by the most-read sequences of each round:

```{code-cell} ipython3
ax = fa.plot_cumulative_reads(counts1, label="r1")
ax = fa.plot_cumulative_reads(counts2, ax=ax, label="r2")
legend = ax.legend()
```

The [API reference](api.rst) lists all five plots: three for count tables
and two for enrichment tables.

## Searching for motifs

A motif is a short stretch of sequence that many binders share.
{func}`fastaptamer.motif_search` keeps the rows whose sequence contains a
pattern. Patterns may use the nucleotide codes, such as `Y` for C or T:

```{code-cell} ipython3
fa.motif_search(counts1, "GTAY")
```

Give several patterns as a list; `match="any"` keeps the sequences with at
least one of them.

## Clustering

During a selection, sequences pick up a few mutations, so one good binder
often comes with many close relatives. {func}`fastaptamer.cluster` groups
them: the most-read sequence is the *seed* of the first cluster, every
sequence within `max_distance` edits of it joins it, and the most-read
sequence left over starts the next cluster.

```{code-cell} ipython3
fa.cluster(counts1, max_distance=1, min_reads=1)
```

- `cluster` is the cluster number, from 1.
- `rank_in_cluster` is 1 for the seed, then the other members, most-read
  first.
- `seed_distance` is the number of edits from the seed.

The defaults, `max_distance=7` and `min_reads=10`, are meant for a full round;
the example above lowers them to fit five reads.

## Saving and reading tables

{func}`fastaptamer.write_table` writes a table to CSV, or to FASTA with the
numbers in each header line as FASTAptamer does. The extension picks the
format, and {func}`fastaptamer.read_table` reads either back:

```python
fa.write_table(counts1, "r1.csv")
counts1 = fa.read_table("r1.csv")
```

## Starting from raw reads

Reads straight from the sequencer still carry the constant regions, the
primers on both sides of the random region. {func}`fastaptamer.trim` cuts
them off with cutadapt and writes the trimmed reads to a new file, whose
path you pass to `count`. Reads without both primers are dropped. It needs
the `trim` extra, see [Install](install.md).

```python
trimmed = fa.trim("round1.fastq.gz", five_prime="TAATACG", three_prime="TATGTG")
counts1 = fa.count(trimmed)
```

## On the command line

Every step is also a `fastaptamer` command. A command reads its input from
files and writes its result to the file given with `-o`. The analysis above,
on files `r1.fastq` and `r2.fastq`:

```bash
fastaptamer count r1.fastq -o r1.csv
fastaptamer count r2.fastq -o r2.csv
fastaptamer enrich r1.csv r2.csv --names r1,r2 -o enriched.csv
fastaptamer motif-search r1.csv -p GTAY -o motifs.csv
fastaptamer cluster r1.csv --max-distance 1 --min-reads 1 -o clusters.csv
```

The [command line page](cli.md) lists every command and option.

## Next steps

- The [API reference](api.rst) has every function, with all its options and
  an example.
- The [command line page](cli.md) has the help of every command.
