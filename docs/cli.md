# Command line

fastaptamer comes with a command, also called `fastaptamer`, that runs the
analyses without any Python: from a terminal, a shell script or a workflow
manager such as Snakemake or Nextflow. Each analysis is a sub-command. Counting
two rounds and comparing them looks like this:

```bash
fastaptamer count round1.fastq.gz -o r1.csv
fastaptamer count round2.fastq.gz -o r2.csv
fastaptamer enrich r1.csv r2.csv --names r1,r2 -o enriched.csv
```

## How the commands work

**Input.** `trim` and `count` take a file of reads, FASTQ or FASTA, gzipped
or not. The other commands take a table that fastaptamer wrote, as CSV or
FASTA.

**Output.** Each command writes its result to the file given with `-o`, and
the extension decides the format: `.csv` for CSV, `.fasta` or `.fa` for
FASTA. `trim` is the one exception: without `-o` it writes the trimmed reads
next to the input, and it prints the name of the file it wrote.

**Options.** Each command calls the Python function of the same name, and
each option is one of that function's parameters, written with dashes:
`--min-reads` is `min_reads`. An option you leave out keeps the function's
default. The [API reference](api.rst) describes every parameter in detail.

**Errors.** If something goes wrong, for example a file that is not FASTQ or
FASTA, the command prints one line starting with `Error:` and exits with
status 1, so a script or workflow stops there.

## Help

`fastaptamer --help` lists the commands, and `fastaptamer <command> --help`
shows the options of one. Their output is below.

```{command-output} fastaptamer --help
```

## trim

Cuts the primers off every read. It needs the `trim` extra, see
[Install](install.md). In Python: {func}`fastaptamer.trim`.

```{command-output} fastaptamer trim --help
```

## count

Counts how often each unique sequence was read. In Python:
{func}`fastaptamer.count`.

```{command-output} fastaptamer count --help
```

## cluster

Groups the sequences of a count table into clusters of similar sequences.
In Python: {func}`fastaptamer.cluster`.

```{command-output} fastaptamer cluster --help
```

## motif-search

Keeps the rows of a table whose sequence contains the patterns. Give
several patterns by repeating `-p` or with commas: `-p GGGAGG,TTTT`. In
Python: {func}`fastaptamer.motif_search`.

```{command-output} fastaptamer motif-search --help
```

## enrich

Compares each round with the round before it. Give the tables in the order
of selection, and one name for each with `--names`. In Python:
{func}`fastaptamer.enrich`.

```{command-output} fastaptamer enrich --help
```
