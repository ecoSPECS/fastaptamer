# Differences from FASTAptamer

This page lists where fastaptamer gives a different answer from the Perl
FASTAptamer scripts (v1.0.16), or the same answer in a different shape. Where
the Perl scripts disagree with the method they describe, fastaptamer follows
the method.

## How this was checked

`tools/compare_perl.py` runs the Perl scripts and fastaptamer on the same data
and compares every row:

```bash
python tools/compare_perl.py --cache ~/.cache/fastaptamer-crosscheck
```

The data are four rounds of one selection, DRR201870 to DRR201873, which the
script downloads from ENA and trims once with `fa.trim`. Perl's
`fastaptamer_count` and `fa.count` both count the trimmed reads. The other
Perl scripts read count tables in FASTA, so our count tables are written with
`fa.write_table` and both tools get those files: they see the same sequences in
the same order. The rows that differ end up as CSV files in the `reports`
folder of the cache.

On this data:

- count: all 222,194 rows agree on reads, rank and rpm (ours rounded to two
  decimals, as Perl writes it).
- search: the single patterns `GGGAGA`, `GGRAGA` and `CGNNCG` give the same
  sequences. The two patterns `GGGAGA` and `GCGCAC` together give 1,101
  sequences in fastaptamer and none in Perl; see below.
- cluster (`-d 7 -f 19` against `max_distance=7, min_reads=20`): all 1,261
  sequences get the same cluster, rank in cluster and seed distance.
- enrich (DRR201870, DRR201871, DRR201872): all 202,230 rows agree.

## count

### Tied sequences are in alphabetical order

Sequences with the same number of reads share a rank in both tools. Perl
writes them in the order of its hash table, which changes from one run to the
next, so two runs on the same file can give files that differ. fastaptamer
puts them in alphabetical order. For the reads `CCC`, `AAA`, `CCC`, `AAA`,
`GGG`:

```
fastaptamer      Perl (one run)   Perl (another run)
1  AAA  2        1  CCC  2        1  AAA  2
1  CCC  2        1  AAA  2        1  CCC  2
3  GGG  1        3  GGG  1        3  GGG  1
```

The order matters for clustering, see "Tied sequences" under cluster.

### rpm is not rounded in the table

Perl writes rpm with two decimals. `fa.count` keeps it at full precision, and
only `fa.write_table` rounds it to two decimals when writing FASTA. One read
out of three is 333333.33 in Perl's file and 333333.333... in the table.

### FASTA sequences may span several lines

Perl's count reads a FASTA file two lines at a time, a header and a sequence.
A sequence written over several lines is counted wrongly: the second line of
the sequence is taken as a header and the next header as a sequence. fastaptamer
reads FASTA with dnaio, which joins the lines.

```
>a
ACGT
ACGT
>b
ACGTACGT
```

fastaptamer counts `ACGTACGT` twice. Perl counts `ACGT`, `>b` and an empty
sequence once each, and warns.

## search

### Several patterns are found in any order

The Perl help says `-p ATTGCC -p TGGCAT` finds sequences containing both
patterns. It only finds them when the second pattern comes after the first
one: each pattern is matched with `m//g` on the same string, so the search for
the second pattern starts where the first match ended
(`fastaptamer_search`, line 179). The same goes for patterns that overlap.
`fa.motif_search` looks for each pattern in the whole sequence.

```
sequence     -p GGG -p CCC   -p CCC -p GGG   fa.motif_search(t, ["GGG", "CCC"])
GGGAAACCC    found           not found       found
CCCAAAGGG    not found       found           found
GGGAAA       -p GGGA -p GAAA: not found      ["GGGA", "GAAA"]: found
```

In DRR201873, `GCGCAC` mostly comes before `GGGAGA`, so `-p GGGAGA -p GCGCAC`
finds nothing in Perl and 1,101 sequences in fastaptamer.

### Highlighting marks every match

With `-highlight`, Perl puts parentheses around the text of the first match
and around other places with that same text (`fastaptamer_search`, line 181).
Other matches of a degenerate pattern are not marked. `highlight=True` marks
every match. With the pattern `GGRAGA`:

```
Perl          (GGGAGA)TGGAAGA
fastaptamer   (GGGAGA)T(GGAAGA)
```

## cluster

### The read filter keeps "at least", not "more than"

Perl's `-f 10` clusters the sequences with more than 10 reads
(`fastaptamer_cluster`, line 130). `min_reads=10` keeps those with 10 or more.
A sequence with exactly 10 reads is left out by Perl and clustered by
fastaptamer; `min_reads=11` matches `-f 10`.

### Tied sequences

Perl takes the sequences in the order of its input file, and fastaptamer takes
them by reads, ties in alphabetical order. When two tied sequences could both
be a seed, the order decides which one is, and that can move other sequences.
With a distance of 1 and the reads below, `AAAA` and `AATT` are 2 apart and
`AAAT` is 1 from each:

```
sequence  reads   fastaptamer          Perl, AATT first in the file
AAAA      5       cluster 1, seed      cluster 2, seed
AATT      5       cluster 2, seed      cluster 1, seed
AAAT      1       cluster 1, 1 away    cluster 1, 1 away
```

Since Perl's count writes ties in a different order on each run (see count),
clustering its output can change from run to run. In the check both tools
cluster the same file, so the order is the same. Clustering Perl's own count
file of DRR201873 with `-d 7 -f 19` instead, in one run, gave 77 of 316
sequences a different cluster number than fastaptamer.

### Sequences left over by max_clusters are kept

When Perl stops after `-c N` clusters, the sequences not yet in a cluster are
not written (`fastaptamer_cluster`, line 208). With `max_clusters`, fastaptamer
keeps them at the end of the table with the cluster columns empty, so the
result has every sequence that passed `min_reads`. With `-d 2 -c 1`
(`max_distance=2, max_clusters=1`), written as
`cluster-rank_in_cluster-seed_distance`:

```
sequence             reads   Perl       fastaptamer
AAAAAAAAAAAAAAAAAA   250     1-1-0      1-1-0
CAAAAAAAAAAAAAAAAA   240     1-2-1      1-2-1
GAAAAAAAAAAAAAAAAA   235     1-3-1      1-3-1
TAAAAAAAAAAAAAAAAA   200     1-4-1      1-4-1
CCCCCCCCCAAAAAAAAA    75     (missing)  NA-NA-NA
```

### A distance of 0 works

Perl stops with "No edit distance specified" for `-d 0`, because 0 counts as
no value (`fastaptamer_cluster`, line 106). `max_distance=0` puts each
sequence in a cluster of its own.

## enrich

### One row per sequence and round

Perl writes one row per sequence, with the rank, reads and rpm of each round
side by side, in hash table order, and takes two or three rounds. `fa.enrich`
takes any number of rounds and writes one row per sequence and round, rounds in
the order given. A round's `enrichment` is its rpm over the rpm in the round
before, which is Perl's `y/x` for the second round and `z/y` for the third.

```
Perl
Sequence  ...  RPM (x)  ...  RPM (y)  ...  RPM (z)  Enrichment (y/x)  Enrichment (z/y)  Enrichment (z/x)
ACGT           10            20            80       2                 4                 8

fastaptamer
round  sequence  rpm  enrichment
x      ACGT      10   NaN
y      ACGT      20   2.0
z      ACGT      80   4.0
```

### No last-over-first column

Perl's three-round output has `Enrichment (z/x)`, the last round over the
first. `fa.enrich` only compares neighbouring rounds. In the example above,
z/x is 80 / 10 = 8; it can be worked out from the `rpm` column of the two
rounds.

### Enrichment uses the unrounded rpm

Perl reads rpm from count files, where it has two decimals, so its ratios carry
that rounding. Given count tables, `fa.enrich` uses rpm at full precision. One
read out of 300,000 and then one out of 700,000 is 3.33 and 1.43 rpm in Perl's
files. Perl gives 1.43 / 3.33 = 0.4294; fastaptamer gives 3 / 7 = 0.4286. On
DRR201870 to DRR201872 the largest difference is 0.06%. Reading the count files
back with `fa.read_table` gives Perl's values.

### No rpm filter

Perl's `-f F` keeps a sequence when its rpm summed over the rounds is at least
F. `fa.enrich` keeps every sequence; filter the table afterwards, for example
with `enriched.groupby("sequence")["rpm"].transform("sum") >= F`.

## FASTAptameR 2.0

Not checked yet; see #33.
