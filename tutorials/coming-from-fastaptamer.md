# Coming from FASTAptamer

If you have used the Perl scripts of [FASTAptamer](https://github.com/FASTAptamer/FASTAptamer),
this page shows where each one went and what you will notice that is
different. fastaptamer was compared with the scripts on two public
selections, and every difference found is listed on this page or in the
issues linked at the end.

## Each script and its replacement

| Perl script | Python | Command |
|---|---|---|
| `fastaptamer_count` | {func}`fastaptamer.count` | `fastaptamer count` |
| `fastaptamer_search` | {func}`fastaptamer.motif_search` | `fastaptamer motif-search` |
| `fastaptamer_cluster` | {func}`fastaptamer.cluster` | `fastaptamer cluster` |
| `fastaptamer_enrich` | {func}`fastaptamer.enrich` | `fastaptamer enrich` |

A count with the Perl script and with the command:

```bash
fastaptamer_count -i r1.fq -o r1.fa
fastaptamer count r1.fq -o r1.fasta
```

The options carry over like this:

| Perl | fastaptamer |
|---|---|
| `-i INFILE` | the input file, written without a flag |
| `-o OUTFILE` | `-o OUTFILE`; the extension (`.csv`, `.fasta`) picks the format |
| `-p PATTERN` (search) | `-p PATTERN`, or `patterns` in Python |
| `-highlight` (search) | `--highlight`, or `highlight=True` |
| `-d #` (cluster) | `--max-distance`, or `max_distance` |
| `-f #` (cluster) | `--min-reads`, or `min_reads` |
| `-c` (cluster) | `--max-clusters`, or `max_clusters` |
| `-x`, `-y`, `-z` (enrich) | the tables in order, with `--names`, or a dictionary in Python |

## What you will notice

Counting gives the same reads, ranks and rpm as `fastaptamer_count`. These
are the differences.

When sequences are tied in reads, Perl writes them in an order that changes
from run to run. fastaptamer writes them alphabetically, so the same file
gives the same table every time. The ranks are the same.

The table keeps rpm at full precision; Perl writes two decimals, and so does
{func}`fastaptamer.write_table` when it writes FASTA.

For a FASTA file with a sequence split over two lines, Perl reads exactly two
lines per record and counts the pieces as separate sequences. fastaptamer
joins the lines.

With several search patterns, Perl only finds a sequence if the patterns
occur in the order they were given. `-p GGG -p CCC` finds `GGGAAACCC` but not
`CCCAAAGGG`. fastaptamer keeps every sequence that contains all the patterns,
which is what the Perl help says it does, so it finds some sequences Perl
missed. With `highlight`, Perl marks only the first match of a pattern with
degenerate codes, and fastaptamer marks every one: for the pattern `GGRAGA`
on a sequence with two matches, Perl gives `(GGGAGA)TGGAAGA` and fastaptamer
gives `(GGGAGA)T(GGAAGA)`.

For `cluster`, Perl's `-f 10` keeps sequences with *more* than 10 reads, and
`min_reads=10` keeps 10 or more; `min_reads=11` matches `-f 10`. Perl
clusters the sequences in the order of the file, and fastaptamer sorts them
by reads and then by sequence, which can change which sequence of a tie is
the seed. With `max_clusters`, Perl drops the sequences that were not
clustered and fastaptamer keeps them with the cluster columns empty. An edit
distance of 0 is an error in Perl and works here.

For `enrich`, Perl writes one wide row per sequence for two or three rounds.
fastaptamer writes one row per sequence and round, for any number of rounds,
and the enrichment of round 2 is Perl's y/x, of round 3 its z/y. There is no
z/x column; work it out from the two rpm values. Perl divides rpm rounded to
two decimals and fastaptamer divides the unrounded values; the largest
difference was 0.06% on the first data set and 0.3% on the second, where most
sequences have very few reads. There is no rpm filter like Perl's `-f`:
filter the table afterwards.

## The full lists

[Issue #32](https://github.com/ecoSPECS/fastaptamer/issues/32) has the
comparison with the Perl scripts, and
[issue #33](https://github.com/ecoSPECS/fastaptamer/issues/33) the one with
FASTAptameR 2.0.
