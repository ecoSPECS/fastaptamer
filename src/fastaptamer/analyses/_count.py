# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Counting the unique sequences in a file of raw reads."""

import os
from collections import Counter

import pandas as pd

from fastaptamer._columns import LENGTH, RANK, READS, RPM, SEQUENCE
from fastaptamer.formats._reads import read_sequences

__all__ = ["count"]

# IUPAC nucleotide codes and their complements. U pairs with A; A pairs with T,
# so a complemented RNA read comes out as DNA.
_COMPLEMENT = str.maketrans(
    "ACGTURYSWKMBDHVNacgturyswkmbdhvn",
    "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn",
)


def _reverse_complement(sequence: str) -> str:
    """Return the reverse complement of ``sequence``, keeping its case."""
    return sequence.translate(_COMPLEMENT)[::-1]


def count(path: str | os.PathLike, *, reverse_complement: bool = False) -> pd.DataFrame:
    """Count the unique sequences in a FASTQ or FASTA file.

    Each unique sequence gets its number of reads, its rank by reads, and its
    reads per million (RPM). Sequences with the same number of reads share a
    rank.

    Parameters
    ----------
    path : str or pathlib.Path
        FASTQ or FASTA file, optionally gzipped.
    reverse_complement : bool, default False
        If True, count the reverse complement of each read.

    Returns
    -------
    pandas.DataFrame
        One row per unique sequence, sorted by ``reads`` descending, with the
        columns ``sequence``, ``reads``, ``rank``, ``rpm`` and ``length``.

    Raises
    ------
    fastaptamer.errors.FileFormatError
        If the file is neither FASTQ nor FASTA.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> counts = fa.count(fa.example_file("tiny.fastq"))
    >>> counts[["sequence", "reads", "rank"]]
      sequence  reads  rank
    0   ACGTAC      3     1
    1   ACGTAA      1     2
    2   TTGTAC      1     2
    """
    sequences = read_sequences(path)
    if reverse_complement:
        sequences = map(_reverse_complement, sequences)
    tally = Counter(sequences)
    ordered = sorted(tally.items(), key=lambda item: (-item[1], item[0]))

    sequence = pd.Series([seq for seq, _ in ordered], dtype="str")
    reads = pd.Series([n for _, n in ordered], dtype="int64")
    total_reads = reads.sum()
    rpm = reads / total_reads * 1_000_000 if total_reads else reads.astype("float64")
    return pd.DataFrame(
        {
            SEQUENCE: sequence,
            READS: reads,
            RANK: reads.rank(method="min", ascending=False).astype("int64"),
            RPM: rpm,
            LENGTH: sequence.str.len().astype("int64"),
        }
    )
