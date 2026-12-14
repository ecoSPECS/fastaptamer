# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Counting the unique sequences in a file of raw reads."""

import os
from collections import Counter

import pandas as pd

from fastaptamer.formats._reads import read_sequences

__all__ = ["count"]


def count(path: str | os.PathLike, *, reverse_complement: bool = False) -> pd.DataFrame:
    """Count the unique sequences in a FASTQ or FASTA file.

    The result has one row per unique sequence, most-read first, with the
    columns:

    - ``sequence``: the sequence.
    - ``reads``: how many times it occurs in the file.
    - ``rank``: its position by reads, 1 for the most-read. Sequences with the
      same number of reads share a rank (1, 2, 2, 4).
    - ``rpm``: reads per million, ``reads / total reads * 1,000,000``, which
      lets rounds sequenced to different depths be compared.
    - ``length``: the number of letters in the sequence.

    Parameters
    ----------
    path : str or pathlib.Path
        FASTQ or FASTA file, optionally gzipped.
    reverse_complement : bool, default False
        If True, count the reverse complement of each read.

    Returns
    -------
    pandas.DataFrame
        The count table.

    Raises
    ------
    fastaptamer.errors.FileFormatError
        If the file is neither FASTQ nor FASTA.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> path = fa.datasets.sample_fastq()
    >>> counts = fa.count(path)
    >>> counts[["sequence", "reads", "rank"]]
      sequence  reads  rank
    0   ACGTAC      3     1
    1   ACGTAA      1     2
    2   TTGTAC      1     2
    """
    sequences = read_sequences(path)
    if reverse_complement:
        # IUPAC nucleotide codes and their complements. U pairs with A; A pairs
        # with T, so a complemented RNA read comes out as DNA.
        complement = str.maketrans(
            "ACGTURYSWKMBDHVNacgturyswkmbdhvn",
            "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn",
        )
        sequences = (seq.translate(complement)[::-1] for seq in sequences)
    tally = Counter(sequences)
    ordered = sorted(tally.items(), key=lambda item: (-item[1], item[0]))

    table = pd.DataFrame(ordered, columns=["sequence", "reads"]).astype(
        {"sequence": "str", "reads": "int64"}
    )
    table["rank"] = table["reads"].rank(method="min", ascending=False).astype("int64")
    table["rpm"] = table["reads"] / table["reads"].sum() * 1_000_000
    table["length"] = table["sequence"].str.len()
    return table
