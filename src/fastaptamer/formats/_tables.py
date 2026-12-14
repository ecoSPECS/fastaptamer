# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Reading and writing tables, in a format chosen by the file extension."""

import os
from pathlib import Path

import pandas as pd

from fastaptamer.errors import UnsupportedFormatError
from fastaptamer.formats._fasta import read_fasta, write_fasta

__all__ = ["read_table", "write_table"]


def read_table(path: str | os.PathLike) -> pd.DataFrame:
    """Read a table from a CSV, TSV, Parquet or FASTA file.

    The format follows the extension: ``.csv``, ``.tsv``, ``.parquet``, or
    ``.fasta`` / ``.fa`` for a count or cluster table stored as FASTA with the
    counts in each header line, ``>rank-reads-rpm`` or
    ``>rank-reads-rpm-cluster-rank_in_cluster-seed_distance``, with ``NC`` for
    a missing value. CSV and TSV values are read back at full precision, and
    a column of whole numbers with gaps comes back as nullable ``Int64``, so a
    table written by :func:`write_table` reads back unchanged. Parquet needs
    ``pyarrow``.

    Parameters
    ----------
    path : str or os.PathLike
        File to read.

    Returns
    -------
    pandas.DataFrame
        The table, with a default index.

    Raises
    ------
    fastaptamer.errors.UnsupportedFormatError
        If the extension is none of the above.
    fastaptamer.errors.FileFormatError
        If a FASTA header is not ``>rank-reads-rpm`` or
        ``>rank-reads-rpm-cluster-rank_in_cluster-seed_distance``.
    ImportError
        If the file is Parquet and ``pyarrow`` is not installed.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> counts = fa.count(fa.datasets.sample_fastq())
    >>> fa.write_table(counts, "round1_counts.csv")  # doctest: +SKIP
    >>> fa.read_table("round1_counts.csv")  # doctest: +SKIP
      sequence  reads  rank       rpm  length
    0   ACGTAC      3     1  600000.0       6
    1   ACGTAA      1     2  200000.0       6
    2   TTGTAC      1     2  200000.0       6
    """
    extension = Path(path).suffix.lower()
    if extension in (".csv", ".tsv"):
        separator = "," if extension == ".csv" else "\t"
        # From pandas 3.1 every float is parsed with the round-trip converter,
        # so rpm reads back exactly as written; the old float_precision
        # argument is deprecated.
        table = pd.read_csv(path, sep=separator)
        # A nullable integer column, such as cluster with NC rows, is written
        # as "1" and "" and so is read as float64. Read the columns with gaps
        # again with nullable dtypes, which keep whole numbers apart from
        # decimals, and take back the ones that come out Int64.
        gapped = [
            name
            for name, column in table.items()
            if column.dtype == "float64"
            and column.isna().any()
            and column.notna().any()
        ]
        if gapped:
            nullable = pd.read_csv(
                path, sep=separator, usecols=gapped, dtype_backend="numpy_nullable"
            )
            for name in gapped:
                if nullable[name].dtype == "Int64":
                    table[name] = nullable[name]
        return table
    if extension == ".parquet":
        return pd.read_parquet(path, engine="pyarrow")
    if extension in (".fasta", ".fa"):
        return read_fasta(path)
    raise UnsupportedFormatError(
        f"Cannot read {os.fspath(path)}: the extension {extension or '(none)'!r} "
        "is not one of .csv, .tsv, .parquet, .fasta or .fa."
    )


def write_table(table: pd.DataFrame, path: str | os.PathLike) -> None:
    """Write a table to a CSV, TSV, Parquet or FASTA file.

    The format follows the extension: ``.csv``, ``.tsv``, ``.parquet``, or
    ``.fasta`` / ``.fa`` for FASTA with the counts in each header line,
    written by :func:`write_fasta`. CSV, TSV and Parquet keep every value at
    full precision; the index is never written. Parquet needs ``pyarrow``.

    Parameters
    ----------
    table : pandas.DataFrame
        Table to write.
    path : str or os.PathLike
        File to write. An existing file is replaced.

    Raises
    ------
    fastaptamer.errors.UnsupportedFormatError
        If the extension is none of the above.
    fastaptamer.errors.MissingColumnError
        If the file is FASTA and the table lacks a column the header needs.
    ImportError
        If the file is Parquet and ``pyarrow`` is not installed.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> counts = fa.count(fa.datasets.sample_fastq())
    >>> fa.write_table(counts, "round1_counts.csv")  # doctest: +SKIP
    >>> fa.read_table("round1_counts.csv")  # doctest: +SKIP
      sequence  reads  rank       rpm  length
    0   ACGTAC      3     1  600000.0       6
    1   ACGTAA      1     2  200000.0       6
    2   TTGTAC      1     2  200000.0       6
    """
    extension = Path(path).suffix.lower()
    if extension == ".csv":
        table.to_csv(path, index=False)
    elif extension == ".tsv":
        table.to_csv(path, sep="\t", index=False)
    elif extension == ".parquet":
        table.to_parquet(path, engine="pyarrow", index=False)
    elif extension in (".fasta", ".fa"):
        write_fasta(table, path)
    else:
        raise UnsupportedFormatError(
            f"Cannot write {os.fspath(path)}: the extension "
            f"{extension or '(none)'!r} is not one of .csv, .tsv, .parquet, "
            ".fasta or .fa."
        )
