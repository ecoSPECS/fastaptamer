# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Reading and writing tables, in a format chosen by the file extension."""

import os
from pathlib import Path

import pandas as pd

from fastaptamer._columns import require_columns
from fastaptamer.errors import UnsupportedFormatError
from fastaptamer.formats._fasta import read_fasta, write_fasta

__all__ = ["read_counts", "read_table", "write_table"]


def read_table(path: str | os.PathLike) -> pd.DataFrame:
    r"""Read a table from a CSV, TSV, Parquet or old-format FASTA file.

    The format follows the extension: ``.csv``, ``.tsv``, ``.parquet``, or
    ``.fasta`` / ``.fa`` for the old FASTAptamer format. CSV and TSV values
    are read back at full precision, and a column of whole numbers with gaps
    comes back as nullable ``Int64``, so a table written by
    :func:`write_table` reads back unchanged. Parquet needs ``pyarrow``.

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
        If a FASTA header is not in the FASTAptamer format.
    ImportError
        If the file is Parquet and ``pyarrow`` is not installed.

    Examples
    --------
    >>> import tempfile
    >>> from pathlib import Path
    >>> import fastaptamer as fa
    >>> with tempfile.TemporaryDirectory() as folder:
    ...     path = Path(folder) / "round1.fasta"
    ...     _ = path.write_text(">1-3-750000.00\nACGTAC\n>2-1-250000.00\nTTGT\n")
    ...     table = fa.read_table(path)
    >>> table
      sequence  reads  rank       rpm  length
    0   ACGTAC      3     1  750000.0       6
    1     TTGT      1     2  250000.0       4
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


def read_counts(path: str | os.PathLike) -> pd.DataFrame:
    """Read a count table, as :func:`read_table` does, and check its columns.

    Parameters
    ----------
    path : str or os.PathLike
        CSV, TSV, Parquet or old-format FASTA file.

    Returns
    -------
    pandas.DataFrame
        The table, which has at least the columns ``sequence``, ``reads``,
        ``rank``, ``rpm`` and ``length``.

    Raises
    ------
    fastaptamer.errors.MissingColumnError
        If one of those columns is absent.
    fastaptamer.errors.UnsupportedFormatError
        If the extension is not one :func:`read_table` reads.

    Examples
    --------
    >>> import tempfile
    >>> from pathlib import Path
    >>> import fastaptamer as fa
    >>> counts = fa.count(fa.datasets.sample_fastq())
    >>> with tempfile.TemporaryDirectory() as folder:
    ...     path = Path(folder) / "round1.tsv"
    ...     fa.write_table(counts, path)
    ...     again = fa.read_counts(path)
    >>> again[["sequence", "reads", "rank"]]
      sequence  reads  rank
    0   ACGTAC      3     1
    1   ACGTAA      1     2
    2   TTGTAC      1     2
    """
    table = read_table(path)
    require_columns(
        table, ["sequence", "reads", "rank", "rpm", "length"], caller="read_counts"
    )
    return table


def write_table(table: pd.DataFrame, path: str | os.PathLike) -> None:
    """Write a table to a CSV, TSV, Parquet or old-format FASTA file.

    The format follows the extension: ``.csv``, ``.tsv``, ``.parquet``, or
    ``.fasta`` / ``.fa`` for the old FASTAptamer format, written by
    :func:`write_fasta`. CSV, TSV and Parquet keep every value at full
    precision; the index is never written. Parquet needs ``pyarrow``.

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
    >>> import tempfile
    >>> from pathlib import Path
    >>> import fastaptamer as fa
    >>> counts = fa.count(fa.datasets.sample_fastq())
    >>> with tempfile.TemporaryDirectory() as folder:
    ...     path = Path(folder) / "round1.csv"
    ...     fa.write_table(counts, path)
    ...     print(path.read_text(), end="")
    sequence,reads,rank,rpm,length
    ACGTAC,3,1,600000.0,6
    ACGTAA,1,2,200000.0,6
    TTGTAC,1,2,200000.0,6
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
