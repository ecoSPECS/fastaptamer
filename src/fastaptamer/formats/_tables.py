# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Reading and writing tables as CSV or FASTA files."""

import os
import re
from pathlib import Path

import pandas as pd

from fastaptamer._validation import require_columns
from fastaptamer.errors import FileFormatError, UnsupportedFormatError

__all__ = ["read_table", "write_table"]


def _read_fasta(path: str | os.PathLike) -> pd.DataFrame:
    """Read a count or cluster table from FASTA with the numbers in each header."""
    cluster_names = ["cluster", "rank_in_cluster", "seed_distance"]
    # A rank may carry a suffix such as 2(2) to tell tied sequences apart.
    rank_pattern = re.compile(r"(\d+)(?:\(\d+\))?")
    records: list[dict] = []
    with open(path, encoding="utf-8") as handle:
        for number, line in enumerate(handle, start=1):
            line = line.rstrip("\r\n")
            where = f"{os.fspath(path)}, line {number}"
            if not line.startswith(">"):
                if not records:
                    raise FileFormatError(
                        f"{where}: expected a header line starting with '>', "
                        f"found {line!r}."
                    )
                records[-1]["sequence"] += line
                continue
            fields = line[1:].split("-")
            rank = rank_pattern.fullmatch(fields[0])
            try:
                if rank is None or len(fields) not in (3, 6):
                    raise ValueError
                record = {
                    "sequence": "",
                    "reads": int(fields[1]),
                    "rank": int(rank.group(1)),
                    "rpm": float(fields[2]),
                }
                for name, field in zip(cluster_names, fields[3:], strict=False):
                    record[name] = None if field == "NC" else int(field)
            except ValueError:
                raise FileFormatError(
                    f"{where}: expected a header >rank-reads-rpm or "
                    ">rank-reads-rpm-cluster-rank_in_cluster-seed_distance, "
                    f"found {line!r}. A file of raw reads is counted with fa.count."
                ) from None
            if records and record.keys() != records[0].keys():
                kind = "cluster" if "cluster" in records[0] else "count"
                raise FileFormatError(
                    f"{where}: expected a {kind} header like the one on line 1, "
                    f"found {line!r}. A file holds one kind of table, count or "
                    "cluster."
                )
            records.append(record)

    dtypes = {"sequence": "str", "reads": "int64", "rank": "int64", "rpm": "float64"}
    if records and "cluster" in records[0]:
        dtypes |= dict.fromkeys(cluster_names, "Int64")
    table = pd.DataFrame(records, columns=list(dtypes))
    table.insert(4, "length", table["sequence"].str.len())
    return table.astype(dtypes | {"length": "int64"})


def _write_fasta(table: pd.DataFrame, path: str | os.PathLike) -> None:
    """Write a count or cluster table as FASTA with the numbers in each header."""
    required = ["sequence", "reads", "rank", "rpm"]
    if "cluster" in table.columns:
        required += ["cluster", "rank_in_cluster", "seed_distance"]
    require_columns(table, required, caller="write_table")

    columns = [table[name].tolist() for name in required]
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for sequence, reads, rank, rpm, *cluster in zip(*columns, strict=True):
            header = f">{rank}-{reads}-{rpm:.2f}"
            header += "".join(f"-{'NC' if pd.isna(v) else v}" for v in cluster)
            handle.write(f"{header}\n{sequence}\n")


def read_table(path: str | os.PathLike) -> pd.DataFrame:
    """Read a table from a CSV or FASTA file.

    The format follows the extension:

    - ``.csv``: a table as written by :func:`write_table`.
    - ``.fasta`` / ``.fa``: a count or cluster table with the numbers in each
      header line.

    A count table in FASTA has a header ``>rank-reads-rpm`` before each
    sequence::

        >1-3-600000.00
        ACGTAC
        >2-1-200000.00
        ACGTAA
        >2-1-200000.00
        TTGTAC

    A cluster table has the header
    ``>rank-reads-rpm-cluster-rank_in_cluster-seed_distance``, with ``NC``
    for "not in a cluster".

    Parameters
    ----------
    path : str or os.PathLike
        File to read.

    Returns
    -------
    pandas.DataFrame
        The table.

    Raises
    ------
    fastaptamer.errors.UnsupportedFormatError
        If the extension is not ``.csv``, ``.fasta`` or ``.fa``.
    fastaptamer.errors.FileFormatError
        If a FASTA file does not have these headers.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> fa.read_table("round1_counts.csv")  # doctest: +SKIP
      sequence  reads  rank       rpm  length
    0   ACGTAC      3     1  600000.0       6
    1   ACGTAA      1     2  200000.0       6
    2   TTGTAC      1     2  200000.0       6
    """
    extension = Path(path).suffix.lower()
    if extension in (".fasta", ".fa"):
        return _read_fasta(path)
    if extension != ".csv":
        raise UnsupportedFormatError(
            f"Cannot read {os.fspath(path)}: expected the extension .csv, .fasta "
            f"or .fa, found {extension or '(none)'!r}."
        )
    # From pandas 3.1 every float is parsed with the round-trip converter, so
    # rpm reads back exactly as written.
    table = pd.read_csv(path)
    # A whole-number column with gaps, such as cluster with unclustered rows,
    # is written as "1" and "" and so is read as float64. Read the columns
    # with gaps again with nullable dtypes, which keep whole numbers apart
    # from decimals, and take back the ones that come out Int64.
    gapped = [
        name
        for name, column in table.items()
        if column.dtype == "float64" and column.isna().any() and column.notna().any()
    ]
    if gapped:
        nullable = pd.read_csv(path, usecols=gapped, dtype_backend="numpy_nullable")
        for name in gapped:
            if nullable[name].dtype == "Int64":
                table[name] = nullable[name]
    return table


def write_table(table: pd.DataFrame, path: str | os.PathLike) -> None:
    """Write a table to a CSV or FASTA file.

    The format follows the extension:

    - ``.csv``: every value at full precision; the index is not written.
    - ``.fasta`` / ``.fa``: each sequence after a header line with its
      numbers, as described in :func:`read_table`, with ``rpm`` rounded to
      two decimals. The table needs the columns ``sequence``, ``reads``,
      ``rank`` and ``rpm``.

    Parameters
    ----------
    table : pandas.DataFrame
        Table to write.
    path : str or os.PathLike
        File to write. An existing file is replaced.

    Raises
    ------
    fastaptamer.errors.UnsupportedFormatError
        If the extension is not ``.csv``, ``.fasta`` or ``.fa``.
    fastaptamer.errors.MissingColumnError
        If the file is FASTA and the table lacks a column the header needs.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> path = fa.datasets.sample_fastq()
    >>> counts = fa.count(path)
    >>> fa.write_table(counts, "round1_counts.csv")  # doctest: +SKIP
    >>> fa.write_table(counts, "round1_counts.fasta")  # doctest: +SKIP
    """
    extension = Path(path).suffix.lower()
    if extension == ".csv":
        table.to_csv(path, index=False)
    elif extension in (".fasta", ".fa"):
        _write_fasta(table, path)
    else:
        raise UnsupportedFormatError(
            f"Cannot write {os.fspath(path)}: expected the extension .csv, .fasta "
            f"or .fa, found {extension or '(none)'!r}."
        )
