# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Count and cluster tables stored as FASTA, with the counts in each header.

A count table is stored as FASTA with the header line ``>rank-reads-rpm``
before each sequence. A cluster table has the header
``>rank-reads-rpm-cluster-rank_in_cluster-seed_distance``, with ``NC`` for a
missing value.
"""

import os
import re

import pandas as pd

from fastaptamer._columns import require_columns
from fastaptamer.errors import FileFormatError

__all__ = ["read_fasta", "write_fasta"]


def read_fasta(path: str | os.PathLike) -> pd.DataFrame:
    """Read a count or cluster table from FASTA with the counts in each header.

    Each header is ``>rank-reads-rpm`` for a count table, or
    ``>rank-reads-rpm-cluster-rank_in_cluster-seed_distance`` for a cluster
    table. ``rpm`` is taken as written in the header and ``length`` is computed
    from the sequence. A ``(n)`` suffix on the rank, which tells apart
    sequences sharing a rank, is ignored. Cluster columns are read as dtype
    ``Int64``, with ``NC`` as a missing value.

    Parameters
    ----------
    path : str or os.PathLike
        FASTA file with these headers, such as one written by
        :func:`write_fasta`.

    Returns
    -------
    pandas.DataFrame
        The columns ``sequence``, ``reads``, ``rank``, ``rpm`` and ``length``,
        followed by ``cluster``, ``rank_in_cluster`` and ``seed_distance`` if
        the headers carry them.

    Raises
    ------
    fastaptamer.errors.FileFormatError
        If a header has neither three nor six valid fields, if the headers mix
        the two forms, or if a sequence comes before the first header. The
        message names the file and line.
    """
    rank_pattern = re.compile(r"(\d+)(?:\(\d+\))?")
    headers: list[list[int | float | None]] = []
    sequences: list[str] = []
    with open(path, encoding="utf-8") as handle:
        for number, line in enumerate(handle, start=1):
            line = line.rstrip("\r\n")
            if not line.startswith(">"):
                if not headers:
                    raise FileFormatError(
                        f"{os.fspath(path)}, line {number}: a sequence comes "
                        "before the first header."
                    )
                sequences[-1] += line
                continue
            fields = line[1:].split("-")
            rank = rank_pattern.fullmatch(fields[0])
            try:
                if len(fields) not in (3, 6) or rank is None:
                    raise ValueError("expected 3 or 6 dash-separated fields")
                if headers and len(fields) != len(headers[0]):
                    raise ValueError("the headers mix the 3- and 6-field forms")
                values: list[int | float | None] = [
                    int(rank.group(1)),
                    int(fields[1]),
                    float(fields[2]),
                ]
                values += [None if f == "NC" else int(f) for f in fields[3:]]
            except ValueError as error:
                raise FileFormatError(
                    f"{os.fspath(path)}, line {number}: {line!r} is not a "
                    "header of the form >rank-reads-rpm or "
                    f">rank-reads-rpm-cluster-rank_in_cluster-seed_distance ({error})."
                ) from error
            headers.append(values)
            sequences.append("")

    clustered = bool(headers) and len(headers[0]) == 6
    cluster_columns = (
        ["cluster", "rank_in_cluster", "seed_distance"] if clustered else []
    )
    parsed = pd.DataFrame(headers, columns=["rank", "reads", "rpm", *cluster_columns])
    sequence = pd.Series(sequences, dtype="str")
    table = pd.DataFrame(
        {
            "sequence": sequence,
            "reads": parsed["reads"].astype("int64"),
            "rank": parsed["rank"].astype("int64"),
            "rpm": parsed["rpm"].astype("float64"),
            "length": sequence.str.len().astype("int64"),
        }
    )
    for name in cluster_columns:
        table[name] = pd.array(parsed[name].tolist(), dtype="Int64")
    return table


def write_fasta(table: pd.DataFrame, path: str | os.PathLike) -> None:
    """Write a count or cluster table as FASTA with the counts in each header.

    Each row becomes a header line ``>rank-reads-rpm``, with ``rpm`` rounded to
    two decimals, followed by its sequence. If the table has a ``cluster``
    column, the header is
    ``>rank-reads-rpm-cluster-rank_in_cluster-seed_distance``, with ``NC`` for
    each missing value.

    Parameters
    ----------
    table : pandas.DataFrame
        Table with the columns ``sequence``, ``reads``, ``rank`` and ``rpm``,
        and optionally ``cluster``, ``rank_in_cluster`` and ``seed_distance``.
    path : str or os.PathLike
        File to write. An existing file is replaced.

    Raises
    ------
    fastaptamer.errors.MissingColumnError
        If the table lacks a column the header needs.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> counts = fa.count(fa.datasets.sample_fastq())
    >>> fa.write_fasta(counts, "round1_counts.fasta")  # doctest: +SKIP

    ``round1_counts.fasta`` then holds::

        >1-3-600000.00
        ACGTAC
        >2-1-200000.00
        ACGTAA
        >2-1-200000.00
        TTGTAC
    """
    required = ["sequence", "reads", "rank", "rpm"]
    if "cluster" in table.columns:
        required += ["cluster", "rank_in_cluster", "seed_distance"]
    require_columns(table, required, caller="write_fasta")

    columns = [table[name].tolist() for name in required]
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for sequence, reads, rank, rpm, *cluster in zip(*columns, strict=True):
            header = f">{rank}-{reads}-{rpm:.2f}"
            header += "".join(f"-{'NC' if pd.isna(v) else v}" for v in cluster)
            handle.write(f"{header}\n{sequence}\n")
