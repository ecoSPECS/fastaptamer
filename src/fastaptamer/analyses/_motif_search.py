# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Finding the sequences in a table that contain given motifs."""

import re
from collections.abc import Sequence
from typing import Literal

import pandas as pd

from fastaptamer._validation import require_columns

__all__ = ["motif_search"]


def motif_search(
    table: pd.DataFrame,
    patterns: str | Sequence[str],
    *,
    match: Literal["all", "any"] = "all",
    highlight: bool = False,
    alphabet: Literal["nucleotide", "amino_acid"] = "nucleotide",
) -> pd.DataFrame:
    """Keep the rows of a table whose sequence contains the given patterns.

    Matching ignores letter case. The rows keep their order and all their
    columns. ``match`` decides how several patterns combine:

    - ``"all"``: every pattern must occur in the sequence.
    - ``"any"``: at least one pattern must occur.

    With ``alphabet="nucleotide"``, T and U are the same base and a pattern
    may use these degenerate codes::

        W = A/T   S = C/G   M = A/C   K = G/T   R = A/G   Y = C/T
        B = C/G/T   D = A/G/T   H = A/C/T   V = A/C/G   N = A/C/G/T

    A code matches only the bases it stands for, so ``N`` in a pattern does
    not match an ``N`` in a sequence. With ``alphabet="amino_acid"`` every
    letter is literal, as is any other character in a pattern.

    Parameters
    ----------
    table : pandas.DataFrame
        Table with a ``sequence`` column, such as the result of
        :func:`fastaptamer.count`.
    patterns : str or sequence of str
        One pattern, or several.
    match : {"all", "any"}, default "all"
        Whether a sequence needs every pattern or just one.
    highlight : bool, default False
        If True, wrap every matched stretch of ``sequence`` in parentheses;
        stretches that overlap or touch share one pair.
    alphabet : {"nucleotide", "amino_acid"}, default "nucleotide"
        Whether the degenerate nucleotide codes apply.

    Returns
    -------
    pandas.DataFrame
        The matching rows.

    Raises
    ------
    fastaptamer.errors.MissingColumnError
        If ``table`` has no ``sequence`` column.
    ValueError
        If there is no pattern, a pattern is empty, or ``match`` or
        ``alphabet`` is not one of the values above.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> counts = fa.count(fa.datasets.sample_fastq())
    >>> found = fa.motif_search(counts, "GTAY", highlight=True)
    >>> found[["sequence", "reads"]]
       sequence  reads
    0  AC(GTAC)      3
    1  TT(GTAC)      1
    """
    require_columns(table, ["sequence"], caller="motif_search")
    if isinstance(patterns, str):
        patterns = [patterns]
    if len(patterns) == 0 or "" in patterns:
        raise ValueError(
            f"motif_search() needs one or more non-empty patterns; got {patterns!r}."
        )
    if match not in ("all", "any"):
        raise ValueError(f"match must be 'all' or 'any'; got {match!r}.")
    if alphabet not in ("nucleotide", "amino_acid"):
        raise ValueError(
            f"alphabet must be 'nucleotide' or 'amino_acid'; got {alphabet!r}."
        )

    codes: dict[str, str] = {}
    if alphabet == "nucleotide":
        codes = {
            "T": "[TU]",
            "U": "[TU]",
            "W": "[ATU]",
            "S": "[CG]",
            "M": "[AC]",
            "K": "[GTU]",
            "R": "[AG]",
            "Y": "[CTU]",
            "B": "[CGTU]",
            "D": "[AGTU]",
            "H": "[ACTU]",
            "V": "[ACG]",
            "N": "[ACGTU]",
        }

    regexes = []
    for pattern in patterns:
        expanded = "".join(
            codes.get(letter.upper(), re.escape(letter)) for letter in pattern
        )
        # A lookahead finds every occurrence, overlapping ones included, so
        # that highlighting marks all of them.
        regexes.append(re.compile(f"(?=({expanded}))", re.IGNORECASE))
    combine = all if match == "all" else any
    keep = [
        combine(regex.search(sequence) for regex in regexes)
        for sequence in table["sequence"]
    ]

    result = table.loc[keep].reset_index(drop=True)
    if highlight:
        result["sequence"] = [
            _highlight(sequence, regexes) for sequence in result["sequence"]
        ]
    return result


def _highlight(sequence: str, regexes: list[re.Pattern[str]]) -> str:
    """Wrap each stretch of ``sequence`` the regexes match in parentheses."""
    spans = sorted(
        found.span(1) for regex in regexes for found in regex.finditer(sequence)
    )
    merged: list[list[int]] = []
    for start, end in spans:
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    pieces = []
    done = 0
    for start, end in merged:
        pieces.append(f"{sequence[done:start]}({sequence[start:end]})")
        done = end
    return "".join(pieces) + sequence[done:]
