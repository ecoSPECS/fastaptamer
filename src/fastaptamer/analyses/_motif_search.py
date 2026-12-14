# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Finding the sequences in a table that contain given motifs."""

import re
from collections.abc import Sequence
from typing import Literal

import numpy as np
import pandas as pd

from fastaptamer._validation import require_columns
from fastaptamer.errors import InvalidTableError

__all__ = ["motif_search"]


def _check_sequences(sequences: pd.Series) -> None:
    """Raise InvalidTableError unless every value of ``sequences`` is a str."""
    missing = sequences.isna()
    if missing.any():
        raise InvalidTableError(
            "motif_search() needs a sequence in every row of the 'sequence' "
            f"column; found {missing.sum()} missing, the first at index "
            f"{missing.idxmax()!r}."
        )
    kind = pd.api.types.infer_dtype(sequences)
    if kind not in ("string", "empty"):
        raise InvalidTableError(
            "motif_search() needs str values in the 'sequence' column; "
            f"found values of kind {kind!r}."
        )


def _pattern_regex(pattern: str, degenerate: bool) -> re.Pattern[str]:
    """Return ``pattern`` as a regular expression that ignores letter case.

    Each letter of the pattern becomes one position of the expression. With
    ``degenerate``, T and U match each other and a code matches its bases, so
    ``"GRG"`` becomes ``G[AG]G``; any other letter matches only itself.
    """
    bases = {}
    if degenerate:
        bases = {
            "T": "TU",
            "U": "TU",
            "R": "AG",
            "Y": "CTU",
            "S": "CG",
            "W": "ATU",
            "K": "GTU",
            "M": "AC",
            "B": "CGTU",
            "D": "AGTU",
            "H": "ACTU",
            "V": "ACG",
            "N": "ACGTU",
        }
    positions = [
        f"[{bases[letter]}]" if letter in bases else re.escape(letter)
        for letter in pattern.upper()
    ]
    return re.compile("".join(positions), re.IGNORECASE)


def _highlight(sequence: str, regexes: Sequence[re.Pattern[str]]) -> str:
    """Return ``sequence`` with the letters the regexes match in parentheses.

    First every letter inside a match of any regex is marked as covered.
    Then each run of covered letters gets one pair of parentheses, so matches
    that overlap or touch share a pair.
    """
    covered = [False] * len(sequence)
    for regex in regexes:
        found = regex.search(sequence)
        while found:
            covered[found.start() : found.end()] = [True] * len(found.group())
            # Search again from the next letter, to find overlapping matches.
            found = regex.search(sequence, found.start() + 1)

    wrapped = []
    inside = False
    for letter, is_covered in zip(sequence, covered, strict=True):
        if is_covered and not inside:
            wrapped.append("(")
        if inside and not is_covered:
            wrapped.append(")")
        wrapped.append(letter)
        inside = is_covered
    if inside:
        wrapped.append(")")
    return "".join(wrapped)


def motif_search(
    table: pd.DataFrame,
    patterns: str | Sequence[str],
    *,
    match: Literal["all", "any"] = "all",
    highlight: bool = False,
    degenerate: bool = True,
) -> pd.DataFrame:
    """Keep the rows of a table whose sequence contains the given patterns.

    A pattern is a short stretch of letters, such as ``"GGGAGG"``. Upper and
    lower case are treated as the same.

    Parameters
    ----------
    table : pandas.DataFrame
        Table with a ``sequence`` column, such as the result of
        :func:`fastaptamer.count`.
    patterns : str or sequence of str
        One pattern, or several.
    match : {"all", "any"}, default "all"
        How several patterns combine.

        - "all": a sequence is kept if it contains every pattern.
        - "any": a sequence is kept if it contains at least one pattern.
    highlight : bool, default False
        If True, put parentheses around the matched letters in ``sequence``,
        for example ``AC(GTAC)``. Matches that overlap or touch share one
        pair. A highlighted table is for reading: do not pass it to other
        analyses.
    degenerate : bool, default True
        If True, patterns are nucleotide patterns: T and U are the same base,
        and these letters stand for more than one base::

            R = A or G      Y = C or T      S = C or G      W = A or T
            K = G or T      M = A or C      B = C, G or T   D = A, G or T
            H = A, C or T   V = A, C or G   N = any base

        A code stands only for its bases, so ``N`` in a pattern does not
        match an ``N`` in a sequence. If False, every letter of a pattern
        stands for itself; use this for peptides.

    Returns
    -------
    pandas.DataFrame
        The matching rows, in their original order, with all their columns.

    Raises
    ------
    fastaptamer.errors.MissingColumnError
        If ``table`` has no ``sequence`` column.
    fastaptamer.errors.InvalidTableError
        If a value in ``sequence`` is missing or is not a str.
    ValueError
        If there is no pattern, a pattern is empty, or ``match`` is not
        "all" or "any".

    Examples
    --------
    >>> import fastaptamer as fa
    >>> path = fa.datasets.sample_fastq()
    >>> counts = fa.count(path)
    >>> found = fa.motif_search(counts, "GTAY", highlight=True)
    >>> found[["sequence", "reads"]]
       sequence  reads
    0  AC(GTAC)      3
    1  TT(GTAC)      1
    """
    require_columns(table, ["sequence"], caller="motif_search")
    _check_sequences(table["sequence"])
    if isinstance(patterns, str):
        patterns = [patterns]
    if len(patterns) == 0 or "" in patterns:
        raise ValueError(
            f"motif_search() needs one or more non-empty patterns; got {patterns!r}."
        )
    if match not in ("all", "any"):
        raise ValueError(f"match must be 'all' or 'any'; got {match!r}.")

    regexes = [_pattern_regex(pattern, degenerate) for pattern in patterns]
    contains = np.stack([table["sequence"].str.contains(regex) for regex in regexes])
    keep = contains.all(axis=0) if match == "all" else contains.any(axis=0)
    result = table.loc[keep].reset_index(drop=True)

    if highlight:
        result["sequence"] = [
            _highlight(sequence, regexes) for sequence in result["sequence"]
        ]
    return result
