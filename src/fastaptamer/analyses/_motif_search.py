# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Finding the sequences in a table that contain given motifs."""

from collections.abc import Sequence
from itertools import pairwise
from typing import Literal

import numpy as np
import pandas as pd
from numpy.lib.stride_tricks import sliding_window_view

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


def _letter_matrix(sequences: pd.Series) -> np.ndarray:
    """Return the upper-cased letters of ``sequences``, one letter per cell.

    The result is a str array of shape (n_sequences, n_positions), where
    n_positions is the length of the longest sequence (at least 1, the
    narrowest numpy str). numpy stores every string in the same fixed width
    of n_positions characters and fills the unused end of a shorter one with
    empty characters. Reading that storage one character per cell gives the
    matrix; the empty cells read as ``""`` and match no pattern letter.
    """
    upper = sequences.str.upper()
    n_positions = upper.str.len().to_numpy().max(initial=1)
    text = upper.to_numpy(dtype=f"U{n_positions}")
    return text.view("U1").reshape(len(sequences), n_positions)


def _letter_choices(pattern: str, degenerate: bool) -> list[list[str]]:
    """Return, for each letter of ``pattern``, the sequence letters it matches.

    Sequence letters are upper case. With ``degenerate``, T and U match each
    other and a code matches its bases; any other letter matches itself.
    """
    letters = pattern.upper()
    if not degenerate:
        return [[letter] for letter in letters]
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
    return [list(bases.get(letter, letter)) for letter in letters]


def _pattern_starts(letters: np.ndarray, pattern: str, degenerate: bool) -> np.ndarray:
    """Return where ``pattern`` starts in each row of ``letters``.

    ``letters`` is a (n_sequences, n_positions) array from `_letter_matrix`.
    The result is a bool array of the same shape, True at a position where
    the whole pattern lies in the sequence from that position on. Each
    window of ``len(pattern)`` cells is compared with the pattern, letter
    by letter; a window that runs past the end of a sequence holds ``""``,
    which no pattern letter matches.
    """
    choices = _letter_choices(pattern, degenerate)
    padded = np.pad(letters, [(0, 0), (0, len(pattern) - 1)], constant_values="")
    windows = sliding_window_view(padded, len(pattern), axis=1)
    starts = np.ones(letters.shape, dtype=bool)
    for offset, allowed in enumerate(choices):
        starts &= np.isin(windows[:, :, offset], allowed)
    return starts


def _covered_letters(starts: list[np.ndarray], patterns: Sequence[str]) -> np.ndarray:
    """Return which letters lie inside an occurrence of any pattern.

    ``starts`` holds, for each pattern, the (n_sequences, n_positions) bool
    array from `_pattern_starts`. The result has the same shape and is True
    at a letter if a pattern starts at it or within ``len(pattern) - 1``
    letters before it.
    """
    covered = np.zeros(starts[0].shape, dtype=bool)
    for found, pattern in zip(starts, patterns, strict=True):
        padded = np.pad(found, [(0, 0), (len(pattern) - 1, 0)], constant_values=False)
        windows = sliding_window_view(padded, len(pattern), axis=1)
        for offset in range(len(pattern)):
            covered |= windows[:, :, offset]
    return covered


def _wrap_covered(sequences: pd.Series, covered: np.ndarray) -> list[str]:
    """Return ``sequences`` with each stretch of covered letters in parentheses.

    ``covered`` is the (n_sequences, n_positions) bool array from
    `_covered_letters`, False past the end of each sequence. Cutting a
    sequence wherever its row of ``covered`` changes gives stretches that
    alternate between not covered and covered, starting with one that is not
    covered and may be empty.
    """
    changes = np.diff(covered, axis=1, prepend=False, append=False)
    wrapped = []
    for sequence, row in zip(sequences, changes, strict=True):
        cuts = [0, *np.flatnonzero(row).tolist(), len(sequence)]
        stretches = [sequence[start:end] for start, end in pairwise(cuts)]
        stretches[1::2] = [f"({stretch})" for stretch in stretches[1::2]]
        wrapped.append("".join(stretches))
    return wrapped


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

    letters = _letter_matrix(table["sequence"])
    starts = [_pattern_starts(letters, pattern, degenerate) for pattern in patterns]
    contains = np.stack([found.any(axis=1) for found in starts])
    keep = contains.all(axis=0) if match == "all" else contains.any(axis=0)
    result = table.loc[keep].reset_index(drop=True)

    if highlight:
        covered = _covered_letters([found[keep] for found in starts], patterns)
        result["sequence"] = _wrap_covered(result["sequence"], covered)
    return result
