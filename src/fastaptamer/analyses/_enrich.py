# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Comparing the rounds of a selection."""

import numpy as np
import pandas as pd

from fastaptamer._validation import require_columns
from fastaptamer.errors import InvalidTableError

__all__ = ["enrich"]


def enrich(
    rounds: dict[str, pd.DataFrame], *, keep_missing: bool = False
) -> pd.DataFrame:
    """Compare each round of a selection with the round before it.

    The result has one row per sequence and round, in round order and inside
    a round in the order of its table, with the columns:

    - ``round``: the round name.
    - every column of the round tables, unchanged. A column that only some
      rounds have is missing for the others.
    - ``enrichment``: ``rpm`` in this round divided by the same sequence's
      ``rpm`` in the round just before. Missing in the first round and for a
      sequence absent from the round just before.
    - ``log2_enrichment``: log2 of ``enrichment``.

    Parameters
    ----------
    rounds : dict of str to pandas.DataFrame
        Round name to table, in selection order, for example
        ``{"r1": counts1, "r2": counts2}``. Each table needs ``sequence`` and
        ``rpm`` columns, such as the result of :func:`fastaptamer.count`.
    keep_missing : bool, default False
        If False, keep only the sequences found in every round. If True, keep
        every row of every round.

    Returns
    -------
    pandas.DataFrame
        The rounds, one below the other.

    Raises
    ------
    TypeError
        If ``rounds`` is not a dict.
    ValueError
        If there are fewer than two rounds.
    fastaptamer.errors.MissingColumnError
        If a table has no ``sequence`` or no ``rpm`` column.
    fastaptamer.errors.InvalidTableError
        If a table lists a sequence more than once.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> path1 = fa.datasets.sample_fastq(1)
    >>> path2 = fa.datasets.sample_fastq(2)
    >>> counts1 = fa.count(path1)
    >>> counts2 = fa.count(path2)
    >>> enriched = fa.enrich({"r1": counts1, "r2": counts2})
    >>> enriched[["round", "sequence", "rpm", "enrichment"]]
      round sequence       rpm  enrichment
    0    r1   ACGTAC  600000.0         NaN
    1    r1   ACGTAA  200000.0         NaN
    2    r2   ACGTAA  600000.0    3.000000
    3    r2   ACGTAC  200000.0    0.333333
    """
    if not isinstance(rounds, dict):
        raise TypeError(
            f"enrich() needs a dict of round name to table; got {type(rounds)!r}."
        )
    if len(rounds) < 2:
        raise ValueError(f"enrich() needs two or more rounds; got {len(rounds)}.")
    for name, table in rounds.items():
        require_columns(table, ["sequence", "rpm"], caller="enrich")
        repeated = table["sequence"][table["sequence"].duplicated()]
        if len(repeated) > 0:
            raise InvalidTableError(
                f"enrich() needs each sequence once per round; round {name!r} "
                f"lists {repeated.iloc[0]!r} more than once."
            )

    # The round tables one below the other, with the round name as a column.
    stacked = (
        pd.concat(rounds, names=["round"])
        .reset_index(level="round")
        .reset_index(drop=True)
    )
    if not keep_missing:
        # A sequence is listed at most once per round, so a sequence with one
        # row per round is found in every round.
        rounds_found = stacked.groupby("sequence")["sequence"].transform("size")
        stacked = stacked[rounds_found == len(rounds)].reset_index(drop=True)

    # Look up each row's sequence in the round just before; the first round
    # has none, and an absent sequence comes back missing.
    names = list(rounds)
    round_before = dict(zip(names[1:], names[:-1], strict=True))
    rpm = stacked.set_index(["round", "sequence"])["rpm"]
    before = pd.MultiIndex.from_arrays(
        [stacked["round"].map(round_before), stacked["sequence"]]
    )
    stacked["enrichment"] = stacked["rpm"] / rpm.reindex(before).to_numpy()
    stacked["log2_enrichment"] = np.log2(stacked["enrichment"])
    return stacked
