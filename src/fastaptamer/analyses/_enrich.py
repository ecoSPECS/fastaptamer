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

    The result has one row per sequence and round, first round first, with
    the columns:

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
        The enrichment table.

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

    if not keep_missing:
        # Keep the sequences that every round has. Rounds with AAAA, CCCC,
        # GGGG and with CCCC, AAAA, TTTT both have only AAAA and CCCC.
        found = [set(table["sequence"]) for table in rounds.values()]
        in_every_round = set.intersection(*found)
        rounds = {
            name: table[table["sequence"].isin(in_every_round)]
            for name, table in rounds.items()
        }

    # A round's enrichment column is its rpm over the rpm of the same sequence
    # in the round before. rpm_before maps sequence to that rpm; it is empty
    # for the first round, and a sequence not in it gets a missing value.
    enrichment = {}
    rpm_before = {}
    for name, table in rounds.items():
        enrichment[name] = table["rpm"] / table["sequence"].map(rpm_before)
        rpm_before = dict(zip(table["sequence"], table["rpm"], strict=True))

    # The round tables one below the other, with the round name in front, and
    # the enrichment columns of the rounds joined in the same order.
    result = pd.concat(rounds, names=["round"])
    result["enrichment"] = pd.concat(enrichment)
    result["log2_enrichment"] = np.log2(result["enrichment"])
    return result.reset_index(level="round").reset_index(drop=True)
