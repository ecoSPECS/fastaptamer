# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Plots of an enrichment table."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

import pandas as pd

from fastaptamer._validation import require_columns

# matplotlib is imported where a plot is drawn, to keep `import fastaptamer` fast.
if TYPE_CHECKING:
    from matplotlib.axes import Axes
__all__ = ["plot_enrichment", "plot_enrichment_histogram"]


def _rows_of_step(
    table: pd.DataFrame, round: str | None, column: str
) -> tuple[pd.DataFrame, str, str]:
    """Pick the rows of one step, from one round to the next, of a table.

    Takes an enrichment table, the name of the later round of the step
    (``None`` for the last round in the table) and the column whose missing
    values leave a row out. Returns, in order:

    - the rows of that round whose ``column`` is not missing.
    - the name of the round before it, in the order of the ``round`` column.
    - the name of the round itself.

    Raises a ValueError if the round is not in the table, or if it is the
    first round, which has no round before it.
    """
    rounds = table["round"].unique().tolist()
    if round is None:
        round = rounds[-1]
    if round not in rounds:
        raise ValueError(
            f"round {round!r} is not in the table; it has the rounds {rounds}."
        )
    position = rounds.index(round)
    if position == 0:
        raise ValueError(
            f"round {round!r} is the first round of the table; it has no round "
            f"before it to compare with."
        )
    rows = table[(table["round"] == round) & table[column].notna()]
    return rows, rounds[position - 1], round


def plot_enrichment(
    table: pd.DataFrame,
    *,
    round: str | None = None,
    ax: Axes | None = None,
    **kwargs: Any,
) -> Axes:
    """Plot each sequence's rpm in one round against its rpm in the round before.

    One dot per sequence, both axes log. A grey line marks no change: dots
    above it went up, dots below it went down. Sequences missing from one of
    the two rounds are not drawn.

    Parameters
    ----------
    table : pandas.DataFrame
        Table with ``round``, ``rpm`` and ``enrichment`` columns, such as the
        result of :func:`fastaptamer.enrich`.
    round : str, optional
        The later round of the step to plot. By default the last round in the
        table.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on. By default a new figure is made.
    **kwargs
        Passed to :meth:`matplotlib.axes.Axes.scatter`, for example ``color``
        or ``label``.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn on.

    Raises
    ------
    ValueError
        If ``round`` is not in the table, or is its first round.
    fastaptamer.errors.MissingColumnError
        If ``table`` has no ``round``, ``rpm`` or ``enrichment`` column.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> path1 = fa.datasets.sample_fastq(1)
    >>> path2 = fa.datasets.sample_fastq(2)
    >>> counts1 = fa.count(path1)
    >>> counts2 = fa.count(path2)
    >>> rounds = {"round 1": counts1, "round 2": counts2}
    >>> enriched = fa.enrich(rounds)
    >>> ax = fa.plot_enrichment(enriched)
    >>> ax.get_xlabel(), ax.get_ylabel()
    ('rpm in round 1', 'rpm in round 2')
    """
    require_columns(table, ["round", "rpm", "enrichment"], caller="plot_enrichment")
    rows, before, round = _rows_of_step(table, round, "enrichment")
    if ax is None:
        import matplotlib.pyplot as plt

        _, ax = plt.subplots()

    from matplotlib.lines import AxLine

    rpm_before = rows["rpm"] / rows["enrichment"]
    ax.scatter(rpm_before.to_numpy(), rows["rpm"].to_numpy(), **kwargs)
    # The line where x equals y. Added as a plain artist, because Axes.axline
    # would stretch the axis limits to include the two points.
    ax.add_artist(AxLine((1, 1), (10, 10), None, color="gray", linewidth=1))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(f"rpm in {before}")
    ax.set_ylabel(f"rpm in {round}")
    return ax


def plot_enrichment_histogram(
    table: pd.DataFrame,
    *,
    round: str | None = None,
    bins: int | Sequence[float] = 30,
    ax: Axes | None = None,
    **kwargs: Any,
) -> Axes:
    """Plot how many sequences there are at each log2 enrichment of one round.

    0 is no change, 1 doubled and -1 halved since the round before. Sequences
    missing from one of the two rounds are not drawn.

    Parameters
    ----------
    table : pandas.DataFrame
        Table with ``round`` and ``log2_enrichment`` columns, such as the
        result of :func:`fastaptamer.enrich`.
    round : str, optional
        The later round of the step to plot. By default the last round in the
        table.
    bins : int or sequence of float, default 30
        Passed to :meth:`matplotlib.axes.Axes.hist`.

        - int: the number of bins of equal width.
        - sequence: the bin edges.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on. By default a new figure is made.
    **kwargs
        Passed to :meth:`matplotlib.axes.Axes.hist`, for example ``color`` or
        ``label``.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn on.

    Raises
    ------
    ValueError
        If ``round`` is not in the table, or is its first round.
    fastaptamer.errors.MissingColumnError
        If ``table`` has no ``round`` or ``log2_enrichment`` column.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> path1 = fa.datasets.sample_fastq(1)
    >>> path2 = fa.datasets.sample_fastq(2)
    >>> counts1 = fa.count(path1)
    >>> counts2 = fa.count(path2)
    >>> rounds = {"round 1": counts1, "round 2": counts2}
    >>> enriched = fa.enrich(rounds)
    >>> ax = fa.plot_enrichment_histogram(enriched)
    >>> ax.get_xlabel(), ax.get_ylabel()
    ('log2 enrichment, round 1 to round 2', 'sequences')
    """
    require_columns(
        table, ["round", "log2_enrichment"], caller="plot_enrichment_histogram"
    )
    rows, before, round = _rows_of_step(table, round, "log2_enrichment")
    if ax is None:
        import matplotlib.pyplot as plt

        _, ax = plt.subplots()

    ax.hist(rows["log2_enrichment"].to_numpy(), bins=bins, **kwargs)
    ax.set_xlabel(f"log2 enrichment, {before} to {round}")
    ax.set_ylabel("sequences")
    return ax
