# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Plots of a count table."""

from collections.abc import Sequence
from itertools import pairwise
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.ticker import MaxNLocator

from fastaptamer._validation import require_columns

__all__ = [
    "plot_binned_abundance",
    "plot_cumulative_reads",
    "plot_length_histogram",
    "plot_reads_per_rank",
]


def plot_reads_per_rank(
    table: pd.DataFrame, *, ax: Axes | None = None, **kwargs: Any
) -> Axes:
    """Plot the reads of each sequence, most-read first, on log axes.

    The x axis is the position of the sequence in that order, 1 for the
    most-read; sequences with the same reads each get their own position.

    Parameters
    ----------
    table : pandas.DataFrame
        Table with a ``reads`` column, such as the result of
        :func:`fastaptamer.count`.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on. By default a new figure is made.
    **kwargs
        Passed to :meth:`matplotlib.axes.Axes.plot`, for example ``color`` or
        ``label``.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn on.

    Raises
    ------
    fastaptamer.errors.MissingColumnError
        If ``table`` has no ``reads`` column.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> path = fa.datasets.sample_fastq()
    >>> counts = fa.count(path)
    >>> ax = fa.plot_reads_per_rank(counts)
    >>> ax.get_xlabel(), ax.get_ylabel()
    ('rank', 'reads')

    Several rounds on one plot: draw each on the same ``ax`` with a ``label``.

    >>> import matplotlib.pyplot as plt
    >>> path2 = fa.datasets.sample_fastq(2)
    >>> counts2 = fa.count(path2)
    >>> fig, ax = plt.subplots()
    >>> ax = fa.plot_reads_per_rank(counts, ax=ax, label="round 1")
    >>> ax = fa.plot_reads_per_rank(counts2, ax=ax, label="round 2")
    >>> legend = ax.legend()
    >>> [text.get_text() for text in legend.get_texts()]
    ['round 1', 'round 2']
    """
    require_columns(table, ["reads"], caller="plot_reads_per_rank")
    if ax is None:
        _, ax = plt.subplots()

    reads = table["reads"].sort_values(ascending=False).to_numpy()
    positions = np.arange(1, len(reads) + 1)
    ax.plot(positions, reads, **kwargs)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("rank")
    ax.set_ylabel("reads")
    return ax


def plot_cumulative_reads(
    table: pd.DataFrame, *, ax: Axes | None = None, **kwargs: Any
) -> Axes:
    """Plot the share of all reads held by the top 1, 2, 3, ... sequences.

    Sequences are taken most-read first. The line ends at 1, where the top
    sequences are all the sequences of the table. The x axis is log.

    Parameters
    ----------
    table : pandas.DataFrame
        Table with a ``reads`` column, such as the result of
        :func:`fastaptamer.count`.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on. By default a new figure is made.
    **kwargs
        Passed to :meth:`matplotlib.axes.Axes.plot`, for example ``color`` or
        ``label``.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn on.

    Raises
    ------
    fastaptamer.errors.MissingColumnError
        If ``table`` has no ``reads`` column.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> path = fa.datasets.sample_fastq()
    >>> counts = fa.count(path)
    >>> ax = fa.plot_cumulative_reads(counts)
    >>> ax.lines[0].get_ydata()
    array([0.6, 0.8, 1. ])
    """
    require_columns(table, ["reads"], caller="plot_cumulative_reads")
    if ax is None:
        _, ax = plt.subplots()

    reads = table["reads"].sort_values(ascending=False).to_numpy()
    positions = np.arange(1, len(reads) + 1)
    ax.plot(positions, reads.cumsum() / reads.sum(), **kwargs)
    ax.set_xscale("log")
    ax.set_xlabel("number of top sequences")
    ax.set_ylabel("share of all reads")
    return ax


def plot_length_histogram(
    table: pd.DataFrame, *, y: str = "reads", ax: Axes | None = None, **kwargs: Any
) -> Axes:
    """Plot one bar per sequence length in the table.

    Parameters
    ----------
    table : pandas.DataFrame
        Table with a ``length`` column, and a ``reads`` column if ``y`` is
        "reads", such as the result of :func:`fastaptamer.count`.
    y : str, default "reads"
        What the height of a bar is.

        - "reads": the reads of the sequences of that length.
        - "sequences": the number of sequences of that length.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on. By default a new figure is made.
    **kwargs
        Passed to :meth:`matplotlib.axes.Axes.bar`, for example ``color`` or
        ``label``.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn on.

    Raises
    ------
    ValueError
        If ``y`` is neither "reads" nor "sequences".
    fastaptamer.errors.MissingColumnError
        If ``table`` has no ``length`` column, or no ``reads`` column when
        ``y`` is "reads".

    Examples
    --------
    >>> import fastaptamer as fa
    >>> path = fa.datasets.sample_fastq()
    >>> counts = fa.count(path)
    >>> ax = fa.plot_length_histogram(counts, y="sequences")
    >>> ax.get_xlabel(), ax.get_ylabel()
    ('length', 'sequences')
    """
    if y == "reads":
        require_columns(table, ["length", "reads"], caller="plot_length_histogram")
        heights = table.groupby("length")["reads"].sum()
    elif y == "sequences":
        require_columns(table, ["length"], caller="plot_length_histogram")
        heights = table.groupby("length").size()
    else:
        raise ValueError(f"y must be 'reads' or 'sequences'; got {y!r}.")
    if ax is None:
        _, ax = plt.subplots()

    ax.bar(heights.index, heights.to_numpy(), **kwargs)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel("length")
    ax.set_ylabel(y)
    return ax


def plot_binned_abundance(
    table: pd.DataFrame,
    *,
    bins: Sequence[int] = (1, 2, 10, 100, 1000),
    ax: Axes | None = None,
    **kwargs: Any,
) -> Axes:
    """Plot the share of all reads held by sequences seen 1, 2-9, 10-99, ... times.

    A sequence is in the bin its ``reads`` fall in. The height of a bar is
    the reads of the sequences in that bin divided by all reads of the table.
    Every bin gets a bar, also an empty one, so the x axis is the same for
    every round.

    Parameters
    ----------
    table : pandas.DataFrame
        Table with a ``reads`` column, such as the result of
        :func:`fastaptamer.count`.
    bins : sequence of int, default (1, 2, 10, 100, 1000)
        Lower end of each bin, from small to large. A bin ends just below the
        next one, and the last bin has no upper end. A sequence with fewer
        reads than the first is in no bin, but its reads still count in the
        total.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on. By default a new figure is made.
    **kwargs
        Passed to :meth:`matplotlib.axes.Axes.bar`, for example ``color`` or
        ``label``.

    Returns
    -------
    matplotlib.axes.Axes
        The axes drawn on.

    Raises
    ------
    ValueError
        If ``bins`` is empty or not strictly increasing.
    fastaptamer.errors.MissingColumnError
        If ``table`` has no ``reads`` column.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> path = fa.datasets.sample_fastq()
    >>> counts = fa.count(path)
    >>> ax = fa.plot_binned_abundance(counts)
    >>> [label.get_text() for label in ax.get_xticklabels()]
    ['1', '2-9', '10-99', '100-999', '1000+']
    """
    require_columns(table, ["reads"], caller="plot_binned_abundance")
    if len(bins) == 0 or any(lower >= upper for lower, upper in pairwise(bins)):
        raise ValueError(
            f"bins must be one or more numbers, each larger than the one "
            f"before; got {bins!r}."
        )
    if ax is None:
        _, ax = plt.subplots()

    # A bin holds lower <= reads < next lower; reads below the first lower
    # end are in no bin and are left out of the sums, but not of the total.
    bin_of_sequence = pd.cut(table["reads"], [*bins, np.inf], right=False)
    reads_per_bin = table["reads"].groupby(bin_of_sequence, observed=False).sum()
    labels = [
        str(lower) if upper - lower == 1 else f"{lower}-{upper - 1}"
        for lower, upper in pairwise(bins)
    ]
    labels.append(f"{bins[-1]}+")
    ax.bar(labels, reads_per_bin.to_numpy() / table["reads"].sum(), **kwargs)
    ax.set_xlabel("reads per sequence")
    ax.set_ylabel("share of all reads")
    return ax
