# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Grouping the sequences of a table into clusters of similar sequences."""

from collections.abc import Callable

import numpy as np
import pandas as pd
from rapidfuzz import process
from rapidfuzz.distance import DamerauLevenshtein, Hamming, Indel, Levenshtein

from fastaptamer._validation import require_columns, require_sequences

__all__ = ["cluster"]


def _scorer(metric: str) -> Callable[..., int]:
    """Return the rapidfuzz distance function for the metric named ``metric``.

    Raises ValueError if ``metric`` is not one of the four names here.
    """
    scorers = {
        "levenshtein": Levenshtein.distance,
        "hamming": Hamming.distance,
        "damerau_levenshtein": DamerauLevenshtein.distance,
        "indel": Indel.distance,
    }
    if metric not in scorers:
        raise ValueError(f"metric must be one of {list(scorers)}; got {metric!r}.")
    return scorers[metric]


def _distances_to_seed(
    seed: str,
    others: np.ndarray,
    *,
    metric: str,
    max_distance: int,
) -> np.ndarray:
    """Return the distance from ``seed`` to each of ``others``, in order.

    A distance above ``max_distance`` may come back as any larger number.
    """
    # rapidfuzz reports any distance above the cutoff as cutoff + 1.
    distances = process.cdist(
        [seed], others, scorer=_scorer(metric), score_cutoff=max_distance
    )[0]
    if metric == "hamming":
        # rapidfuzz pads the shorter sequence and counts the padding as
        # mismatches; a sequence of another length must never be within reach.
        lengths = np.array([len(other) for other in others])
        distances[lengths != len(seed)] = max_distance + 1
    return distances


def _assign_clusters(
    sequences: np.ndarray,
    *,
    max_distance: int,
    metric: str,
    max_clusters: int | None,
    progress: Callable[[int, int], None] | None,
) -> tuple[np.ndarray, np.ndarray]:
    """Assign each of ``sequences``, an array of str taken in order, to a cluster.

    The first sequence not yet in a cluster is the seed of the next cluster,
    at distance 0, and every sequence not yet in a cluster within
    ``max_distance`` of the seed joins it. This repeats until every sequence
    is in a cluster or there are ``max_clusters`` clusters.

    Returns two float arrays as long as ``sequences``:

    - the cluster number of each sequence, from 1, or NaN if it is in none;
    - its distance to the seed of its cluster, or NaN if it is in none.
    """
    clusters = np.full(len(sequences), np.nan)
    seed_distances = np.full(len(sequences), np.nan)
    unassigned = np.arange(len(sequences))  # positions, in order
    waiting = sequences  # the sequences at those positions
    number = 0
    while len(unassigned) > 0 and (max_clusters is None or number < max_clusters):
        number += 1
        seed, others = unassigned[0], unassigned[1:]
        distances = _distances_to_seed(
            waiting[0], waiting[1:], metric=metric, max_distance=max_distance
        )
        joins = distances <= max_distance

        clusters[seed] = number
        seed_distances[seed] = 0
        clusters[others[joins]] = number
        seed_distances[others[joins]] = distances[joins]
        unassigned = others[~joins]
        waiting = waiting[1:][~joins]

        if progress is not None:
            progress(len(sequences) - len(unassigned), len(sequences))
    return clusters, seed_distances


def cluster(
    table: pd.DataFrame,
    *,
    max_distance: int = 7,
    metric: str = "levenshtein",
    min_reads: int = 10,
    max_clusters: int | None = None,
    progress: Callable[[int, int], None] | None = None,
) -> pd.DataFrame:
    """Group the sequences of a table into clusters of similar sequences.

    Sequences are taken most-read first, ties in alphabetical order. The first
    sequence not yet in a cluster is the seed of a new cluster, and every
    sequence not yet in a cluster within ``max_distance`` of that seed joins
    it. This repeats until every sequence is in a cluster.

    Parameters
    ----------
    table : pandas.DataFrame
        Table with ``sequence`` and ``reads`` columns, such as the result of
        :func:`fastaptamer.count`.
    max_distance : int, default 7
        Largest distance from the seed at which a sequence joins a cluster.
    metric : str, default "levenshtein"
        How the distance between two sequences is measured.

        - "levenshtein": substitutions, insertions and deletions count 1 each.
        - "hamming": substitutions count 1 each; a sequence never joins a seed
          of another length.
        - "damerau_levenshtein": as "levenshtein", and swapping two
          neighbouring letters counts 1.
        - "indel": insertions and deletions count 1 each, so a substitution
          counts 2.
    min_reads : int, default 10
        Sequences with fewer reads are left out of the result.
    max_clusters : int, optional
        Stop after this many clusters. The sequences left over stay in the
        result without a cluster.
    progress : callable, optional
        Called after each cluster as ``progress(done, total)``, with the
        number of sequences in a cluster so far and the number to cluster.

    Returns
    -------
    pandas.DataFrame
        The rows with at least ``min_reads`` reads, with all their columns,
        ordered by cluster and then rank in cluster, plus:

        - ``cluster``: the cluster number, from 1.
        - ``rank_in_cluster``: 1 for the seed, then the other members in the
          order they were taken.
        - ``seed_distance``: the distance to the seed.

        Sequences left over by ``max_clusters`` come last, with these three
        columns missing.

    Raises
    ------
    fastaptamer.errors.MissingColumnError
        If ``table`` has no ``sequence`` or no ``reads`` column.
    fastaptamer.errors.InvalidTableError
        If a value in ``sequence`` is missing or is not a str.
    ValueError
        If ``metric`` is an unknown name, ``max_distance`` or ``min_reads`` is
        below 0, or ``max_clusters`` is below 1.

    Notes
    -----
    Every cluster needs one pass over the sequences that are not in a cluster
    yet, so the run time grows with the number of clusters times the number
    of sequences. Raising ``min_reads`` or setting ``max_clusters`` keeps it
    short.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> path = fa.datasets.sample_fastq()
    >>> counts = fa.count(path)
    >>> clusters = fa.cluster(counts, max_distance=1, min_reads=1)
    >>> clusters[["sequence", "cluster", "seed_distance"]]
      sequence  cluster  seed_distance
    0   ACGTAC        1              0
    1   ACGTAA        1              1
    2   TTGTAC        2              0
    """
    require_columns(table, ["sequence", "reads"], caller="cluster")
    require_sequences(table, caller="cluster")
    if max_distance < 0:
        raise ValueError(f"max_distance must be 0 or more; got {max_distance!r}.")
    if min_reads < 0:
        raise ValueError(f"min_reads must be 0 or more; got {min_reads!r}.")
    if max_clusters is not None and max_clusters < 1:
        raise ValueError(
            f"max_clusters must be 1 or more, or None; got {max_clusters!r}."
        )
    _scorer(metric)  # raises ValueError for an unknown name

    result = (
        table.loc[table["reads"] >= min_reads]
        .sort_values(["reads", "sequence"], ascending=[False, True], kind="stable")
        .reset_index(drop=True)
    )
    clusters, seed_distances = _assign_clusters(
        result["sequence"].to_numpy(),
        max_distance=max_distance,
        metric=metric,
        max_clusters=max_clusters,
        progress=progress,
    )
    result["cluster"] = clusters
    result["seed_distance"] = seed_distances

    # A stable sort keeps the order the sequences were taken in within each
    # cluster; sequences without a cluster (NaN) go last.
    result = result.sort_values("cluster", kind="stable", ignore_index=True)
    result["rank_in_cluster"] = result.groupby("cluster").cumcount() + 1
    added = ["cluster", "rank_in_cluster", "seed_distance"]
    original = [name for name in table.columns if name not in added]
    return result[original + added].astype(
        {
            "cluster": "Int64",
            "rank_in_cluster": "Int64",
            "seed_distance": "Int64",
        }
    )
