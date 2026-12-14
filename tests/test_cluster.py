import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

import fastaptamer as fa


@pytest.fixture
def counts():
    return pd.DataFrame(
        {
            "sequence": ["AAAA", "AAAT", "CCCC", "AATT", "CCCG", "GGGG"],
            "reads": [100, 50, 40, 20, 10, 5],
        }
    )


def test_cluster_groups_sequences_by_distance_to_the_most_read_seed(counts):
    # AATT is 1 edit from AAAT but 2 from the seed AAAA, so it is not in cluster 1.
    expected = pd.DataFrame(
        {
            "sequence": ["AAAA", "AAAT", "CCCC", "CCCG", "AATT", "GGGG"],
            "reads": [100, 50, 40, 10, 20, 5],
            "cluster": [1, 1, 2, 2, 3, 4],
            "rank_in_cluster": [1, 2, 1, 2, 1, 1],
            "seed_distance": [0, 1, 0, 1, 0, 0],
        }
    ).astype({"cluster": "Int64", "rank_in_cluster": "Int64", "seed_distance": "Int64"})
    assert_frame_equal(fa.cluster(counts, max_distance=1, min_reads=1), expected)


def test_cluster_on_a_clustered_table_replaces_the_cluster_columns(counts):
    first = fa.cluster(counts, max_distance=1, min_reads=1)
    assert_frame_equal(fa.cluster(first, max_distance=1, min_reads=1), first)


def test_cluster_result_does_not_depend_on_input_row_order(counts):
    shuffled = counts.iloc[[3, 5, 0, 4, 2, 1]].reset_index(drop=True)
    assert_frame_equal(
        fa.cluster(shuffled, max_distance=1, min_reads=1),
        fa.cluster(counts, max_distance=1, min_reads=1),
    )


def test_cluster_leaves_sequences_unassigned_once_max_clusters_is_reached(counts):
    result = fa.cluster(counts, max_distance=1, min_reads=1, max_clusters=1)
    expected = pd.DataFrame(
        {
            "cluster": [1, 1, pd.NA, pd.NA, pd.NA, pd.NA],
            "rank_in_cluster": [1, 2, pd.NA, pd.NA, pd.NA, pd.NA],
            "seed_distance": [0, 1, pd.NA, pd.NA, pd.NA, pd.NA],
        }
    ).astype({"cluster": "Int64", "rank_in_cluster": "Int64", "seed_distance": "Int64"})
    assert list(result["sequence"]) == ["AAAA", "AAAT", "CCCC", "AATT", "CCCG", "GGGG"]
    assert_frame_equal(
        result[["cluster", "rank_in_cluster", "seed_distance"]], expected
    )


def test_cluster_drops_sequences_with_fewer_than_min_reads(counts):
    result = fa.cluster(counts, max_distance=1, min_reads=20)
    assert result["sequence"].tolist() == ["AAAA", "AAAT", "CCCC", "AATT"]


@pytest.mark.parametrize(
    "metric, clusters", [("levenshtein", [1, 1, 1]), ("hamming", [1, 1, 2])]
)
def test_cluster_hamming_never_joins_sequences_of_different_length(metric, clusters):
    table = pd.DataFrame({"sequence": ["AAAA", "AAAT", "AAA"], "reads": [10, 5, 3]})
    result = fa.cluster(table, max_distance=1, min_reads=1, metric=metric)
    assert result["cluster"].tolist() == clusters


def test_cluster_reports_progress_after_each_cluster(counts):
    calls = []
    fa.cluster(
        counts,
        max_distance=1,
        min_reads=1,
        progress=lambda done, total: calls.append((done, total)),
    )
    assert calls == [(2, 6), (4, 6), (5, 6), (6, 6)]


def test_cluster_with_no_sequence_above_min_reads_gives_an_empty_table(counts):
    result = fa.cluster(counts, min_reads=1000)
    added = ["cluster", "rank_in_cluster", "seed_distance"]
    assert len(result) == 0
    assert list(result) == list(counts) + added


@pytest.mark.parametrize(
    "kwargs",
    [
        {"metric": "euclidean"},
        {"metric": "euclidean", "min_reads": 1000},
        {"max_distance": -1},
        {"min_reads": -1},
        {"max_clusters": 0},
    ],
)
def test_cluster_rejects_unknown_metrics_and_impossible_settings(counts, kwargs):
    with pytest.raises(ValueError):
        fa.cluster(counts, **kwargs)


@pytest.mark.parametrize("column", ["sequence", "reads"])
def test_cluster_rejects_a_table_without_a_needed_column(counts, column):
    with pytest.raises(fa.errors.MissingColumnError, match=column):
        fa.cluster(counts.drop(columns=column))


@pytest.mark.parametrize("value", [None, 5])
def test_cluster_rejects_a_sequence_that_is_missing_or_not_text(value):
    table = pd.DataFrame({"sequence": ["AAAA", value], "reads": [100, 50]})
    with pytest.raises(fa.errors.InvalidTableError, match="sequence"):
        fa.cluster(table)


def test_cluster_leaves_the_input_table_unchanged(counts):
    before = counts.copy()
    fa.cluster(counts, max_distance=1, min_reads=1)
    assert_frame_equal(counts, before)
