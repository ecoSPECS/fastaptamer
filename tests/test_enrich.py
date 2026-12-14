import pandas as pd
import pytest
from pandas.testing import assert_frame_equal, assert_series_equal

import fastaptamer as fa


@pytest.fixture
def rounds():
    return {
        "r1": pd.DataFrame(
            {
                "sequence": ["AAAA", "CCCC", "GGGG"],
                "reads": [6, 3, 1],
                "rpm": [600000.0, 300000.0, 100000.0],
            }
        ),
        "r2": pd.DataFrame(
            {
                "sequence": ["CCCC", "AAAA", "TTTT"],
                "reads": [6, 3, 1],
                "rpm": [600000.0, 300000.0, 100000.0],
            }
        ),
    }


def test_enrich_divides_rpm_by_rpm_in_the_round_before(rounds):
    expected = pd.DataFrame(
        {
            "round": ["r1", "r1", "r2", "r2"],
            "sequence": ["AAAA", "CCCC", "CCCC", "AAAA"],
            "reads": [6, 3, 6, 3],
            "rpm": [600000.0, 300000.0, 600000.0, 300000.0],
            "enrichment": [None, None, 2.0, 0.5],
            "log2_enrichment": [None, None, 1.0, -1.0],
        }
    )
    assert_frame_equal(fa.enrich(rounds), expected)


def test_enrich_keep_missing_keeps_every_row(rounds):
    result = fa.enrich(rounds, keep_missing=True)
    expected = pd.DataFrame(
        {
            "round": ["r1", "r1", "r1", "r2", "r2", "r2"],
            "sequence": ["AAAA", "CCCC", "GGGG", "CCCC", "AAAA", "TTTT"],
            "enrichment": [None, None, None, 2.0, 0.5, None],
        }
    )
    assert_frame_equal(result[["round", "sequence", "enrichment"]], expected)


def test_enrich_compares_only_neighbouring_rounds():
    rounds = {
        "r1": pd.DataFrame({"sequence": ["AAAA", "CCCC"], "rpm": [100.0, 200.0]}),
        "r2": pd.DataFrame({"sequence": ["AAAA"], "rpm": [200.0]}),
        "r3": pd.DataFrame({"sequence": ["AAAA", "CCCC"], "rpm": [800.0, 400.0]}),
    }
    result = fa.enrich(rounds, keep_missing=True)
    # CCCC is absent from r2, so its r3 row is not compared with r1.
    expected = pd.Series([None, None, 2.0, 4.0, None], name="enrichment")
    assert_series_equal(result["enrichment"], expected)


def test_enrich_keeps_a_column_only_one_round_has(rounds):
    rounds["r2"]["cluster"] = [1, 2, 3]
    result = fa.enrich(rounds)
    expected = pd.Series([None, None, 1.0, 2.0], name="cluster")
    assert_series_equal(result["cluster"], expected)


def test_enrich_rejects_a_repeated_sequence(rounds):
    rounds["r2"] = pd.DataFrame({"sequence": ["CCCC", "CCCC"], "rpm": [1.0, 2.0]})
    with pytest.raises(fa.errors.InvalidTableError, match="r2"):
        fa.enrich(rounds)


def test_enrich_rejects_a_single_round(rounds):
    with pytest.raises(ValueError):
        fa.enrich({"r1": rounds["r1"]})


def test_enrich_rejects_a_list_of_rounds(rounds):
    with pytest.raises(TypeError):
        fa.enrich([rounds["r1"], rounds["r2"]])  # ty: ignore[invalid-argument-type]


@pytest.mark.parametrize("column", ["sequence", "rpm"])
def test_enrich_rejects_a_missing_column(rounds, column):
    rounds["r2"] = rounds["r2"].drop(columns=column)
    with pytest.raises(fa.errors.MissingColumnError, match=column):
        fa.enrich(rounds)
