import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

import fastaptamer as fa


@pytest.fixture
def counts():
    return pd.DataFrame(
        {"sequence": ["AAGGGTT", "AAGAGTT", "CCCCCCC"], "reads": [5, 3, 1]}
    )


def test_motif_search_keeps_matching_rows_with_all_their_columns(counts):
    expected = pd.DataFrame({"sequence": ["AAGAGTT"], "reads": [3]})
    assert_frame_equal(fa.motif_search(counts, "GAG"), expected)


@pytest.mark.parametrize(
    "pattern, found",
    [
        ("GRG", ["AAGGGTT", "AAGAGTT"]),
        ("GNG", ["AAGGGTT", "AAGAGTT"]),
        ("SSS", ["AAGGGTT", "CCCCCCC"]),
        ("AAGB", ["AAGGGTT"]),
    ],
)
def test_motif_search_expands_degenerate_nucleotide_codes(counts, pattern, found):
    result = fa.motif_search(counts, pattern)
    assert result["sequence"].tolist() == found


@pytest.mark.parametrize("match, found", [("all", []), ("any", ["AAGGGTT", "CCCCCCC"])])
def test_motif_search_requires_all_patterns_or_any_pattern(counts, match, found):
    result = fa.motif_search(counts, ["GGG", "CCC"], match=match)
    assert result["sequence"].tolist() == found


@pytest.mark.parametrize("pattern", ["GGGTT", "gggUU"])
def test_motif_search_treats_rna_dna_and_letter_case_as_the_same(pattern):
    table = pd.DataFrame({"sequence": ["aaggguu", "AAGGGTT"]})
    result = fa.motif_search(table, pattern)
    assert result["sequence"].tolist() == ["aaggguu", "AAGGGTT"]


@pytest.mark.parametrize("degenerate, found", [(True, ["AAGTA"]), (False, ["RGD"])])
def test_motif_search_without_degenerate_codes_reads_letters_literally(
    degenerate, found
):
    table = pd.DataFrame({"sequence": ["AAGTA", "RGD"]})
    result = fa.motif_search(table, "RGD", degenerate=degenerate)
    assert result["sequence"].tolist() == found


def test_motif_search_matches_other_characters_literally():
    table = pd.DataFrame({"sequence": ["AC*", "ACG"]})
    result = fa.motif_search(table, "C*", degenerate=False)
    assert result["sequence"].tolist() == ["AC*"]


@pytest.mark.parametrize(
    "sequence, patterns, highlighted",
    [
        ("AGGAGGA", ["GG"], "A(GG)A(GG)A"),
        ("AAGGGTT", ["AGG", "GGT"], "A(AGGGT)T"),
        ("AGGGA", ["GG"], "A(GGG)A"),
        ("AAGG", ["GG"], "AA(GG)"),
    ],
)
def test_motif_search_highlight_wraps_matches_and_merges_overlaps(
    sequence, patterns, highlighted
):
    table = pd.DataFrame({"sequence": [sequence]})
    result = fa.motif_search(table, patterns, highlight=True)
    assert result["sequence"].tolist() == [highlighted]


def test_motif_search_highlight_keeps_the_letter_case_of_the_sequence():
    table = pd.DataFrame({"sequence": ["aagggtt"]})
    result = fa.motif_search(table, "GGG", highlight=True)
    assert result["sequence"].tolist() == ["aa(ggg)tt"]


def test_motif_search_highlight_leaves_the_input_table_unchanged(counts):
    before = counts.copy()
    fa.motif_search(counts, "GGG", highlight=True)
    assert_frame_equal(counts, before)


def test_motif_search_on_a_table_without_rows_returns_a_table_without_rows():
    table = pd.DataFrame(
        {"sequence": pd.Series([], dtype="str"), "reads": pd.Series([], dtype="int64")}
    )
    assert_frame_equal(fa.motif_search(table, "GGG"), table)


@pytest.mark.parametrize(
    "patterns, kwargs",
    [
        ([], {}),
        ([""], {}),
        ("GGG", {"match": "some"}),
    ],
)
def test_motif_search_rejects_empty_patterns_and_unknown_options(
    counts, patterns, kwargs
):
    with pytest.raises(ValueError):
        fa.motif_search(counts, patterns, **kwargs)


def test_motif_search_rejects_a_table_without_a_sequence_column():
    table = pd.DataFrame({"reads": [1]})
    with pytest.raises(fa.errors.MissingColumnError, match="sequence"):
        fa.motif_search(table, "GGG")


@pytest.mark.parametrize("value", [None, 5])
def test_motif_search_rejects_a_sequence_that_is_missing_or_not_text(value):
    table = pd.DataFrame({"sequence": ["AAGGGTT", value]})
    with pytest.raises(fa.errors.InvalidTableError, match="sequence"):
        fa.motif_search(table, "GGG")
