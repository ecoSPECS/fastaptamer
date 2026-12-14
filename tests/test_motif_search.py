import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

import fastaptamer as fa

TABLE = pd.DataFrame(
    {"sequence": ["AAGGGTT", "AAGAGTT", "CCCCCCC"], "reads": [5, 3, 1]}
)


def sequences(result):
    return result["sequence"].tolist()


def test_motif_search_keeps_matching_rows_with_all_their_columns():
    expected = pd.DataFrame({"sequence": ["AAGAGTT"], "reads": [3]})
    assert_frame_equal(fa.motif_search(TABLE, "GAG"), expected)


@pytest.mark.parametrize(
    "pattern, found",
    [
        ("GRG", ["AAGGGTT", "AAGAGTT"]),
        ("GNG", ["AAGGGTT", "AAGAGTT"]),
        ("SSS", ["AAGGGTT", "CCCCCCC"]),
        ("AAGB", ["AAGGGTT"]),
    ],
)
def test_motif_search_expands_degenerate_nucleotide_codes(pattern, found):
    assert sequences(fa.motif_search(TABLE, pattern)) == found


@pytest.mark.parametrize("match, found", [("all", []), ("any", ["AAGGGTT", "CCCCCCC"])])
def test_motif_search_requires_all_patterns_or_any_pattern(match, found):
    assert sequences(fa.motif_search(TABLE, ["GGG", "CCC"], match=match)) == found


def test_motif_search_treats_rna_dna_and_letter_case_as_the_same():
    table = pd.DataFrame({"sequence": ["aaggguu", "AAGGGTT"]})
    assert sequences(fa.motif_search(table, "GGGTT")) == ["aaggguu", "AAGGGTT"]
    assert sequences(fa.motif_search(table, "gggUU")) == ["aaggguu", "AAGGGTT"]


@pytest.mark.parametrize(
    "alphabet, found", [("nucleotide", ["AAGTA"]), ("amino_acid", ["RGD"])]
)
def test_motif_search_amino_acid_alphabet_reads_letters_literally(alphabet, found):
    table = pd.DataFrame({"sequence": ["AAGTA", "RGD"]})
    assert sequences(fa.motif_search(table, "RGD", alphabet=alphabet)) == found


def test_motif_search_matches_other_characters_literally():
    table = pd.DataFrame({"sequence": ["AC*", "ACG"]})
    assert sequences(fa.motif_search(table, "C*", alphabet="amino_acid")) == ["AC*"]


@pytest.mark.parametrize(
    "sequence, patterns, highlighted",
    [
        ("AGGAGGA", ["GG"], "A(GG)A(GG)A"),
        ("AAGGGTT", ["AGG", "GGT"], "A(AGGGT)T"),
        ("AGGGA", ["GG"], "A(GGG)A"),
    ],
)
def test_motif_search_highlight_wraps_matches_and_merges_overlaps(
    sequence, patterns, highlighted
):
    table = pd.DataFrame({"sequence": [sequence]})
    assert sequences(fa.motif_search(table, patterns, highlight=True)) == [highlighted]


@pytest.mark.parametrize(
    "patterns, kwargs",
    [
        ([], {}),
        ([""], {}),
        ("GGG", {"match": "some"}),
        ("GGG", {"alphabet": "dna"}),
    ],
)
def test_motif_search_rejects_empty_patterns_and_unknown_options(patterns, kwargs):
    with pytest.raises(ValueError):
        fa.motif_search(TABLE, patterns, **kwargs)
