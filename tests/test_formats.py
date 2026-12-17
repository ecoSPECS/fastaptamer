import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

import fastaptamer as fa
from fastaptamer.errors import FileFormatError, UnsupportedFormatError


@pytest.fixture
def counts():
    return pd.DataFrame(
        {
            "sequence": ["ACGTAC", "ACGTAA", "TTGTAC"],
            "reads": [3, 1, 1],
            "rank": [1, 2, 2],
            "rpm": [600000.0, 200000.0, 200000.0],
        }
    )


def test_table_round_trips_at_full_precision(write_fastq, tmp_path):
    # rpm 666666.66..., 333333.33...
    table = fa.count(write_fastq(["ACGT", "ACGT", "TTTT"]))
    fa.write_table(table, tmp_path / "counts.csv")
    assert_frame_equal(fa.read_table(tmp_path / "counts.csv"), table, check_exact=True)


def test_cluster_columns_read_back_as_integers(counts, tmp_path):
    table = counts.assign(
        cluster=pd.array([1, 1, None], dtype="Int64"),
        rank_in_cluster=pd.array([1, 2, None], dtype="Int64"),
        seed_distance=pd.array([0, 1, None], dtype="Int64"),
    )
    fa.write_table(table, tmp_path / "clusters.csv")
    assert_frame_equal(
        fa.read_table(tmp_path / "clusters.csv"), table, check_exact=True
    )


def test_write_table_rounds_rpm_in_fasta_headers(write_fastq, tmp_path):
    table = fa.count(write_fastq(["ACGT", "ACGT", "TTTT"]))
    fa.write_table(table, tmp_path / "counts.fasta")
    assert (tmp_path / "counts.fasta").read_text() == (
        ">1-2-666666.67\nACGT\n>2-1-333333.33\nTTTT\n"
    )


def test_read_table_reads_suffixed_fasta_ranks(counts, tmp_path):
    path = tmp_path / "counts.fasta"
    path.write_text(
        ">1-3-600000.00\nACGTAC\n>2-1-200000.00\nACGTAA\n>2(2)-1-200000.00\nTTGTAC\n"
    )
    assert_frame_equal(fa.read_table(path), counts)


def test_clustered_fasta_round_trips_with_nc(counts, tmp_path):
    text = (
        ">1-3-600000.00-1-1-0\nACGTAC\n"
        ">2-1-200000.00-1-2-1\nACGTAA\n"
        ">2-1-200000.00-NC-NC-NC\nTTGTAC\n"
    )
    path = tmp_path / "clusters.fasta"
    path.write_text(text)
    table = fa.read_table(path)
    expected = counts.assign(
        cluster=pd.array([1, 1, None], dtype="Int64"),
        rank_in_cluster=pd.array([1, 2, None], dtype="Int64"),
        seed_distance=pd.array([0, 1, None], dtype="Int64"),
    )
    assert_frame_equal(table, expected)
    fa.write_table(table, tmp_path / "again.fasta")
    assert (tmp_path / "again.fasta").read_text() == text


@pytest.mark.parametrize("action", ["read", "write"])
def test_unknown_file_extension_is_refused(counts, tmp_path, action):
    path = tmp_path / "counts.xlsx"
    with pytest.raises(UnsupportedFormatError, match="xlsx"):
        fa.read_table(path) if action == "read" else fa.write_table(counts, path)


def test_read_table_joins_multiline_fasta_sequences(tmp_path):
    path = tmp_path / "counts.fasta"
    path.write_text(">1-3-750000.00\nACG\nTAC\n>2-1-250000.00\nTTTT\n")
    expected = pd.DataFrame(
        {
            "sequence": ["ACGTAC", "TTTT"],
            "reads": [3, 1],
            "rank": [1, 2],
            "rpm": [750000.0, 250000.0],
        }
    )
    assert_frame_equal(fa.read_table(path), expected)


@pytest.mark.parametrize(
    "second_header", [">2-x-250000.00", ">2-1-250000.00-1-1-0"], ids=["bad", "mixed"]
)
def test_read_table_names_the_bad_fasta_line(tmp_path, second_header):
    path = tmp_path / "counts.fasta"
    path.write_text(f">1-3-750000.00\nACGTAC\n{second_header}\nTTTT\n")
    with pytest.raises(FileFormatError, match="line 3"):
        fa.read_table(path)


def test_read_table_refuses_fasta_without_counts(tmp_path):
    path = tmp_path / "reads.fasta"
    path.write_text(">seq1\nACGT\n")
    with pytest.raises(FileFormatError, match="line 1"):
        fa.read_table(path)
