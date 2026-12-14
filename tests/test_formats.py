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
            "length": [6, 6, 6],
        }
    )


def test_table_written_then_read_is_unchanged_at_full_precision(write_fastq, tmp_path):
    # rpm 666666.66..., 333333.33...
    table = fa.count(write_fastq(["ACGT", "ACGT", "TTTT"]))
    fa.write_table(table, tmp_path / "counts.csv")
    assert_frame_equal(fa.read_table(tmp_path / "counts.csv"), table, check_exact=True)


def test_cluster_table_with_an_unclustered_sequence_reads_back_with_integer_clusters(
    counts, tmp_path
):
    table = counts.assign(
        cluster=pd.array([1, 1, None], dtype="Int64"),
        rank_in_cluster=pd.array([1, 2, None], dtype="Int64"),
        seed_distance=pd.array([0, 1, None], dtype="Int64"),
    )
    fa.write_table(table, tmp_path / "clusters.csv")
    assert_frame_equal(
        fa.read_table(tmp_path / "clusters.csv"), table, check_exact=True
    )


def test_write_table_writes_fasta_headers_with_rpm_rounded_to_two_decimals(
    write_fastq, tmp_path
):
    table = fa.count(write_fastq(["ACGT", "ACGT", "TTTT"]))
    fa.write_table(table, tmp_path / "counts.fasta")
    assert (tmp_path / "counts.fasta").read_text() == (
        ">1-2-666666.67\nACGT\n>2-1-333333.33\nTTTT\n"
    )


def test_read_table_reads_count_fasta_including_suffixed_ranks(counts, tmp_path):
    path = tmp_path / "counts.fasta"
    path.write_text(
        ">1-3-600000.00\nACGTAC\n>2-1-200000.00\nACGTAA\n>2(2)-1-200000.00\nTTGTAC\n"
    )
    assert_frame_equal(fa.read_table(path), counts)


def test_clustered_fasta_round_trips_with_nc_for_unclustered_sequences(
    counts, tmp_path
):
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


def test_read_table_refuses_a_fasta_file_without_counts_in_its_headers(tmp_path):
    path = tmp_path / "reads.fasta"
    path.write_text(">seq1\nACGT\n")
    with pytest.raises(FileFormatError, match="line 1"):
        fa.read_table(path)
