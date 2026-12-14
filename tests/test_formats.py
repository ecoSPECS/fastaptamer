import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

import fastaptamer as fa
from fastaptamer.errors import MissingColumnError, UnsupportedFormatError

TINY = pd.DataFrame(
    {
        "sequence": ["ACGTAC", "ACGTAA", "TTGTAC"],
        "reads": [3, 1, 1],
        "rank": [1, 2, 2],
        "rpm": [600000.0, 200000.0, 200000.0],
        "length": [6, 6, 6],
    }
)


@pytest.mark.parametrize("name", ["counts.csv", "counts.tsv", "counts.parquet"])
def test_table_written_then_read_is_unchanged_at_full_precision(
    write_fastq, tmp_path, name
):
    # rpm 666666.66..., 333333.33...
    table = fa.count(write_fastq(["ACGT", "ACGT", "TTTT"]))
    fa.write_table(table, tmp_path / name)
    assert_frame_equal(fa.read_table(tmp_path / name), table, check_exact=True)


@pytest.mark.parametrize("name", ["clusters.csv", "clusters.tsv", "clusters.parquet"])
def test_cluster_table_with_an_unclustered_sequence_reads_back_with_integer_clusters(
    tmp_path, name
):
    table = TINY.assign(
        cluster=pd.array([1, 1, None], dtype="Int64"),
        rank_in_cluster=pd.array([1, 2, None], dtype="Int64"),
        seed_distance=pd.array([0, 1, None], dtype="Int64"),
    )
    fa.write_table(table, tmp_path / name)
    assert_frame_equal(fa.read_table(tmp_path / name), table, check_exact=True)


def test_write_fasta_uses_the_old_header_with_rpm_rounded_to_two_decimals(
    write_fastq, tmp_path
):
    table = fa.count(write_fastq(["ACGT", "ACGT", "TTTT"]))
    fa.write_fasta(table, tmp_path / "counts.fasta")
    assert (tmp_path / "counts.fasta").read_text() == (
        ">1-2-666666.67\nACGT\n>2-1-333333.33\nTTTT\n"
    )


def test_read_table_reads_count_fasta_including_perl_uniqueness_labels(tmp_path):
    path = tmp_path / "counts.fasta"
    path.write_text(
        ">1-3-600000.00\nACGTAC\n>2-1-200000.00\nACGTAA\n>2(2)-1-200000.00\nTTGTAC\n"
    )
    assert_frame_equal(fa.read_table(path), TINY)


def test_clustered_fasta_round_trips_with_nc_for_unclustered_sequences(tmp_path):
    text = (
        ">1-3-600000.00-1-1-0\nACGTAC\n"
        ">2-1-200000.00-1-2-1\nACGTAA\n"
        ">2-1-200000.00-NC-NC-NC\nTTGTAC\n"
    )
    path = tmp_path / "clusters.fasta"
    path.write_text(text)
    table = fa.read_table(path)
    expected = TINY.assign(
        cluster=pd.array([1, 1, None], dtype="Int64"),
        rank_in_cluster=pd.array([1, 2, None], dtype="Int64"),
        seed_distance=pd.array([0, 1, None], dtype="Int64"),
    )
    assert_frame_equal(table, expected)
    fa.write_fasta(table, tmp_path / "again.fasta")
    assert (tmp_path / "again.fasta").read_text() == text


def test_read_counts_rejects_a_table_without_count_columns(tmp_path):
    TINY.drop(columns="reads").to_csv(tmp_path / "bad.csv", index=False)
    with pytest.raises(MissingColumnError, match="reads"):
        fa.read_counts(tmp_path / "bad.csv")


@pytest.mark.parametrize("action", ["read", "write"])
def test_unknown_file_extension_is_refused(tmp_path, action):
    path = tmp_path / "counts.xlsx"
    with pytest.raises(UnsupportedFormatError, match="xlsx"):
        fa.read_table(path) if action == "read" else fa.write_table(TINY, path)
