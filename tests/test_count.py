import gzip

import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

import fastaptamer as fa
from fastaptamer.errors import FileFormatError


def test_count_gives_reads_rank_rpm_and_length_per_unique_sequence(write_fastq):
    path = write_fastq(["ACGTAC", "TTGT", "ACGTAC", "ACGTAC"])
    expected = pd.DataFrame(
        {
            "sequence": ["ACGTAC", "TTGT"],
            "reads": [3, 1],
            "rank": [1, 2],
            "rpm": [750000.0, 250000.0],
            "length": [6, 4],
        }
    )
    assert_frame_equal(fa.count(path), expected)


def test_count_tied_sequences_share_a_rank_and_are_ordered_alphabetically(write_fastq):
    path = write_fastq(["TTTT", "CCCC", "AAAA", "AAAA", "CCCC", "GGGG", "AAAA", "TTTT"])
    result = fa.count(path)
    assert result["sequence"].tolist() == ["AAAA", "CCCC", "TTTT", "GGGG"]
    assert result["rank"].tolist() == [1, 2, 2, 4]


@pytest.mark.parametrize(
    "name, text",
    [
        ("reads.fasta", ">a\nACGT\n>b\nACGT\n>c\nTTTT\n"),
        ("wrapped.fasta", ">a\nAC\nGT\n>b\nACGT\n>c\nTT\nTT\n"),
        (
            "crlf.fastq",
            "@a\r\nACGT\r\n+\r\nIIII\r\n@b\r\nACGT\r\n+\r\nIIII\r\n"
            "@c\r\nTTTT\r\n+\r\nIIII\r\n",
        ),
    ],
)
def test_count_reads_fasta_wrapped_fasta_and_windows_line_endings(tmp_path, name, text):
    path = tmp_path / name
    path.write_bytes(text.encode())
    result = fa.count(path)
    assert result["sequence"].tolist() == ["ACGT", "TTTT"]
    assert result["reads"].tolist() == [2, 1]


def test_count_reads_gzipped_files(tmp_path):
    path = tmp_path / "reads.fastq.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("@a\nACGT\n+\nIIII\n@b\nACGT\n+\nIIII\n")
    assert fa.count(path)["reads"].tolist() == [2]


def test_count_reverse_complement_counts_the_opposite_strand(write_fastq):
    path = write_fastq(["AACG", "AACG", "ACUN"])
    result = fa.count(path, reverse_complement=True)
    assert result["sequence"].tolist() == ["CGTT", "NAGT"]


def test_count_empty_file_gives_an_empty_table_with_all_columns(tmp_path):
    path = tmp_path / "empty.fastq"
    path.write_text("")
    result = fa.count(path)
    assert result.columns.tolist() == ["sequence", "reads", "rank", "rpm", "length"]
    assert len(result) == 0


@pytest.mark.parametrize(
    "text",
    ["@a\nACGT\n+\nIIII\n@b\nACGT\n", "this is not a sequence file\n"],
    ids=["truncated_fastq", "not_a_sequence_file"],
)
def test_count_rejects_files_that_are_not_complete_fastq_or_fasta(tmp_path, text):
    path = tmp_path / "bad.fastq"
    path.write_text(text)
    with pytest.raises(FileFormatError, match="bad.fastq"):
        fa.count(path)
