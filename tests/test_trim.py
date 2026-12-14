import gzip

import pytest

import fastaptamer as fa


def test_trim_cuts_both_primers_off(write_fastq):
    aaaa = "ACGTACGTAC" + "AAAA" + "TTGGCCAATT"
    tttt = "ACGTACGTAC" + "TTTT" + "TTGGCCAATT"
    path = write_fastq([aaaa, aaaa, tttt])
    trimmed = fa.trim(path, five_prime="ACGTACGTAC", three_prime="TTGGCCAATT")
    result = fa.count(trimmed)
    assert result["sequence"].tolist() == ["AAAA", "TTTT"]
    assert result["reads"].tolist() == [2, 1]


@pytest.mark.parametrize("max_error_rate, reads", [(0.1, [2]), (0, [1])])
def test_trim_allows_errors_up_to_the_rate(write_fastq, max_error_rate, reads):
    exact = "ACGTACGTAC" + "AAAA" + "TTGGCCAATT"
    one_error = "ACGTTCGTAC" + "AAAA" + "TTGGCCAATT"
    path = write_fastq([exact, one_error])
    trimmed = fa.trim(
        path,
        five_prime="ACGTACGTAC",
        three_prime="TTGGCCAATT",
        max_error_rate=max_error_rate,
    )
    assert fa.count(trimmed)["reads"].tolist() == reads


def test_trim_drops_a_read_that_stops_early(write_fastq):
    full = "ACGTACGTAC" + "AAAA" + "TTGGCCAATT"
    short = "ACGTACGTAC" + "TTTT" + "TTGG"
    path = write_fastq([full, short])
    trimmed = fa.trim(path, five_prime="ACGTACGTAC", three_prime="TTGGCCAATT")
    assert fa.count(trimmed)["sequence"].tolist() == ["AAAA"]


def test_trim_drops_a_read_with_nothing_between(write_fastq):
    full = "ACGTACGTAC" + "AAAA" + "TTGGCCAATT"
    empty = "ACGTACGTAC" + "TTGGCCAATT"
    path = write_fastq([full, empty])
    trimmed = fa.trim(path, five_prime="ACGTACGTAC", three_prime="TTGGCCAATT")
    assert fa.count(trimmed)["sequence"].tolist() == ["AAAA"]


@pytest.mark.parametrize(
    "name, trimmed_name",
    [("r1.fastq", "r1.trimmed.fastq"), ("r1.fastq.gz", "r1.trimmed.fastq.gz")],
)
def test_trim_writes_next_to_the_input(tmp_path, name, trimmed_name):
    path = tmp_path / name
    opener = gzip.open if name.endswith(".gz") else open
    with opener(path, "wt") as handle:
        handle.write("@a\nACGTACGTACAAAATTGGCCAATT\n+\nIIIIIIIIIIIIIIIIIIIIIIII\n")
    trimmed = fa.trim(path, five_prime="ACGTACGTAC", three_prime="TTGGCCAATT")
    assert trimmed == tmp_path / trimmed_name
    assert fa.count(trimmed)["sequence"].tolist() == ["AAAA"]


def test_trim_writes_to_out_path(write_fastq, tmp_path):
    path = write_fastq(["ACGTACGTAC" + "AAAA" + "TTGGCCAATT"])
    out_path = tmp_path / "kept.fastq"
    trimmed = fa.trim(
        path, five_prime="ACGTACGTAC", three_prime="TTGGCCAATT", out_path=out_path
    )
    assert trimmed == out_path
    assert fa.count(out_path)["sequence"].tolist() == ["AAAA"]


def test_trim_rejects_reads_without_primers(write_fastq, tmp_path):
    path = write_fastq(["AAAAAAAAAAAAAAAAAAAA", "CCCCCCCCCCCCCCCCCCCC"])
    with pytest.raises(ValueError):
        fa.trim(path, five_prime="ACGTACGTAC", three_prime="TTGGCCAATT")
    assert not (tmp_path / "reads.trimmed.fastq").exists()


def test_trim_reports_a_cutadapt_error(write_fastq):
    path = write_fastq(["ACGTACGTAC" + "AAAA" + "TTGGCCAATT"])
    with pytest.raises(fa.errors.CutadaptError):
        fa.trim(path, five_prime="ACGT!", three_prime="TTGGCCAATT")


@pytest.mark.parametrize("max_error_rate", [-0.1, 1, 2])
def test_trim_rejects_an_error_rate_out_of_range(write_fastq, max_error_rate):
    path = write_fastq(["ACGTACGTAC" + "AAAA" + "TTGGCCAATT"])
    with pytest.raises(ValueError):
        fa.trim(
            path,
            five_prime="ACGTACGTAC",
            three_prime="TTGGCCAATT",
            max_error_rate=max_error_rate,
        )


def test_trim_rejects_a_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        fa.trim(
            tmp_path / "missing.fastq",
            five_prime="ACGTACGTAC",
            three_prime="TTGGCCAATT",
        )
