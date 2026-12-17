import subprocess
import sys

import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

import fastaptamer as fa
from fastaptamer.cli import main


def test_version_prints_the_package_version(capsys):
    with pytest.raises(SystemExit) as stopped:
        main(["--version"])
    assert stopped.value.code == 0
    assert capsys.readouterr().out.strip() == fa.__version__


def test_trim_prints_the_file_it_wrote(write_fastq, tmp_path, capsys):
    path = write_fastq(["ACGTACGTAC" + "AAAA" + "TTGGCCAATT"])
    code = main(
        ["trim", str(path), "--five-prime", "ACGTACGTAC"]
        + ["--three-prime", "TTGGCCAATT"]
    )
    assert code == 0
    written = tmp_path / "reads.trimmed.fastq"
    assert capsys.readouterr().out.strip() == str(written)
    assert fa.count(written)["sequence"].tolist() == ["AAAA"]


def test_count_writes_the_count_table(write_fastq, tmp_path):
    path = write_fastq(["ACGT", "ACGT", "TTTT", "ACGT"])
    output = tmp_path / "counts.csv"
    code = main(["count", str(path), "-o", str(output)])
    assert code == 0
    expected = pd.DataFrame(
        {
            "sequence": ["ACGT", "TTTT"],
            "reads": [3, 1],
            "rank": [1, 2],
            "rpm": [750000.0, 250000.0],
        }
    )
    assert_frame_equal(fa.read_table(output), expected)


def test_cluster_writes_the_cluster_table(tmp_path):
    table = tmp_path / "counts.csv"
    table.write_text("sequence,reads\nAAAA,3\nAAAT,2\nCCCC,1\n")
    output = tmp_path / "clusters.csv"
    code = main(
        ["cluster", str(table), "-o", str(output)]
        + ["--max-distance", "1", "--min-reads", "1"]
    )
    assert code == 0
    expected = pd.DataFrame(
        {
            "sequence": ["AAAA", "AAAT", "CCCC"],
            "reads": [3, 2, 1],
            "cluster": [1, 1, 2],
            "rank_in_cluster": [1, 2, 1],
            "seed_distance": [0, 1, 0],
        }
    )
    assert_frame_equal(fa.read_table(output), expected)


@pytest.mark.parametrize(
    "patterns", [["-p", "AA,CC"], ["-p", "AA", "-p", "CC"]], ids=["commas", "repeated"]
)
def test_motif_search_takes_patterns_repeated_or_with_commas(tmp_path, patterns):
    table = tmp_path / "counts.csv"
    table.write_text("sequence,reads\nAAGG,3\nCCTT,2\nGGTT,1\n")
    output = tmp_path / "found.csv"
    code = main(
        ["motif-search", str(table), "-o", str(output), "--match", "any"] + patterns
    )
    assert code == 0
    expected = pd.DataFrame({"sequence": ["AAGG", "CCTT"], "reads": [3, 2]})
    assert_frame_equal(fa.read_table(output), expected)


def test_enrich_names_the_rounds_in_order(tmp_path):
    first = tmp_path / "first.csv"
    first.write_text("sequence,rpm\nAAAA,100.0\nCCCC,400.0\n")
    second = tmp_path / "second.csv"
    second.write_text("sequence,rpm\nAAAA,200.0\nCCCC,200.0\n")
    output = tmp_path / "enriched.csv"
    code = main(
        ["enrich", str(first), str(second), "--names", "r1,r2", "-o", str(output)]
    )
    assert code == 0
    expected = pd.DataFrame(
        {
            "round": ["r1", "r1", "r2", "r2"],
            "sequence": ["AAAA", "CCCC", "AAAA", "CCCC"],
            "rpm": [100.0, 400.0, 200.0, 200.0],
            "enrichment": [None, None, 2.0, 0.5],
            "log2_enrichment": [None, None, 1.0, -1.0],
        }
    )
    assert_frame_equal(fa.read_table(output), expected)


@pytest.mark.parametrize("names", ["r1", "r1,r2,r3", "r1,r1"])
def test_enrich_needs_one_distinct_name_per_table(tmp_path, capsys, names):
    first = tmp_path / "first.csv"
    first.write_text("sequence,rpm\nAAAA,100.0\n")
    second = tmp_path / "second.csv"
    second.write_text("sequence,rpm\nAAAA,200.0\n")
    output = tmp_path / "enriched.csv"
    code = main(
        ["enrich", str(first), str(second), "--names", names, "-o", str(output)]
    )
    assert code == 1
    assert capsys.readouterr().err.startswith("Error:")
    assert not output.exists()


def test_a_library_error_prints_one_line_and_returns_1(tmp_path, capsys):
    missing = tmp_path / "missing.fastq"
    output = tmp_path / "counts.csv"
    code = main(["count", str(missing), "-o", str(output)])
    assert code == 1
    err = capsys.readouterr().err
    assert err.startswith("Error:")
    assert "missing.fastq" in err
    assert len(err.splitlines()) == 1


def test_import_does_not_load_matplotlib():
    # A fresh interpreter, so other tests can't have loaded it already.
    code = "import sys, fastaptamer; print('matplotlib' in sys.modules)"
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True
    )
    assert result.stdout.strip() == "False"
