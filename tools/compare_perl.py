# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
"""Run the Perl FASTAptamer scripts and fastaptamer on the same data and compare.

The four rounds DRR201870-DRR201873 are downloaded from ENA into the cache
folder and trimmed once with fa.trim. Both tools then get the same trimmed
reads, and for each analysis the script prints how many rows agree and writes
the rows that differ to CSV files in <cache>/reports.

Run it from anywhere:

    python tools/compare_perl.py --cache ~/.cache/fastaptamer-crosscheck

The Perl scripts are not in git; see AGENTS.md for how to get them.
"""

import argparse
import subprocess
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

import fastaptamer as fa


def fetch(url: str) -> bytes:
    """Return the contents at ``url``.

    ENA's servers often drop a connection, so a failed attempt is tried again,
    up to five times.
    """
    attempt = 1
    while True:
        try:
            with urllib.request.urlopen(url, timeout=120) as response:
                return response.read()
        except OSError as error:
            if attempt == 5:
                raise
            print(f"  {error}; trying again in 10 s")
            time.sleep(10)
            attempt += 1


def download(accession: str, cache: Path) -> Path:
    """Download the reads of one run from ENA, unless they are already there."""
    path = cache / f"{accession}.fastq.gz"
    if path.exists():
        return path
    query = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport"
        f"?accession={accession}&result=read_run&fields=fastq_ftp"
    )
    # A header line, then "run_accession<TAB>fastq_ftp" for the run.
    lines = fetch(query).decode().splitlines()
    ftp_path = lines[1].split("\t")[1]
    print(f"downloading {accession} from {ftp_path}")
    # Write under another name first, so a broken write is not reused.
    partial = cache / f"{accession}.fastq.gz.part"
    partial.write_bytes(fetch(f"https://{ftp_path}"))
    partial.rename(path)
    return path


def run_perl(perl_dir: Path, script: str, *arguments: str | Path) -> float:
    """Run one of the Perl scripts quietly and return how many seconds it took."""
    command = ["perl", str(perl_dir / script), *map(str, arguments), "-q"]
    start = time.perf_counter()
    subprocess.run(command, check=True)
    return time.perf_counter() - start


def compare(
    name: str,
    perl: pd.DataFrame,
    ours: pd.DataFrame,
    keys: list[str],
    columns: list[str],
    reports: Path,
) -> None:
    """Match the rows of two tables on ``keys`` and report where they differ.

    Prints the number of rows only in Perl, only in ours, in both with a
    different value per column, and in both that agree. Numbers are equal if
    they agree to 12 significant digits, or are both missing. The rows that
    are not in both, or differ, go to ``reports/<name>.csv``.
    """
    matched = perl[keys + columns].merge(
        ours[keys + columns],
        on=keys,
        how="outer",
        suffixes=("_perl", "_ours"),
        indicator="found",
    )
    matched["found"] = matched["found"].map(
        {"left_only": "only in Perl", "right_only": "only in ours", "both": "both"}
    )
    only_perl = matched["found"] == "only in Perl"
    only_ours = matched["found"] == "only in ours"
    in_both = matched["found"] == "both"

    print(f"\n{name}")
    print(f"  rows only in Perl: {only_perl.sum()}")
    print(f"  rows only in ours: {only_ours.sum()}")
    differs = pd.Series(False, index=matched.index)
    for column in columns:
        in_perl = matched[f"{column}_perl"].astype("float64")
        in_ours = matched[f"{column}_ours"].astype("float64")
        same = np.isclose(in_perl, in_ours, rtol=1e-12, atol=0, equal_nan=True)
        print(f"  rows in both, {column} differs: {(in_both & ~same).sum()}")
        differs |= in_both & ~same
    print(f"  rows in both that agree: {(in_both & ~differs).sum()}")

    different = matched[only_perl | only_ours | differs]
    if len(different) > 0:
        path = reports / f"{name}.csv"
        different.to_csv(path, index=False)
        print(f"  written to {path}")


def compare_count(
    perl_dir: Path, trimmed: dict[str, Path], folder: Path, reports: Path
) -> dict[str, pd.DataFrame]:
    """Compare fastaptamer_count with fa.count on every round.

    Perl writes rpm with two decimals, so ours is rounded the same way before
    the comparison. Returns our count table of each round.
    """
    perl_tables = []
    our_tables = []
    counts = {}
    for name, path in trimmed.items():
        out = folder / f"{name}.perl_count.fasta"
        perl_seconds = run_perl(perl_dir, "fastaptamer_count", "-i", path, "-o", out)
        perl_tables.append(fa.read_table(out).assign(round=name))

        start = time.perf_counter()
        counts[name] = fa.count(path)
        our_seconds = time.perf_counter() - start
        our_tables.append(counts[name].assign(round=name))
        print(f"count {name}: Perl {perl_seconds:.1f} s, ours {our_seconds:.1f} s")

    perl = pd.concat(perl_tables)
    ours = pd.concat(our_tables)
    ours["rpm"] = ours["rpm"].round(2)
    compare(
        "count", perl, ours, ["round", "sequence"], ["reads", "rank", "rpm"], reports
    )
    return counts


def read_perl_search(path: Path) -> list[str]:
    """Return the sequences in a fastaptamer_search output file.

    The file has a banner, then each hit as its FASTA header and sequence.
    """
    lines = path.read_text().splitlines()
    return [lines[i + 1] for i, line in enumerate(lines) if line.startswith(">")]


def compare_search(
    perl_dir: Path,
    counts: pd.DataFrame,
    count_file: Path,
    searches: list[list[str]],
    folder: Path,
    reports: Path,
) -> None:
    """Compare fastaptamer_search with fa.motif_search on one round.

    Each search is a list of patterns that must all be found. Compares which
    sequences come back.
    """
    perl_tables = []
    our_tables = []
    for patterns in searches:
        label = "+".join(patterns)
        out = folder / f"search_{label}.txt"
        arguments = ["-i", count_file, "-o", out]
        for pattern in patterns:
            arguments += ["-p", pattern]
        perl_seconds = run_perl(perl_dir, "fastaptamer_search", *arguments)
        found = read_perl_search(out)
        perl_tables.append(pd.DataFrame({"search": label, "sequence": found}))

        start = time.perf_counter()
        hits = fa.motif_search(counts, patterns)
        our_seconds = time.perf_counter() - start
        our_tables.append(pd.DataFrame({"search": label, "sequence": hits["sequence"]}))
        print(f"search {label}: Perl {perl_seconds:.1f} s, ours {our_seconds:.1f} s")

    perl = pd.concat(perl_tables)
    ours = pd.concat(our_tables)
    compare("search", perl, ours, ["search", "sequence"], [], reports)


def compare_cluster(
    perl_dir: Path,
    counts: dict[str, pd.DataFrame],
    count_files: dict[str, Path],
    reads_above: int,
    folder: Path,
    reports: Path,
) -> None:
    """Compare fastaptamer_cluster -d 7 with fa.cluster(max_distance=7) per round.

    Perl's ``-f N`` keeps sequences with more than N reads and ``min_reads``
    keeps those with at least that many, so ours gets ``min_reads=N + 1``.
    Both cluster the same count table, in the same order.
    """
    perl_tables = []
    our_tables = []
    for name, table in counts.items():
        out = folder / f"{name}.perl_cluster.fasta"
        perl_seconds = run_perl(
            perl_dir,
            "fastaptamer_cluster",
            "-i",
            count_files[name],
            "-o",
            out,
            "-d",
            "7",
            "-f",
            str(reads_above),
        )
        perl_tables.append(fa.read_table(out).assign(round=name))

        start = time.perf_counter()
        clusters = fa.cluster(table, max_distance=7, min_reads=reads_above + 1)
        our_seconds = time.perf_counter() - start
        our_tables.append(clusters.assign(round=name))
        print(f"cluster {name}: Perl {perl_seconds:.1f} s, ours {our_seconds:.1f} s")

    perl = pd.concat(perl_tables)
    ours = pd.concat(our_tables)
    columns = ["cluster", "rank_in_cluster", "seed_distance"]
    compare("cluster", perl, ours, ["round", "sequence"], columns, reports)


def read_perl_enrich(path: Path, names: list[str]) -> pd.DataFrame:
    """Turn a fastaptamer_enrich output file for three rounds into a long table.

    Perl writes one row per sequence with the columns of each round x, y and
    z side by side. This gives one row per sequence and round, as fa.enrich
    does: round y gets "Enrichment (y/x)" and round z "Enrichment (z/y)".
    The "Enrichment (z/x)" column has no counterpart and is left out.
    """
    wide = pd.read_csv(path, sep="\t", dtype={"Sequence": "str"})
    enrichment_columns = [None, "Enrichment (y/x)", "Enrichment (z/y)"]
    parts = []
    for letter, name, enrichment in zip("xyz", names, enrichment_columns, strict=True):
        present = wide[wide[f"Reads ({letter})"].notna()]
        part = pd.DataFrame(
            {
                "round": name,
                "sequence": present["Sequence"],
                "reads": present[f"Reads ({letter})"],
                "rank": present[f"Rank ({letter})"],
                "rpm": present[f"RPM ({letter})"],
                "enrichment": np.nan if enrichment is None else present[enrichment],
            }
        )
        parts.append(part)
    return pd.concat(parts)


def compare_enrich(
    perl_dir: Path,
    counts: dict[str, pd.DataFrame],
    count_files: dict[str, Path],
    folder: Path,
    reports: Path,
) -> None:
    """Compare fastaptamer_enrich -x -y -z with fa.enrich on three rounds.

    Perl reads rpm with two decimals from the count files, so ours reads the
    same files. Also prints how far Perl's enrichment is from ours computed
    with the unrounded rpm of the count tables.
    """
    names = list(count_files)
    out = folder / "perl_enrich.tsv"
    arguments = ["-o", out]
    for letter, name in zip("xyz", names, strict=True):
        arguments += [f"-{letter}", count_files[name]]
    perl_seconds = run_perl(perl_dir, "fastaptamer_enrich", *arguments)
    perl = read_perl_enrich(out, names)

    start = time.perf_counter()
    rounded = {name: fa.read_table(path) for name, path in count_files.items()}
    ours = fa.enrich(rounded)
    our_seconds = time.perf_counter() - start
    print(
        f"enrich {'-'.join(names)}: Perl {perl_seconds:.1f} s, ours {our_seconds:.1f} s"
    )

    columns = ["reads", "rank", "rpm", "enrichment"]
    compare("enrich", perl, ours, ["round", "sequence"], columns, reports)

    unrounded = fa.enrich({name: counts[name] for name in names})
    matched = perl.merge(unrounded, on=["round", "sequence"], suffixes=("_perl", ""))
    change = (matched["enrichment_perl"] / matched["enrichment"] - 1).abs()
    print(
        "  largest relative difference from ours with unrounded rpm: "
        f"{change.max():.2e}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare the Perl FASTAptamer scripts with fastaptamer."
    )
    parser.add_argument(
        "--cache",
        type=Path,
        default=Path.home() / ".cache" / "fastaptamer-crosscheck",
        help="folder for the downloads, outputs and reports",
    )
    parser.add_argument(
        "--perl-dir",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "legacy",
        help="folder with the Perl scripts (default: legacy/ in the repository)",
    )
    args = parser.parse_args()

    accessions = ["DRR201870", "DRR201871", "DRR201872", "DRR201873"]
    folder = args.cache / "outputs"
    reports = args.cache / "reports"
    for path in (args.cache, folder, reports):
        path.mkdir(parents=True, exist_ok=True)
    for old_report in reports.glob("*.csv"):
        old_report.unlink()

    trimmed = {}
    for accession in accessions:
        reads = download(accession, args.cache)
        trimmed[accession] = args.cache / f"{accession}.trimmed.fastq.gz"
        if not trimmed[accession].exists():
            fa.trim(
                reads,
                five_prime="TAATACGACTCACTATAGGGAGAACTTCGACCAGAAG",
                three_prime="TATGTGCGCATACATGGATCCTC",
                out_path=trimmed[accession],
            )

    counts = compare_count(args.perl_dir, trimmed, folder, reports)

    # The other Perl scripts read count tables in FASTA. Both tools get ours,
    # so they see the same sequences in the same order.
    count_files = {}
    for name, table in counts.items():
        count_files[name] = folder / f"{name}.count.fasta"
        fa.write_table(table, count_files[name])

    searches = [["GGGAGA"], ["GGRAGA"], ["CGNNCG"], ["GGGAGA", "GCGCAC"]]
    compare_search(
        args.perl_dir,
        counts["DRR201873"],
        count_files["DRR201873"],
        searches,
        folder,
        reports,
    )
    compare_cluster(args.perl_dir, counts, count_files, 19, folder, reports)
    first_three = {name: count_files[name] for name in accessions[:3]}
    compare_enrich(args.perl_dir, counts, first_three, folder, reports)


if __name__ == "__main__":
    main()
