# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""The ``fastaptamer`` command line.

Each command reads its input, calls the fastaptamer function of the same name
and writes the result. An option that is not given is not passed on, so the
function's own default applies.
"""

import argparse
import sys
from typing import Any

import fastaptamer as fa
from fastaptamer.errors import FastaptamerError


def _trim(reads: str, **options: Any) -> None:
    """Trim the file ``reads`` and print the path of the file written."""
    written = fa.trim(reads, **options)
    sys.stdout.write(f"{written}\n")


def _count(reads: str, output: str, **options: Any) -> None:
    """Count the file ``reads`` and write the count table to ``output``."""
    counts = fa.count(reads, **options)
    fa.write_table(counts, output)


def _show_progress(done: int, total: int) -> None:
    """Show on stderr how many of ``total`` sequences are in a cluster so far.

    The line starts with a carriage return, so each call overwrites the last.
    """
    sys.stderr.write(f"\rclustered {done} of {total} sequences")
    sys.stderr.flush()


def _cluster(table: str, output: str, **options: Any) -> None:
    """Cluster the table in the file ``table`` and write the result to ``output``."""
    counts = fa.read_table(table)
    clusters = fa.cluster(counts, progress=_show_progress, **options)
    # fa.cluster reports progress after each cluster, so the progress line
    # exists only if the table has rows. End it with a newline.
    if len(clusters) > 0:
        sys.stderr.write("\n")
    fa.write_table(clusters, output)


def _split_commas(values: list[str]) -> list[str]:
    """Split each value at its commas: ``["A", "B,C"]`` gives ``["A", "B", "C"]``."""
    return [part for value in values for part in value.split(",")]


def _motif_search(table: str, patterns: list[str], output: str, **options: Any) -> None:
    """Search the table in the file ``table`` and write the rows found to ``output``.

    ``patterns`` holds the ``-p`` values as given, each with one or more
    patterns separated by commas.
    """
    counts = fa.read_table(table)
    found = fa.motif_search(counts, _split_commas(patterns), **options)
    fa.write_table(found, output)


def _enrich(tables: list[str], names: list[str], output: str) -> None:
    """Enrich the tables in the files ``tables`` and write the result to ``output``.

    ``names`` holds the ``--names`` values as given, each with one or more
    names separated by commas; there must be one name per table, in order.
    """
    names = _split_commas(names)
    if len(names) != len(tables) or len(set(names)) != len(names):
        raise ValueError(
            f"enrich needs one name per table, all different; got {len(tables)} "
            f"tables and the names {', '.join(names)}."
        )
    rounds = {
        name: fa.read_table(path) for name, path in zip(names, tables, strict=True)
    }
    enriched = fa.enrich(rounds)
    fa.write_table(enriched, output)


def main(argv: list[str] | None = None) -> int:
    """Run the ``fastaptamer`` command line.

    Parameters
    ----------
    argv : list of str, optional
        The arguments after ``fastaptamer``. By default those the program was
        started with.

    Returns
    -------
    int
        0 on success, 1 if fastaptamer stopped with an error. The error is
        printed on stderr as one line.

    Examples
    --------
    >>> from fastaptamer.cli import main
    >>> main(["count", "round1.fastq", "-o", "round1.csv"])  # doctest: +SKIP
    0
    """
    parser = argparse.ArgumentParser(
        prog="fastaptamer",
        description="Sequence analysis for combinatorial selections (SELEX).",
    )
    parser.add_argument("--version", action="version", version=fa.__version__)
    commands = parser.add_subparsers(required=True)

    trim = commands.add_parser("trim", help="Cut the primers off every read.")
    trim.add_argument("reads", help="FASTQ or FASTA file of raw reads.")
    trim.add_argument(
        "--five-prime", required=True, help="Constant region at the start."
    )
    trim.add_argument(
        "--three-prime", required=True, help="Constant region at the end."
    )
    trim.add_argument(
        "--max-error-rate",
        type=float,
        default=argparse.SUPPRESS,
        help="Share of a primer's letters that may be wrong.",
    )
    trim.add_argument(
        "-o",
        "--output",
        dest="out_path",
        default=argparse.SUPPRESS,
        help="File to write. By default READS with .trimmed before the extension.",
    )
    trim.set_defaults(run=_trim)

    count = commands.add_parser("count", help="Count how often each sequence was read.")
    count.add_argument("reads", help="FASTQ or FASTA file of reads.")
    count.add_argument("-o", "--output", required=True, help="Table to write.")
    count.add_argument(
        "--reverse-complement",
        action="store_true",
        default=argparse.SUPPRESS,
        help="Count the reverse complement of each read.",
    )
    count.set_defaults(run=_count)

    cluster = commands.add_parser(
        "cluster", help="Group the sequences into clusters of similar sequences."
    )
    cluster.add_argument("table", help="Count table, CSV or FASTA.")
    cluster.add_argument("-o", "--output", required=True, help="Table to write.")
    cluster.add_argument(
        "--max-distance",
        type=int,
        default=argparse.SUPPRESS,
        help="Largest distance from the seed of a cluster.",
    )
    cluster.add_argument(
        "--metric",
        default=argparse.SUPPRESS,
        help="levenshtein, hamming, damerau_levenshtein or indel.",
    )
    cluster.add_argument(
        "--min-reads",
        type=int,
        default=argparse.SUPPRESS,
        help="Leave out sequences with fewer reads.",
    )
    cluster.add_argument(
        "--max-clusters",
        type=int,
        default=argparse.SUPPRESS,
        help="Stop after this many clusters.",
    )
    cluster.set_defaults(run=_cluster)

    motif_search = commands.add_parser(
        "motif-search", help="Keep the rows whose sequence contains the patterns."
    )
    motif_search.add_argument("table", help="Table, CSV or FASTA.")
    motif_search.add_argument(
        "-p",
        "--pattern",
        dest="patterns",
        metavar="PATTERN",
        action="append",
        required=True,
        help="Pattern to look for. Repeat it or separate patterns with commas.",
    )
    motif_search.add_argument("-o", "--output", required=True, help="Table to write.")
    motif_search.add_argument(
        "--match",
        choices=["all", "any"],
        default=argparse.SUPPRESS,
        help="Keep sequences with all the patterns, or with any.",
    )
    motif_search.add_argument(
        "--highlight",
        action="store_true",
        default=argparse.SUPPRESS,
        help="Put parentheses around the matched letters.",
    )
    motif_search.add_argument(
        "--degenerate",
        action=argparse.BooleanOptionalAction,
        default=argparse.SUPPRESS,
        help="Read the patterns as nucleotide codes (N, R, Y, ...), or not.",
    )
    motif_search.set_defaults(run=_motif_search)

    enrich = commands.add_parser(
        "enrich", help="Compare each round with the round before it."
    )
    enrich.add_argument("tables", nargs="+", help="Tables, in selection order.")
    enrich.add_argument(
        "--names",
        action="append",
        required=True,
        help="One name per table, in order. Repeat it or use commas.",
    )
    enrich.add_argument("-o", "--output", required=True, help="Table to write.")
    enrich.set_defaults(run=_enrich)

    options = vars(parser.parse_args(argv))
    run = options.pop("run")
    try:
        run(**options)
    except (FastaptamerError, ValueError, OSError, ImportError) as error:
        sys.stderr.write(f"Error: {error}\n")
        return 1
    return 0
