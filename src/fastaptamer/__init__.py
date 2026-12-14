# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Sequence analysis for combinatorial selections (SELEX)."""

from fastaptamer import datasets, errors
from fastaptamer.analyses import cluster, count, enrich, motif_search
from fastaptamer.formats import read_table, trim, write_table
from fastaptamer.plots import (
    plot_binned_abundance,
    plot_cumulative_reads,
    plot_enrichment,
    plot_enrichment_histogram,
    plot_length_histogram,
)

__all__ = [
    "__version__",
    "cluster",
    "count",
    "datasets",
    "enrich",
    "errors",
    "motif_search",
    "plot_binned_abundance",
    "plot_cumulative_reads",
    "plot_enrichment",
    "plot_enrichment_histogram",
    "plot_length_histogram",
    "read_table",
    "trim",
    "write_table",
]

__version__ = "0.1.0a1"
