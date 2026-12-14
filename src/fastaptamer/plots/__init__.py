# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Plots: functions that draw a table on matplotlib axes."""

from fastaptamer.plots._count import (
    plot_binned_abundance,
    plot_cumulative_reads,
    plot_length_histogram,
)
from fastaptamer.plots._enrich import plot_enrichment, plot_enrichment_histogram

__all__ = [
    "plot_binned_abundance",
    "plot_cumulative_reads",
    "plot_enrichment",
    "plot_enrichment_histogram",
    "plot_length_histogram",
]
