# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Plots: functions that draw a table on matplotlib axes."""

from fastaptamer.plots._count import (
    plot_binned_abundance,
    plot_cumulative_reads,
    plot_length_histogram,
    plot_reads_per_rank,
)

__all__ = [
    "plot_binned_abundance",
    "plot_cumulative_reads",
    "plot_length_histogram",
    "plot_reads_per_rank",
]
