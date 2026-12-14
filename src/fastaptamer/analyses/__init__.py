# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Analyses: functions that turn reads or tables into tables."""

from fastaptamer.analyses._cluster import cluster
from fastaptamer.analyses._count import count
from fastaptamer.analyses._enrich import enrich
from fastaptamer.analyses._motif_search import motif_search

__all__ = ["cluster", "count", "enrich", "motif_search"]
