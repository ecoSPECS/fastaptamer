# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Formats: reading and writing sequence and table files."""

from fastaptamer.formats._fasta import write_fasta
from fastaptamer.formats._tables import read_counts, read_table, write_table

__all__ = ["read_counts", "read_table", "write_fasta", "write_table"]
