# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Sequence analysis for combinatorial selections (SELEX)."""

from fastaptamer import errors
from fastaptamer._examples import example_file
from fastaptamer.analyses import count

__all__ = ["__version__", "count", "errors", "example_file"]

__version__ = "0.1.0a1"
