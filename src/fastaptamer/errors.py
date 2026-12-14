# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Exceptions raised by fastaptamer."""

__all__ = [
    "CutadaptError",
    "FastaptamerError",
    "FileFormatError",
    "InvalidTableError",
    "MissingColumnError",
    "UnsupportedFormatError",
]


class FastaptamerError(Exception):
    """Base class for every error fastaptamer raises on purpose."""


class FileFormatError(FastaptamerError, ValueError):
    """A sequence or table file is malformed."""


class UnsupportedFormatError(FastaptamerError, ValueError):
    """A file is in a format fastaptamer does not read or write."""


class MissingColumnError(FastaptamerError, ValueError):
    """A table lacks a column the operation needs."""


class InvalidTableError(FastaptamerError, ValueError):
    """A table has the right columns but values that break its rules."""


class CutadaptError(FastaptamerError, RuntimeError):
    """cutadapt stopped with an error."""
