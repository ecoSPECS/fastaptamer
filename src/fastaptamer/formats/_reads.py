# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Streaming the sequences of raw reads out of FASTQ and FASTA files."""

import os
from collections.abc import Iterator

import dnaio

from fastaptamer.errors import FileFormatError

__all__ = ["read_sequences"]


def read_sequences(path: str | os.PathLike) -> Iterator[str]:
    """Yield the sequence of each read in a FASTQ or FASTA file.

    The format is detected from the file extension or, failing that, from the
    first character. Gzipped files are decompressed on the fly. Sequences are
    yielded exactly as written, one read at a time.

    Parameters
    ----------
    path : str or os.PathLike
        FASTQ or FASTA file, optionally gzipped.

    Yields
    ------
    str
        The sequence of the next read.

    Raises
    ------
    fastaptamer.errors.FileFormatError
        If the file is not a complete FASTQ or FASTA file. The message names
        the file.
    """
    try:
        with dnaio.open(path) as reader:
            for record in reader:
                yield record.sequence
    except (dnaio.FileFormatError, dnaio.UnknownFileFormat) as error:
        raise FileFormatError(
            f"{os.fspath(path)} is not a valid FASTQ or FASTA file: {error}"
        ) from error
