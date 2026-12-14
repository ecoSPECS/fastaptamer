# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Access to the small example files shipped with the package."""

from importlib.resources import files
from pathlib import Path

__all__ = ["example_file"]


def example_file(name: str) -> Path:
    """Return the path of an example file shipped in ``fastaptamer/data/``.

    Parameters
    ----------
    name : str
        File name, for example ``"tiny.fastq"``.

    Returns
    -------
    pathlib.Path
        Path of the file.

    Raises
    ------
    FileNotFoundError
        If no example file has this name. The message lists the files that
        exist.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> fa.example_file("tiny.fastq").name
    'tiny.fastq'
    """
    data = files("fastaptamer").joinpath("data")
    available = sorted(entry.name for entry in data.iterdir() if entry.is_file())
    if name not in available:
        raise FileNotFoundError(
            f"No example file named {name!r}. Available: {', '.join(available)}."
        )
    return Path(str(data.joinpath(name)))
