# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Small example data sets shipped with the package."""

from importlib.resources import files
from pathlib import Path

__all__ = ["sample_fastq"]


def sample_fastq(round_number: int = 1) -> Path:
    """Return the path of the bundled example FASTQ file for a selection round.

    Each file holds five reads. Round 1 has ``ACGTAC`` three times, then
    ``ACGTAA`` and ``TTGTAC``. Round 2 has ``ACGTAC``, ``ACGTAA`` three times,
    and ``GGGTAC``.

    Parameters
    ----------
    round_number : int, default 1
        Selection round, 1 or 2.

    Returns
    -------
    pathlib.Path
        Path of the FASTQ file.

    Raises
    ------
    ValueError
        If no file is bundled for ``round_number``. The message lists the
        rounds that are.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> fa.datasets.sample_fastq().name
    'round1.fastq'
    """
    rounds = (1, 2)
    if round_number not in rounds:
        available = ", ".join(str(n) for n in rounds)
        raise ValueError(
            f"No sample FASTQ file for round {round_number!r}. "
            f"Available rounds: {available}."
        )
    data = files("fastaptamer.datasets").joinpath("data")
    return Path(str(data.joinpath(f"round{round_number}.fastq")))
