# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Cutting the constant regions (primers) off raw reads with cutadapt."""

import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from fastaptamer.errors import CutadaptError

__all__ = ["trim"]


def trim(
    path: str | os.PathLike,
    *,
    five_prime: str,
    three_prime: str,
    max_error_rate: float = 0.1,
    out_path: str | os.PathLike | None = None,
) -> Path:
    """Cut the primers off every read of a FASTQ or FASTA file.

    A read is kept only if it starts with ``five_prime`` and ends with
    ``three_prime``; both are cut off and what lies between them is written to
    a new file. A read with nothing between the primers is dropped. The work
    is done by cutadapt.

    Parameters
    ----------
    path : str or os.PathLike
        FASTQ or FASTA file, optionally gzipped.
    five_prime : str
        The constant region at the start of the read.
    three_prime : str
        The constant region at the end of the read, as it appears in the read
        (not its reverse complement).
    max_error_rate : float, default 0.1
        Share of a primer's letters that may be wrong, extra or missing. 0
        means letter for letter.
    out_path : str or os.PathLike, optional
        Where to write the trimmed reads. By default next to ``path``, with
        ``.trimmed`` before the extension: ``r1.fastq.gz`` gives
        ``r1.trimmed.fastq.gz``.

    Returns
    -------
    pathlib.Path
        The file written.

    Raises
    ------
    ValueError
        - If a primer is empty or ``max_error_rate`` is not in
          ``0 <= max_error_rate < 1``.
        - If the file has reads but none has both primers. No file is left
          behind.
    FileNotFoundError
        If ``path`` does not exist.
    ImportError
        If cutadapt is not installed.
    fastaptamer.errors.CutadaptError
        If cutadapt stops with an error, for example on a primer letter that
        is not a nucleotide code. The message is cutadapt's.

    Examples
    --------
    >>> import fastaptamer as fa
    >>> trimmed = fa.trim(
    ...     "round1.fastq", five_prime="TAATACG", three_prime="TATGTG"
    ... )  # doctest: +SKIP
    >>> counts = fa.count(trimmed)  # doctest: +SKIP
    """
    path = Path(path)
    if not five_prime or not three_prime:
        raise ValueError(
            f"trim() needs both primers; got five_prime={five_prime!r} and "
            f"three_prime={three_prime!r}."
        )
    if not 0 <= max_error_rate < 1:
        raise ValueError(
            f"trim() needs 0 <= max_error_rate < 1; got {max_error_rate!r}."
        )
    if not path.exists():
        raise FileNotFoundError(f"No such file: {path}")
    if importlib.util.find_spec("cutadapt") is None:
        raise ImportError(
            'trim() needs cutadapt; install it with: pip install "fastaptamer[trim]"'
        )

    if out_path is None:
        # r1.fastq -> r1.trimmed.fastq; a compression suffix stays last, so
        # r1.fastq.gz -> r1.trimmed.fastq.gz.
        kept = 2 if path.suffix in (".gz", ".bz2", ".xz") else 1
        extension = "".join(path.suffixes[-kept:])
        out_path = path.with_name(
            f"{path.name.removesuffix(extension)}.trimmed{extension}"
        )
    out_path = Path(out_path)

    with tempfile.TemporaryDirectory() as folder:
        report_path = Path(folder) / "report.json"
        # "^FIVE...THREE$" is a linked adapter: FIVE anchored at the start of
        # the read, THREE at the end, and a read is trimmed only if both are
        # found. The other reads are discarded, and so are reads left empty.
        command = [sys.executable, "-m", "cutadapt"]
        command += ["-a", f"^{five_prime}...{three_prime}$", "-e", str(max_error_rate)]
        command += ["--discard-untrimmed", "--minimum-length", "1"]
        command += ["--json", str(report_path), "-o", str(out_path), str(path)]
        finished = subprocess.run(command, capture_output=True, text=True)
        if finished.returncode != 0:
            # cutadapt may have written part of the output before stopping.
            out_path.unlink(missing_ok=True)
            lines = finished.stderr.strip().splitlines()
            raise CutadaptError(
                lines[-1] if lines else f"cutadapt exited with {finished.returncode}."
            )
        read_counts = json.loads(report_path.read_text())["read_counts"]

    if read_counts["input"] > 0 and read_counts["output"] == 0:
        out_path.unlink()
        raise ValueError(
            f"0 of {read_counts['input']} reads in {path} have both primers. "
            "Check five_prime and three_prime; three_prime must be written as it "
            "appears in the read, not as its reverse complement."
        )
    return out_path
