# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Checks on the tables passed to fastaptamer functions."""

import pandas as pd

from fastaptamer.errors import InvalidTableError, MissingColumnError

__all__ = ["require_columns", "require_sequences"]


def require_columns(table: pd.DataFrame, required: list[str], *, caller: str) -> None:
    """Raise if ``table`` lacks any of the ``required`` columns.

    Parameters
    ----------
    table : pandas.DataFrame
        Table to check.
    required : list of str
        Columns the caller needs.
    caller : str
        Name of the public function doing the check, for example
        ``"cluster"``. It is named in the error message.

    Raises
    ------
    fastaptamer.errors.MissingColumnError
        If one or more required columns are absent. The message names the
        caller, the columns it needs, the ones missing and the ones the table
        has.
    """
    missing = [name for name in required if name not in table.columns]
    if missing:
        raise MissingColumnError(
            f"{caller}() needs the columns {required}; missing: {missing}. "
            f"The table has the columns {table.columns.tolist()}."
        )


def require_sequences(table: pd.DataFrame, *, caller: str) -> None:
    """Raise if a value of the ``sequence`` column is missing or not a str.

    Parameters
    ----------
    table : pandas.DataFrame
        Table with a ``sequence`` column.
    caller : str
        Name of the public function doing the check, for example
        ``"cluster"``. It is named in the error message.

    Raises
    ------
    fastaptamer.errors.InvalidTableError
        If a value is missing or is not a str.
    """
    sequences = table["sequence"]
    missing = sequences.isna()
    if missing.any():
        raise InvalidTableError(
            f"{caller}() needs a sequence in every row of the 'sequence' "
            f"column; found {missing.sum()} missing, the first at index "
            f"{missing.idxmax()!r}."
        )
    kind = pd.api.types.infer_dtype(sequences)
    if kind not in ("string", "empty"):
        raise InvalidTableError(
            f"{caller}() needs str values in the 'sequence' column; "
            f"found values of kind {kind!r}."
        )
