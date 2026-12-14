# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""Checks on the tables passed to fastaptamer functions."""

import pandas as pd

from fastaptamer.errors import MissingColumnError

__all__ = ["require_columns"]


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
