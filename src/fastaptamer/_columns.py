# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 ecospecs authors.
# Derived from FASTAptamer and FASTAptameR 2.0; see NOTICE.
"""A check that a table has the columns a function needs."""

import pandas as pd

from fastaptamer.errors import MissingColumnError

__all__ = ["require_columns"]


def _quoted(names: list[str]) -> str:
    """Join names as ``'a'``, ``'a' and 'b'`` or ``'a', 'b' and 'c'``."""
    quoted = [f"'{name}'" for name in names]
    if len(quoted) <= 1:
        return "".join(quoted)
    return f"{', '.join(quoted[:-1])} and {quoted[-1]}"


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
        caller, the columns it needs and the columns that are missing.
    """
    missing = [name for name in required if name not in table.columns]
    if not missing:
        return
    noun = "column" if len(missing) == 1 else "columns"
    present = _quoted([str(name) for name in table.columns]) or "none"
    raise MissingColumnError(
        f"{caller}() needs the columns {_quoted(required)}, but this table has "
        f"no {_quoted(missing)} {noun}. Its columns are: {present}."
    )
