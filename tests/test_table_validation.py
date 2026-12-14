import pandas as pd
import pytest

import fastaptamer as fa
from fastaptamer.errors import MissingColumnError

NO_SEQUENCE = pd.DataFrame({"reads": [1]})

CASES = [
    pytest.param(
        lambda: fa.motif_search(NO_SEQUENCE, "GGG"), "sequence", id="motif_search"
    ),
]


@pytest.mark.parametrize("call, missing", CASES)
def test_every_analysis_names_the_column_a_table_is_missing(call, missing):
    with pytest.raises(MissingColumnError, match=missing):
        call()
