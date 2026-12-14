import pytest

import fastaptamer as fa


def test_sample_fastq_rejects_a_round_that_is_not_bundled():
    with pytest.raises(ValueError, match="1"):
        fa.datasets.sample_fastq(3)
