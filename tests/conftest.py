from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import pytest

matplotlib.use("Agg")


@pytest.fixture(autouse=True)
def close_figures():
    """Close every matplotlib figure a test made, once it is done."""
    yield
    plt.close("all")


@pytest.fixture
def write_fastq(tmp_path):
    """Return a function that writes reads as a FASTQ file in ``tmp_path``."""

    def write(sequences: list[str], name: str = "reads.fastq") -> Path:
        path = tmp_path / name
        records = [
            f"@read{number}\n{sequence}\n+\n{'I' * len(sequence)}\n"
            for number, sequence in enumerate(sequences, start=1)
        ]
        path.write_text("".join(records), newline="\n")
        return path

    return write
