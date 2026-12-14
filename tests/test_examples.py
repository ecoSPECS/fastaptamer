import pytest

import fastaptamer as fa


def test_example_file_unknown_name_lists_the_available_files():
    with pytest.raises(FileNotFoundError, match="tiny.fastq"):
        fa.example_file("no_such_file.fastq")
