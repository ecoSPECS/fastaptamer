import matplotlib.pyplot as plt
import pandas as pd
import pytest
from numpy.testing import assert_array_equal

import fastaptamer as fa


def test_reads_per_rank_draws_most_read_first():
    table = pd.DataFrame({"reads": [2, 10, 1, 5]})
    ax = fa.plot_reads_per_rank(table)
    line = ax.lines[0]
    assert_array_equal(line.get_xdata(), [1, 2, 3, 4])
    assert_array_equal(line.get_ydata(), [10, 5, 2, 1])
    assert (ax.get_xscale(), ax.get_yscale()) == ("log", "log")


def test_cumulative_reads_draws_the_running_share():
    table = pd.DataFrame({"reads": [1, 6, 3]})
    ax = fa.plot_cumulative_reads(table)
    line = ax.lines[0]
    # Most-read first: 6, 6 + 3 and 6 + 3 + 1 of the 10 reads.
    assert_array_equal(line.get_xdata(), [1, 2, 3])
    assert_array_equal(line.get_ydata(), [0.6, 0.9, 1.0])
    assert (ax.get_xscale(), ax.get_yscale()) == ("log", "linear")


def test_length_histogram_sums_reads_per_length():
    table = pd.DataFrame({"length": [6, 5, 6, 7], "reads": [3, 4, 2, 1]})
    ax = fa.plot_length_histogram(table)
    bars = ax.containers[0]
    centres = [bar.get_x() + bar.get_width() / 2 for bar in bars]
    heights = [bar.get_height() for bar in bars]
    assert centres == pytest.approx([5, 6, 7])
    assert heights == [4, 5, 1]


def test_length_histogram_counts_sequences():
    table = pd.DataFrame({"length": [6, 5, 6, 7]})
    ax = fa.plot_length_histogram(table, y="sequences")
    bars = ax.containers[0]
    centres = [bar.get_x() + bar.get_width() / 2 for bar in bars]
    heights = [bar.get_height() for bar in bars]
    assert centres == pytest.approx([5, 6, 7])
    assert heights == [1, 2, 1]


def test_length_histogram_rejects_an_unknown_y():
    table = pd.DataFrame({"length": [6], "reads": [3]})
    with pytest.raises(ValueError, match="rpm"):
        fa.plot_length_histogram(table, y="rpm")


def test_binned_abundance_default_bins():
    table = pd.DataFrame({"reads": [1, 1, 8, 40, 1950]})
    ax = fa.plot_binned_abundance(table)
    labels = [label.get_text() for label in ax.get_xticklabels()]
    heights = [bar.get_height() for bar in ax.containers[0]]
    # 2000 reads: 2 in "1", 8 in "2-9", 40 in "10-99", none in "100-999".
    assert labels == ["1", "2-9", "10-99", "100-999", "1000+"]
    assert heights == pytest.approx([0.001, 0.004, 0.02, 0.0, 0.975])


def test_binned_abundance_custom_bins():
    table = pd.DataFrame({"reads": [2, 5, 9, 10, 74]})
    ax = fa.plot_binned_abundance(table, bins=(5, 10))
    labels = [label.get_text() for label in ax.get_xticklabels()]
    heights = [bar.get_height() for bar in ax.containers[0]]
    # The 2 reads are below the first bin but count in the 100 of the total.
    assert labels == ["5-9", "10+"]
    assert heights == pytest.approx([0.14, 0.84])


@pytest.mark.parametrize("bins", [(), (1, 10, 10), (10, 1)])
def test_binned_abundance_rejects_bad_bins(bins):
    table = pd.DataFrame({"reads": [3]})
    with pytest.raises(ValueError):
        fa.plot_binned_abundance(table, bins=bins)


@pytest.mark.parametrize(
    "plot",
    [
        fa.plot_reads_per_rank,
        fa.plot_cumulative_reads,
        fa.plot_length_histogram,
        fa.plot_binned_abundance,
    ],
)
def test_plot_draws_on_the_given_axes(plot):
    table = pd.DataFrame({"reads": [3, 1], "length": [6, 6]})
    _, ax = plt.subplots()
    assert plot(table, ax=ax) is ax
    assert len(ax.lines) + len(ax.patches) > 0


@pytest.mark.parametrize(
    "plot",
    [
        fa.plot_reads_per_rank,
        fa.plot_cumulative_reads,
        fa.plot_length_histogram,
        fa.plot_binned_abundance,
    ],
)
def test_plot_passes_keywords_to_matplotlib(plot):
    table = pd.DataFrame({"reads": [3, 1], "length": [6, 6]})
    ax = plot(table, label="round 1")
    _, labels = ax.get_legend_handles_labels()
    assert labels == ["round 1"]


@pytest.mark.parametrize(
    ("plot", "columns"),
    [
        (fa.plot_reads_per_rank, {"length": [6]}),
        (fa.plot_cumulative_reads, {"length": [6]}),
        (fa.plot_length_histogram, {"reads": [3]}),
        (fa.plot_length_histogram, {"length": [6]}),
        (fa.plot_binned_abundance, {"length": [6]}),
    ],
)
def test_plot_rejects_a_missing_column(plot, columns):
    with pytest.raises(fa.errors.MissingColumnError):
        plot(pd.DataFrame(columns))
