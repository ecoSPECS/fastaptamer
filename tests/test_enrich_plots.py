import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from matplotlib.lines import AxLine
from numpy.testing import assert_allclose

import fastaptamer as fa


def test_enrichment_draws_the_last_round_by_default():
    table = pd.DataFrame(
        {
            "round": ["r1", "r1", "r2", "r2", "r3", "r3", "r3"],
            "rpm": [50, 50, 80, 20, 60, 30, 10],
            "enrichment": [None, None, 1.6, 0.4, 0.75, 1.5, None],
        }
    )
    ax = fa.plot_enrichment(table)
    # rpm in r2 is rpm / enrichment: 60 / 0.75 and 30 / 1.5. The third
    # sequence was not in r2 and is left out.
    offsets = np.asarray(ax.collections[0].get_offsets())
    assert_allclose(offsets, [[80, 60], [20, 30]])
    assert (ax.get_xscale(), ax.get_yscale()) == ("log", "log")


def test_enrichment_draws_the_step_into_a_given_round():
    table = pd.DataFrame(
        {
            "round": ["r1", "r1", "r2", "r2", "r3"],
            "rpm": [50, 50, 80, 20, 60],
            "enrichment": [None, None, 1.6, 0.4, 0.75],
        }
    )
    ax = fa.plot_enrichment(table, round="r2")
    # rpm in r1 is 80 / 1.6 and 20 / 0.4.
    offsets = np.asarray(ax.collections[0].get_offsets())
    assert_allclose(offsets, [[50, 80], [50, 20]])


@pytest.mark.parametrize(
    ("plot", "xlabel", "ylabel"),
    [
        (fa.plot_enrichment, "rpm in r1", "rpm in r2"),
        (fa.plot_enrichment_histogram, "log2 enrichment, r1 to r2", "sequences"),
    ],
)
def test_plot_labels_name_the_two_rounds(plot, xlabel, ylabel):
    table = pd.DataFrame(
        {
            "round": ["r1", "r2", "r3"],
            "rpm": [50, 100, 100],
            "enrichment": [None, 2.0, 1.0],
            "log2_enrichment": [None, 1.0, 0.0],
        }
    )
    ax = plot(table, round="r2")
    assert (ax.get_xlabel(), ax.get_ylabel()) == (xlabel, ylabel)


def test_enrichment_draws_the_no_change_line():
    table = pd.DataFrame(
        {"round": ["r1", "r2"], "rpm": [50, 100], "enrichment": [None, 2.0]}
    )
    ax = fa.plot_enrichment(table)
    (line,) = ax.lines
    assert isinstance(line, AxLine)
    # An endless line through two different points that each have x == y.
    xy1, xy2 = line.get_xy1(), line.get_xy2()
    assert xy1 is not None and xy2 is not None
    assert xy1[0] == xy1[1] and xy2[0] == xy2[1]
    assert xy1 != xy2


def test_enrichment_histogram_counts_sequences_per_bin():
    table = pd.DataFrame(
        {
            "round": ["r1", "r1", "r1", "r1", "r2", "r2", "r2", "r2"],
            "log2_enrichment": [None, None, None, None, -1.0, 0.0, 0.0, 1.0],
        }
    )
    ax = fa.plot_enrichment_histogram(table, bins=3)
    # Three bins of equal width from -1 to 1: one value in each outer bin,
    # the two zeros in the middle one.
    heights = [bar.get_height() for bar in ax.containers[0]]
    assert heights == [1, 2, 1]


@pytest.mark.parametrize("plot", [fa.plot_enrichment, fa.plot_enrichment_histogram])
def test_plot_rejects_an_unknown_round(plot):
    table = pd.DataFrame(
        {
            "round": ["r1", "r2"],
            "rpm": [50, 100],
            "enrichment": [None, 2.0],
            "log2_enrichment": [None, 1.0],
        }
    )
    with pytest.raises(ValueError, match="r9"):
        plot(table, round="r9")


@pytest.mark.parametrize("plot", [fa.plot_enrichment, fa.plot_enrichment_histogram])
def test_plot_rejects_the_first_round(plot):
    table = pd.DataFrame(
        {
            "round": ["r1", "r2"],
            "rpm": [50, 100],
            "enrichment": [None, 2.0],
            "log2_enrichment": [None, 1.0],
        }
    )
    with pytest.raises(ValueError, match="first round"):
        plot(table, round="r1")


@pytest.mark.parametrize("plot", [fa.plot_enrichment, fa.plot_enrichment_histogram])
def test_plot_draws_on_the_given_axes(plot):
    table = pd.DataFrame(
        {
            "round": ["r1", "r2"],
            "rpm": [50, 100],
            "enrichment": [None, 2.0],
            "log2_enrichment": [None, 1.0],
        }
    )
    _, ax = plt.subplots()
    assert plot(table, ax=ax) is ax
    assert len(ax.collections) + len(ax.patches) > 0


@pytest.mark.parametrize("plot", [fa.plot_enrichment, fa.plot_enrichment_histogram])
def test_plot_passes_keywords_to_matplotlib(plot):
    table = pd.DataFrame(
        {
            "round": ["r1", "r2"],
            "rpm": [50, 100],
            "enrichment": [None, 2.0],
            "log2_enrichment": [None, 1.0],
        }
    )
    ax = plot(table, label="round 2")
    _, labels = ax.get_legend_handles_labels()
    assert labels == ["round 2"]


@pytest.mark.parametrize(
    ("plot", "columns"),
    [
        (fa.plot_enrichment, {"rpm": [50], "enrichment": [2.0]}),
        (fa.plot_enrichment, {"round": ["r2"], "enrichment": [2.0]}),
        (fa.plot_enrichment, {"round": ["r2"], "rpm": [50]}),
        (fa.plot_enrichment_histogram, {"log2_enrichment": [1.0]}),
        (fa.plot_enrichment_histogram, {"round": ["r2"]}),
    ],
)
def test_plot_rejects_a_missing_column(plot, columns):
    with pytest.raises(fa.errors.MissingColumnError):
        plot(pd.DataFrame(columns))
