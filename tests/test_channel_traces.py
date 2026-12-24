import numpy as np
import pytest

from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from interface.plotting.channel_traces import (
    make_per_channel_figure,
    make_total_trace_figure,
)


def test_trace_functions_report_missing_fsa_data():
    sample = Sample("sample_a", "sample_a.fsa")
    with pytest.raises(ValueError, match="no FSA trace data"):
        make_total_trace_figure(sample, [], GlobalConfig())
    with pytest.raises(ValueError, match="no FSA trace data"):
        make_per_channel_figure("6-FAM", sample, [], GlobalConfig())


def test_per_channel_plot_accepts_unbinned_marker_and_no_suppression():
    sample = Sample(
        "sample_a",
        "sample_a.fsa",
        trace=Trace(
            name="sample_a",
            smap=np.array([99.0, 100.0, 101.0]),
            channels={"6-FAM": np.array([0.0, 2000.0, 0.0])},
        ),
        peaks={"6-FAM": [Peak(100.0, 2000.0)]},
        suppressed_peaks=None,
    )
    marker = MarkerConfig(
        marker="M1",
        channel="6-FAM",
        repeat_unit=None,
        bins=(80, 120),
        binning_enabled=False,
    )
    fig = make_per_channel_figure("6-FAM", sample, [marker], GlobalConfig())
    assert fig.layout.xaxis.title.text == "Size (bp)"
    assert len(fig.data) == 2
    with pytest.raises(ValueError, match="no channel 'VIC'"):
        make_per_channel_figure("VIC", sample, [marker], GlobalConfig())


def test_trace_without_size_map_uses_scan_indices():
    sample = Sample(
        "sample_a",
        "sample_a.fsa",
        trace=Trace(
            name="sample_a",
            smap=np.array([]),
            channels={"6-FAM": np.array([0.0, 2000.0, 0.0])},
        ),
    )
    for fig in (
        make_total_trace_figure(sample, [], GlobalConfig()),
        make_per_channel_figure("6-FAM", sample, [], GlobalConfig()),
    ):
        assert fig.layout.xaxis.title.text == "Scan index"
        np.testing.assert_array_equal(fig.data[0].x, [0.0, 1.0, 2.0])
