import pytest
import pandas as pd
import numpy as np
from pathlib import Path
from mccnado.differential import (
    DifferentialAnalysis,
    aggregate_counts,
    load_size_factors,
)
from mccnado.io import discover_pairs_files, find_files_with_regex
import pyranges as pr


@pytest.fixture
def mock_counts():
    """Create a mock counts matrix."""
    return pd.DataFrame(
        {
            "sample1": [100, 200, 300],
            "sample2": [110, 210, 310],
            "sample3": [1000, 2000, 3000],
            "sample4": [1100, 2100, 3100],
        },
        index=["peak1", "peak2", "peak3"],
    )


@pytest.fixture
def mock_metadata():
    """Create a mock metadata dataframe."""
    return pd.DataFrame(
        {
            "condition": ["control", "control", "treatment", "treatment"],
            "batch": ["A", "B", "A", "B"],
        },
        index=["sample1", "sample2", "sample3", "sample4"],
    )


def test_aggregate_counts(mock_counts):
    """Test aggregation of counts."""
    metadata = pd.DataFrame(
        {"group": ["G1", "G1", "G2", "G2"]},
        index=["sample1", "sample2", "sample3", "sample4"],
    )

    agg = aggregate_counts(mock_counts, metadata, "group")

    assert agg.shape == (3, 2)
    assert "G1" in agg.columns
    assert "G2" in agg.columns
    assert agg.loc["peak1", "G1"] == 210  # 100 + 110
    assert agg.loc["peak3", "G2"] == 6100  # 3000 + 3100


def test_differential_analysis_init(mock_counts, mock_metadata):
    """Test initialization of DifferentialAnalysis."""
    da = DifferentialAnalysis(mock_counts, mock_metadata, design_factors="condition")
    assert da.dds is not None
    assert da.counts_T.shape == (4, 3)


# We mock pydeseq2 execution to avoid running the actual statistical test which might be slow/complex in CI
from unittest.mock import MagicMock, patch


def test_differential_analysis_run(mock_counts, mock_metadata):
    """Test running differential analysis with mocked DESeq2."""
    with (
        patch("mccnado.differential.DeseqDataSet") as MockDDS,
        patch("mccnado.differential.DeseqStats") as MockStats,
    ):
        # Setup mocks
        mock_dds_instance = MagicMock()
        MockDDS.return_value = mock_dds_instance

        mock_stats_instance = MagicMock()
        mock_stats_instance.results_df = pd.DataFrame(
            {
                "baseMean": [100, 200, 300],
                "log2FoldChange": [0.1, 2.0, -0.5],
                "pvalue": [0.5, 0.001, 0.2],
                "padj": [0.9, 0.005, 0.5],
            },
            index=["peak1", "peak2", "peak3"],
        )
        MockStats.return_value = mock_stats_instance

        da = DifferentialAnalysis(
            mock_counts, mock_metadata, design_factors="condition"
        )
        results = da.run()

        assert mock_dds_instance.deseq2.called
        assert mock_stats_instance.summary.called
        assert not results.empty
        assert "log2FoldChange" in results.columns


def test_input_processing_discover(tmp_path):
    """Test discovery of pairs files."""
    # Create dummy structure
    (tmp_path / "mcc/replicates/sample1/ligation_junctions").mkdir(parents=True)
    (tmp_path / "mcc/replicates/sample1/ligation_junctions/VP1.pairs.gz").touch()

    df = discover_pairs_files(tmp_path)
    assert len(df) == 1
    assert df.iloc[0]["viewpoint"] == "VP1"
    assert df.iloc[0]["samplename"] == "sample1"
