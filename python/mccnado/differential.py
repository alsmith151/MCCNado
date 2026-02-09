import pandas as pd
import numpy as np
from pathlib import Path
from typing import List, Optional, Union, Dict
import logging
import json

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# Configure logging
logger = logging.getLogger("mccnado")


class DifferentialAnalysis:
    """
    Class to perform differential interaction analysis on MCC data using PyDESeq2.
    """

    def __init__(
        self,
        counts_matrix: pd.DataFrame,
        metadata: pd.DataFrame,
        design_factors: Union[str, List[str]] = "condition",
        ref_level: Optional[List[str]] = None,
        min_replicates: int = 2,
        min_counts: int = 10,
        size_factors: Optional[pd.Series] = None,
    ):
        """
        Initialize the DifferentialAnalysis object.

        Args:
            counts_matrix: DataFrame of raw counts (rows=peaks, columns=samples).
                           Must have 'peak_id' as index or a column.
            metadata: DataFrame containing sample metadata (rows=samples, columns=factors).
                      Index must match columns of counts_matrix.
            design_factors: Column name(s) in metadata to use for the design formula.
            ref_level: List of ["factor", "reference_level"] to set the reference level.
            min_replicates: Minimum number of replicates required per condition (not strictly enforced by DESeq2 but good for checks).
            min_counts: Minimum total counts for a feature to be retained.
            size_factors: Optional Series of size factors (index=samples).
        """
        self.counts_matrix = counts_matrix
        self.metadata = metadata
        self.design_factors = design_factors

        # Ensure counts matrix is integer
        self.counts_matrix = self.counts_matrix.fillna(0).astype(int)

        # Transpose counts for PyDESeq2 (rows=samples, columns=features)
        self.counts_T = self.counts_matrix.T

        # Align metadata and counts
        common_samples = self.metadata.index.intersection(self.counts_T.index)
        if len(common_samples) < len(self.metadata):
            logger.warning(
                f"Dropping {len(self.metadata) - len(common_samples)} samples from metadata not found in counts."
            )

        self.counts_T = self.counts_T.loc[common_samples]
        self.metadata = self.metadata.loc[common_samples]

        # Align size factors if provided
        self.size_factors = None
        if size_factors is not None:
            # Reindex to match the samples used in analysis
            self.size_factors = size_factors.reindex(common_samples).fillna(1.0)

        # Filter low count features
        self.counts_T = self.counts_T.loc[:, self.counts_T.sum(axis=0) >= min_counts]

        self.dds = DeseqDataSet(
            counts=self.counts_T,
            metadata=self.metadata,
            design_factors=self.design_factors,
            ref_level=ref_level,
        )

        # Set size factors if provided
        if self.size_factors is not None:
            self.dds.obsm["size_factors"] = self.size_factors.values

    def run(self, fit_type: str = "parametric") -> pd.DataFrame:
        """
        Run the DESeq2 analysis.

        Args:
            fit_type: Dispersion fit type ("parametric", "local", "mean").

        Returns:
            pd.DataFrame: Results dataframe with log2FoldChange, pvalue, padj, etc.
        """
        logger.info("Fitting size factors and dispersions...")
        self.dds.deseq2()

        logger.info("Running Wald tests...")
        stat_res = DeseqStats(self.dds)
        stat_res.summary()

        return stat_res.results_df

    def get_normalized_counts(self) -> pd.DataFrame:
        """
        Get normalized counts from the DESeq2 object.
        """
        if self.dds.layers.get("normed_counts") is None:
            # This might need to be computed if not already present after fit
            # PyDESeq2 usually computes this during fit()
            # Fallback manual calculation if needed or check documentation for accessor
            # For now assume deseq2() populates it or we can calculate using size factors
            size_factors = self.dds.obsm["size_factors"]
            return self.dds.X / size_factors[:, None]
        return pd.DataFrame(
            self.dds.layers["normed_counts"],
            index=self.dds.obs.index,
            columns=self.dds.var.index,
        ).T


def load_size_factors(
    stats_dir: Path,
    viewpoint: str,
    samples: Optional[List[str]] = None,
    calculate: bool = False,
) -> pd.Series:
    """
    Load size factors from JSON files in stats_dir.

    Args:
        stats_dir: Directory containing *_ligation_stats.json files.
        viewpoint: Viewpoint name to extract from JSON.
        samples: Optional list of sample names to include/order by.
        calculate: If True, normalize factors (divide by geometric mean).

    Returns:
        pd.Series: Size factors indexed by sample name.
    """
    factors = {}
    if not stats_dir.exists():
        logger.warning(
            f"Stats directory {stats_dir} does not exist. Returning default factors."
        )
        return pd.Series()

    for f in stats_dir.glob("*.json"):
        # Assuming filename structure samplename_ligation_stats.json
        # This matches mccnado extract specific logic
        sample = f.stem.replace("_ligation_stats", "")

        if samples and sample not in samples:
            continue

        try:
            j = json.loads(f.read_text())
            factors[sample] = j.get(viewpoint, {}).get("n_cis", np.nan)
        except Exception as e:
            logger.warning(f"Error reading {f}: {e}")
            factors[sample] = np.nan

    s = pd.Series(factors)

    if samples is not None:
        s = s.reindex(samples)

    if calculate:
        # Geometric mean normalization
        s = s / np.exp(np.nanmean(np.log(s)))

    return s.fillna(1.0)


def aggregate_counts(
    counts: pd.DataFrame, metadata: pd.DataFrame, group_col: str
) -> pd.DataFrame:
    """
    Aggregate counts by summing technical replicates.

    Args:
        counts: Raw counts dataframe (rows=features, cols=samples).
        metadata: Metadata dataframe.
        group_col: Column in metadata to group samples by (e.g. 'biological_replicate_id').

    Returns:
        pd.DataFrame: Aggregated counts.
    """
    # Map input columns to group
    sample_to_group = metadata[group_col].to_dict()

    # Transpose to group by index (samples)
    counts_T = counts.T
    counts_T["group"] = counts_T.index.map(sample_to_group)

    # Sum by group
    agg_counts = counts_T.groupby("group").sum()

    return agg_counts.T


def filter_results(
    results: pd.DataFrame, padj_thresh: float = 0.05, lfc_thresh: float = 1.0
) -> pd.DataFrame:
    """
    Filter DESeq2 results for significant features.
    """
    return results[
        (results["padj"] < padj_thresh)
        & (results["log2FoldChange"].abs() >= lfc_thresh)
    ].sort_values("padj")
