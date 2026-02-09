import typer
import pathlib
from typing import List, Optional

import mccnado
from mccnado.version import __version__

app = typer.Typer()


def version_callback(value: bool):
    """Callback for --version flag."""
    if value:
        print(f"mccnado {__version__}")
        raise typer.Exit()


@app.callback()
def main_callback(
    version: Optional[bool] = typer.Option(
        None,
        "--version",
        callback=version_callback,
        is_eager=True,
        help="Show version and exit",
    ),
):
    """MCCNado: Rust-based tools for processing Micro-Capture-C data."""
    pass


def check_bam_sorted_by_queryname(bam_path: str):
    import pysam

    with pysam.AlignmentFile(bam_path, "rb") as bam_file:
        sorted_order = bam_file.header.get("HD", {}).get("SO")

        if sorted_order != "queryname":
            raise ValueError(
                f"The BAM file {bam_path} must be sorted by queryname (read name), currently {sorted_order}. Please sort the BAM file accordingly."
            )


@app.command()
def annotate_bam(bam: pathlib.Path, output: pathlib.Path):
    """
    Add a viewpoint tag to the BAM file.
    """
    # Check if the BAM file exists
    if not bam.exists():
        raise FileNotFoundError(f"The file {bam} does not exist.")

    # Check if the file is a BAM file
    if bam.suffix != ".bam":
        raise ValueError(f"The file {bam} is not a BAM file.")

    # Check that the bam files is queryname sorted
    check_bam_sorted_by_queryname(str(bam))

    # Add the viewpoint tag to the BAM file
    mccnado.annotate_bam(str(bam), str(output))


@app.command()
def extract_ligation_stats(bam: pathlib.Path, stats: pathlib.Path):
    """
    Extract ligation statistics from the BAM file.
    """
    # Check if the BAM file exists
    if not bam.exists():
        raise FileNotFoundError(f"The file {bam} does not exist.")

    # Check if the file is a BAM file
    if bam.suffix != ".bam":
        raise ValueError(f"The file {bam} is not a BAM file.")

    # Extract ligation statistics from the BAM file
    mccnado.extract_ligation_stats(str(bam), str(stats))


@app.command()
def identify_ligation_junctions(bam: pathlib.Path, outdir: pathlib.Path):
    """
    Identify ligation junctions from the BAM file.
    """
    # Check if the BAM file exists
    if not bam.exists():
        raise FileNotFoundError(f"The file {bam} does not exist.")
    # Check if the file is a BAM file
    if bam.suffix != ".bam":
        raise ValueError(f"The file {bam} is not a BAM file.")
    # Check if the output directory exists if not, create it
    if not outdir.exists():
        outdir.mkdir(parents=True)

    # Check that the bam files is queryname sorted
    check_bam_sorted_by_queryname(str(bam))

    # Identify ligation junctions from the BAM file
    mccnado.identify_ligation_junctions(str(bam), str(outdir))


@app.command()
def deduplicate_bam(bam: pathlib.Path, output: pathlib.Path):
    """
    Remove duplicate molecules from a BAM file based on segment coordinates.
    """
    # Check if the BAM file exists
    if not bam.exists():
        raise FileNotFoundError(f"The file {bam} does not exist.")

    # Check if the file is a BAM file
    if bam.suffix != ".bam":
        raise ValueError(f"The file {bam} is not a BAM file.")

    # Check that the bam files is queryname sorted
    check_bam_sorted_by_queryname(str(bam))

    # Deduplicate the BAM file
    stats = mccnado.deduplicate_bam(str(bam), str(output))
    print("Deduplication summary:")
    print(f"  Total molecules:     {stats.total_molecules}")
    print(f"  Unique molecules:    {stats.unique_molecules}")
    print(f"  Duplicate molecules: {stats.duplicate_molecules}")


@app.command()
def combine_ligation_junction_coolers(
    clrs: List[pathlib.Path],
    outfile: pathlib.Path,
):
    """
    Combine ligation junctions from multiple Cooler formatted files into a single file.
    """
    from .storage import CoolerBinsLinker, CoolerMerger

    # Check if the Cooler files exist
    for clr in clrs:
        if not clr.exists():
            raise FileNotFoundError(f"The file {clr} does not exist.")
        # Check if the file is a Cooler file
        if clr.suffix not in [".cool", ".mcool"]:
            raise ValueError(f"The file {clr} is not a Cooler file.")

    # Combine the Cooler files -- TODO: allow for names to be passed in
    clr_merger = CoolerMerger(clrs, outfile)
    clr_merger.merge()
    # Check if the output file exists
    if not outfile.exists():
        raise FileNotFoundError(
            f"The file {outfile} does not exist. Error merging files."
        )
    # Link the bins in the Cooler file to save space
    clr_bins_linker = CoolerBinsLinker(outfile)
    clr_bins_linker.link_bins()


@app.command()
def split_viewpoint_reads(bam: pathlib.Path, output: pathlib.Path):
    """
    Split reads containing viewpoint sequences into constituent segments.
    """
    # Check if the BAM file exists
    if not bam.exists():
        raise FileNotFoundError(f"The file {bam} does not exist.")

    # Check if the file is a BAM file
    if bam.suffix != ".bam":
        raise ValueError(f"The file {bam} is not a BAM file.")

    # Split viewpoint reads from the BAM file
    mccnado.split_viewpoint_reads(str(bam), str(output))


@app.command()
def deduplicate_fastq(
    fastq1: pathlib.Path,
    output1: pathlib.Path,
    fastq2: pathlib.Path = typer.Option(
        None, "--fastq2", help="Optional R2 FASTQ file"
    ),
    output2: pathlib.Path = typer.Option(
        None, "--output2", help="Optional output R2 FASTQ file"
    ),
):
    """
    Remove duplicate reads from FASTQ files.
    """
    # Check if the FASTQ files exist
    if not fastq1.exists():
        raise FileNotFoundError(f"The file {fastq1} does not exist.")

    # Validate file extensions
    valid_extensions = [".fastq", ".fq", ".fastq.gz", ".fq.gz"]
    if fastq1.suffix not in valid_extensions and not any(
        str(fastq1).endswith(ext) for ext in valid_extensions
    ):
        raise ValueError(f"The file {fastq1} does not appear to be a FASTQ file.")

    if fastq2 is not None:
        if not fastq2.exists():
            raise FileNotFoundError(f"The file {fastq2} does not exist.")
        if output2 is None:
            raise ValueError("output2 is required when fastq2 is provided")

        # Deduplicate paired-end FASTQ files
        stats = mccnado.deduplicate_fastq(
            str(fastq1), str(output1), str(fastq2), str(output2)
        )
    else:
        # Deduplicate single-end FASTQ file
        stats = mccnado.deduplicate_fastq(str(fastq1), str(output1))

    # Print deduplication summary
    print("Deduplication summary:")
    print(f"  Total reads:     {stats['total_reads']}")
    print(f"  Unique reads:    {stats['unique_reads']}")
    print(f"  Duplicate reads: {stats['duplicate_reads']}")


@app.command()
def differential(
    mcc_outdir: Optional[pathlib.Path] = typer.Option(
        None, help="MCCNado output directory to search for pairs files"
    ),
    sample_sheet: Optional[pathlib.Path] = typer.Option(
        None,
        help="Path to a CSV/TSV sample sheet. Must contain 'path' column. Optional 'samplename' and condition columns.",
    ),
    peaks: pathlib.Path = typer.Option(..., help="Path to peaks file (BED or TSV)"),
    output: pathlib.Path = typer.Option(..., help="Output directory"),
    design: str = typer.Option(
        "condition", help="Design formula (column names in metadata)"
    ),
    min_counts: int = typer.Option(10, help="Minimum total counts to retain a feature"),
    pattern: str = typer.Option(
        "**/*.pairs.gz", help="Glob pattern for finding files if using mcc_outdir"
    ),
    regex: Optional[str] = typer.Option(
        None,
        help="Regex to extract metadata from file paths if using mcc_outdir. Named groups will be columns.",
    ),
    aggregate_by: Optional[str] = typer.Option(
        None,
        help="Column to aggregate technical replicates by. If not provided, defaults to 'samplename' (no aggregation unless duplicates exist).",
    ),
    size_factors_dir: Optional[pathlib.Path] = typer.Option(
        None,
        help="Directory containing JSON size factor files (*_ligation_stats.json). If provided, uses n_cis counts for normalization.",
    ),
):
    """
    Run differential interaction analysis.

    You must provide either --mcc-outdir (to auto-find files) or --sample-sheet (for explicit control).
    """
    import pandas as pd
    from mccnado.io import (
        discover_pairs_files,
        read_pairs_positions,
        count_overlaps_at_peaks,
        find_files_with_regex,
    )
    from mccnado.differential import (
        DifferentialAnalysis,
        aggregate_counts,
        filter_results,
        load_size_factors,
    )

    if not output.exists():
        output.mkdir(parents=True, exist_ok=True)

    metadata = pd.DataFrame()

    # ... (rest of function until aggregation)
    # Note: I need to preserve the surrounding code context or include it.
    # Since I cannot see the line numbers perfectly aligning with my previous view due to potential shifts
    # I will be careful.

    # Actually, I should just replace the signature and the Analysis init call.
    # Let's replace the signature first.

    # ... skipping lines for brevity in thought, generating correct replacement ...

    # 1. Load Metadata / Discover Files
    if sample_sheet:
        print(f"Loading sample sheet from {sample_sheet}...")
        try:
            sep = "\t" if sample_sheet.suffix == ".tsv" else ","
            metadata = pd.read_csv(sample_sheet, sep=sep)
            if "path" not in metadata.columns:
                print("Error: Sample sheet must contain a 'path' column.")
                raise typer.Exit(code=1)
            # Ensure paths are Path objects
            metadata["path"] = metadata["path"].apply(lambda p: pathlib.Path(p))

            # Check file existence
            missing = [p for p in metadata["path"] if not p.exists()]
            if missing:
                print(f"Warning: {len(missing)} files in sample sheet do not exist.")

        except Exception as e:
            print(f"Error reading sample sheet: {e}")
            raise typer.Exit(code=1)

    elif mcc_outdir:
        if not mcc_outdir.exists():
            print(f"Error: MCC output directory {mcc_outdir} does not exist.")
            raise typer.Exit(code=1)

        print(f"Discovering files in {mcc_outdir}...")
        if regex:
            print(f"Using regex: {regex}")
            metadata = find_files_with_regex(
                mcc_outdir, file_pattern=pattern, path_regex=regex
            )
        else:
            # Default MCCNado discovery if no regex provided, but respect pattern
            # If pattern is default, discover_pairs_files uses its own default.
            # We can use discover_pairs_files but pass pattern?
            # discover_pairs_files in input_processing now accepts pattern.
            metadata = discover_pairs_files(mcc_outdir, pattern=pattern)

        if metadata.empty:
            print("Error: No pairs files found matching the criteria.")
            raise typer.Exit(code=1)
    else:
        print("Error: You must provide either --mcc-outdir or --sample-sheet.")
        raise typer.Exit(code=1)

    print(f"Found {len(metadata)} samples.")
    if "samplename" not in metadata.columns:
        print("Warning: 'samplename' column not found. Using filenames as samplenames.")
        metadata["samplename"] = metadata["path"].apply(lambda p: p.stem)

    # 2. Load peaks
    print(f"Loading peaks from {peaks}...")
    try:
        if peaks.suffix == ".bed":
            peaks_df = pd.read_csv(
                peaks, sep="\t", header=None, names=["Chromosome", "Start", "End"]
            )
        else:
            # Assume TSV with headers
            peaks_df = pd.read_csv(peaks, sep="\t")
    except Exception as e:
        print(f"Error reading peaks file: {e}")
        raise typer.Exit(code=1)

    # 3. Count overlaps
    print("Counting overlaps...")
    counts_dict = {}

    unique_ids = []
    for i, row in metadata.iterrows():
        unique_id = row["samplename"]
        if unique_id in counts_dict:
            unique_id = f"{unique_id}_{i}"
        unique_ids.append(unique_id)

        print(f"  Processing {unique_id} ({row['path'].name})...")
        try:
            interactions = read_pairs_positions(row["path"])
            counts_dict[unique_id] = count_overlaps_at_peaks(peaks_df, interactions)
        except Exception as e:
            print(f"Error processing {row['path']}: {e}")
            continue

    metadata["unique_id"] = unique_ids

    if not counts_dict:
        print("No overlaps counted across samples.")
        raise typer.Exit(code=1)

    counts_df = pd.DataFrame(counts_dict).fillna(0)

    # 4. Aggregate technical replicates
    # Use aggregate_by if provided. If not, and 'samplename' has duplicates (after stripping unique suffix we added?), aggregate?
    # Actually, we should aggregate by `aggregate_by` column if provided.

    metadata_for_agg = metadata.set_index("unique_id")

    if aggregate_by:
        if aggregate_by not in metadata.columns:
            print(f"Error: Aggregation column '{aggregate_by}' not found in metadata.")
            raise typer.Exit(code=1)
        group_col = aggregate_by
        print(f"Aggregating counts by {group_col}...")
    elif "without_sublib" in metadata.columns:
        # Fallback to legacy behavior if explicitly present?
        # Or just don't aggregate if not asked?
        # User said "much more generic". Let's not assume 'without_sublib' unless they ask or it's clearly the intention.
        # Better default: Do NOT aggregate unless requested.
        group_col = "samplename"
        # But wait, we added unique_id.
        # If user didn't request aggregation, we use 'samplename' as the group.
        # If 'samplename' had duplicates, we forced unique_ids.
        # So if we group by 'samplename', we effectively aggregate duplicates.
        print("Grouping by samplename (aggregating duplicates if any)...")
    else:
        group_col = "samplename"

    # Aggregation
    counts_agg = aggregate_counts(counts_df, metadata_for_agg, group_col)

    # Prepare metadata for DE
    # We need one row per group.
    # We take the first row for each group? Or drop duplicates?
    # If other columns vary within group, we might lose info/be arbitrary.
    metadata_agg = metadata.drop_duplicates(subset=[group_col]).set_index(group_col)

    # -----------------------------------------------------
    # Load Size Factors
    # -----------------------------------------------------
    size_factors = None
    if size_factors_dir:
        print(f"Loading size factors from {size_factors_dir}...")
        # We need a viewpoint for load_size_factors.
        # Typically viewpoint is constant for a run.
        # "viewpoint" column in metadata might exist.
        viewpoints = (
            metadata["viewpoint"].unique() if "viewpoint" in metadata.columns else []
        )
        if len(viewpoints) == 1:
            vp = viewpoints[0]
            print(f"Using viewpoint: {vp}")
            # Try load
            size_factors = load_size_factors(
                size_factors_dir,
                viewpoint=vp,
                samples=list(
                    metadata_agg.index
                ),  # These are the aggregated sample names
                calculate=True,
            )
        elif len(viewpoints) > 1:
            print(
                f"Warning: Multiple viewpoints detected ({viewpoints}). Loading size factors might be ambiguous. Using first one: {viewpoints[0]}"
            )
            # Or maybe we need to support multiple viewpoints? For now keep simple
            size_factors = load_size_factors(
                size_factors_dir,
                viewpoint=viewpoints[0],
                samples=list(metadata_agg.index),
                calculate=True,
            )
        else:
            print(
                "Warning: No viewpoint information found in metadata. Cannot load size factors."
            )

    # 5. Run Differential Analysis
    print("Running differential analysis...")
    factors = [f.strip() for f in design.split("+")]

    for f in factors:
        if f not in metadata_agg.columns:
            # Try basic inference if missing
            if f == "condition" and "condition" not in metadata_agg.columns:
                print("Attempting to infer 'condition' from index...")
                metadata_agg["condition"] = metadata_agg.index.to_series().apply(
                    lambda x: (
                        "knockdown"
                        if "knockdown" in x.lower()
                        else ("control" if "control" in x.lower() else "unknown")
                    )
                )

            if f not in metadata_agg.columns:
                print(
                    f"Error: Design factor '{f}' not found in metadata. Available: {metadata_agg.columns.tolist()}"
                )
                raise typer.Exit(code=1)

    try:
        da = DifferentialAnalysis(
            counts_matrix=counts_agg,
            metadata=metadata_agg,
            design_factors=factors,
            min_counts=min_counts,
            size_factors=size_factors,
        )

        results = da.run()

        # 6. Save results
        print(f"Saving results to {output}...")
        results.to_csv(output / "differential_results.csv")

        sig_results = filter_results(results)
        sig_results.to_csv(output / "significant_differential_results.csv")

        print("Done!")

    except Exception as e:
        print(f"Error running differential analysis: {e}")
        # import traceback
        # traceback.print_exc()
        raise typer.Exit(code=1)


def main():
    """
    Main function to run the CLI.
    """
    app()


if __name__ == "__main__":
    main()
