from pathlib import Path
import pandas as pd
import pyranges as pr
import re
from typing import Optional, List


def find_files_with_regex(
    search_dir: Path,
    file_pattern: str = "**/*.pairs.gz",
    path_regex: Optional[str] = None,
    samples: Optional[List[str]] = None,
) -> pd.DataFrame:
    """
    Find files matching a glob pattern and optionally extract metadata from their paths using regex.

    Args:
        search_dir: Directory to search in.
        file_pattern: Glob pattern for files (default: recursive search for .pairs.gz).
        path_regex: Optional regex with named groups to extract metadata from the full file path.
        samples: Optional list of specific sample names/files to limit search to (filtering on filename).

    Returns:
        pd.DataFrame: DataFrame with 'path', 'filename' and any extracted metadata columns.
    """
    search_path = Path(search_dir)
    files = list(search_path.glob(file_pattern))

    if not files:
        return pd.DataFrame()  # Empty result

    data = []
    regex = re.compile(path_regex) if path_regex else None

    for f in files:
        if samples and f.name not in samples and f.stem not in samples:
            continue

        entry = {
            "path": f,
            "filename": f.name,
            "samplename": f.stem.split(".")[0],  # Default samplename from filename stem
        }

        if regex:
            match = regex.search(str(f))
            if match:
                entry.update(match.groupdict())

        data.append(entry)

    return pd.DataFrame(data)


def discover_pairs_files(
    mcc_outdir: Path,
    pattern: str = "mcc/replicates/*/ligation_junctions/*.pairs.gz",
    infer_metadata: bool = True,
) -> pd.DataFrame:
    """
    Discover pairs files in the MCC output directory.

    This is a convenience wrapper for specific MCCNado output structure.

    Args:
        mcc_outdir: Path to the MCCNado output directory.
        pattern: Glob pattern to find pairs files relative to outdir.
        infer_metadata: If True, tries to infer generic metadata from standard path structure.

    Returns:
        pd.DataFrame: DataFrame containing paths and metadata.
    """
    # Default behavior matches standard output structure
    df = find_files_with_regex(mcc_outdir, file_pattern=pattern)

    if df.empty:
        return df

    if infer_metadata:
        # Try to clean up samplename if it looks like a file stem
        # Standard structure: .../replicates/<SAMPLENAME>/ligation_junctions/<VIEWPOINT>.pairs.gz
        # The 'samplename' from find_files_with_regex is the filename stem (viewpoint)
        # We want the sample name from the directory structure

        def extract_info(path):
            parts = path.parts
            try:
                # Expecting .../replicates/SAMPLENAME/ligation_junctions/filename
                reps_idx = parts.index("replicates")
                if reps_idx + 2 < len(parts):
                    return parts[reps_idx + 1]
            except ValueError:
                pass
            return path.parent.parent.name  # Fallback

        df["samplename"] = df["path"].apply(extract_info)
        df["viewpoint"] = df["filename"].apply(lambda x: x.split(".")[0])

    return df


def read_pairs_positions(pairs_path: Path) -> pr.PyRanges:
    """
    Read pairs file and convert to PyRanges.

    Args:
        pairs_path: Path to the pairs file.

    Returns:
        pr.PyRanges: PyRanges object containing positions from both read ends.
    """
    df = pd.read_csv(
        pairs_path,
        sep="\t",
        comment="#",
        header=None,
        names=["name", "chr1", "pos1", "chr2", "pos2", "strand1", "strand2"],
    )
    p1 = df[["chr1", "pos1"]].rename(columns={"chr1": "Chromosome", "pos1": "Start"})
    p2 = df[["chr2", "pos2"]].rename(columns={"chr2": "Chromosome", "pos2": "Start"})

    # Ensure end is start + 1 for point intervals
    p1["End"] = p1["Start"] + 1
    p2["End"] = p2["Start"] + 1

    return pr.concat([pr.PyRanges(p1), pr.PyRanges(p2)])


def count_overlaps_at_peaks(
    peaks: pd.DataFrame, interactions: pr.PyRanges
) -> pd.Series:
    """
    Count overlaps of interaction ends at specified peaks.

    Args:
        peaks: DataFrame containing peaks with Chromosome, Start, End.
        interactions: PyRanges object containing interaction ends.

    Returns:
        pd.Series: Series containing overlap counts indexed by peak_id.
    """
    # Create peak_id if not present or index
    if "peak_id" not in peaks.columns:
        peaks = peaks.assign(
            peak_id=lambda df: (
                df.Chromosome.astype(str)
                + ":"
                + df.Start.astype(str)
                + "-"
                + df.End.astype(str)
            )
        )

    gr_peaks = pr.PyRanges(peaks)

    # We use count_overlaps from pyranges
    return gr_peaks.count_overlaps(interactions).df.set_index("peak_id")[
        "NumberOverlaps"
    ]
