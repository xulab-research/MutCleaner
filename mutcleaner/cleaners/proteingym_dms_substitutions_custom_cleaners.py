# mutcleaner/cleaners/proteingym_dms_substitutions_custom_cleaners.py
from __future__ import annotations

import shutil
import tempfile
import zipfile
from pathlib import Path
from typing import TYPE_CHECKING

import pandas as pd
from tqdm import tqdm

from ..core.pipeline import multiout_step

if TYPE_CHECKING:
    from typing import List, Optional, Union

__all__ = ["read_proteingym_dms_substitutions_data"]


def __dir__() -> List[str]:
    return __all__


@multiout_step(main="success", failed="failed", reference_metadata="reference_metadata")
def read_proteingym_dms_substitutions_data(data_path: Union[str, Path], metadata_path: Optional[Union[str, Path]] = None) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """
    Read ProteinGym substitution assays and optionally join their metadata by filename.

    Parameters
    ----------
    data_path : Union[str, Path]
        Directory of assay CSV files, a ZIP containing them, or a single assay CSV.
    metadata_path : str or Path, optional
        CSV containing one row per assay, keyed by DMS_filename.

    Returns
    -------
    MultiOutput
        Combined mutation rows in ``main`` and failed file details in ``side["failed"]``.
        ``side["reference_metadata"]`` contains the matched metadata rows, one per
        assay, with missing values represented by None. It is empty for DMS-only input.

    Raises
    ------
    FileNotFoundError
        If data_path does not exist
    ValueError
        If no assay files can be processed, or a filename mapping is missing or ambiguous.

    Examples
    --------
    >>> result = read_proteingym_dms_substitutions_data("ProteinGym_DMS_substitutions.zip", metadata_path="ProteinGym_metadata.csv")
    >>> assay_metadata = result.side["reference_metadata"]
    """
    data_path = Path(data_path)

    if not data_path.exists():
        raise FileNotFoundError(f"Data path does not exist: {data_path}")

    temp_dir = None

    # Handle zip file extraction
    if data_path.suffix.lower() == ".zip":
        tqdm.write(f"Extracting ProteinGym zip file: {data_path}")

        # Create temporary directory
        temp_dir = Path(tempfile.mkdtemp(prefix="proteingym_"))

        try:
            # Extract zip file
            with zipfile.ZipFile(data_path, "r") as zip_ref:
                zip_ref.extractall(temp_dir)

            # Find the actual data directory in extracted content
            # Look for directories containing CSV files
            data_dirs = []
            for item in temp_dir.rglob("*"):
                if item.is_dir() and any(item.glob("*.csv")):
                    data_dirs.append(item)

            if not data_dirs and any(temp_dir.glob("*.csv")):
                data_dirs.append(temp_dir)
            if not data_dirs:
                raise ValueError("No directories with CSV files found in zip")

            # Use the directory with most CSV files (main dataset directory)
            working_dir = max(data_dirs, key=lambda d: len(list(d.glob("*.csv"))))
            tqdm.write(f"Using directory: {working_dir.name}")

        except Exception as e:
            if temp_dir and temp_dir.exists():
                shutil.rmtree(temp_dir)
            raise RuntimeError(f"Failed to extract zip file: {e}")

    elif data_path.is_dir():
        working_dir = data_path
    elif data_path.suffix.lower() == ".csv":
        working_dir = data_path.parent
    else:
        raise ValueError(f"Expected a ProteinGym ZIP file, directory or assay CSV: {data_path}")

    # Find all CSV files
    csv_files = [data_path] if data_path.is_file() and data_path.suffix.lower() == ".csv" else list(working_dir.glob("*.csv"))
    if metadata_path is not None:
        metadata_path = Path(metadata_path).resolve()
        csv_files = [csv_file for csv_file in csv_files if csv_file.resolve() != metadata_path]
    if not csv_files:
        error_msg = f"No CSV files found in {working_dir}"
        if temp_dir:
            shutil.rmtree(temp_dir)
        raise ValueError(error_msg)

    tqdm.write(f"Found {len(csv_files)} ProteinGym CSV files to process")

    combined_data = []
    failed_data = []

    try:
        for csv_file in tqdm(csv_files, desc="Processing ProteinGym files"):
            try:
                # Extract protein name from filename (without extension)
                protein_name = csv_file.stem

                # Read CSV file
                df = pd.read_csv(csv_file)

                # Check if required ProteinGym columns exist
                required_cols = ["mutant", "mutated_sequence", "DMS_score"]
                missing_cols = [col for col in required_cols if col not in df.columns]
                if missing_cols:
                    error_msg = f"Missing columns {missing_cols}"
                    tqdm.write(f"Warning: {csv_file.name} {error_msg}, skipping")
                    failed_data.append(
                        {
                            "filename": csv_file.name,
                            "protein_name": protein_name,
                            "error_type": "missing_columns",
                            "error_message": error_msg,
                            "missing_columns": str(missing_cols),
                        }
                    )
                    continue

                # Add protein name column
                df["name"] = protein_name
                if metadata_path is not None:
                    df["DMS_filename"] = csv_file.name

                # Reorder columns: put standard columns first
                standard_columns = ["name", "mutant", "mutated_sequence", "DMS_score"]
                other_columns = [col for col in df.columns if col not in standard_columns]
                final_columns = standard_columns + other_columns
                df = df[final_columns]

                combined_data.append(df)

            except Exception as e:
                error_msg = f"{type(e).__name__}: {str(e)}"
                tqdm.write(f"Error processing {csv_file.name}: {error_msg}")
                failed_data.append(
                    {
                        "filename": csv_file.name,
                        "protein_name": csv_file.stem,
                        "error_type": type(e).__name__,
                        "error_message": error_msg,
                        "missing_columns": None,
                    }
                )
                continue

    finally:
        # Cleanup temporary directory if created
        if temp_dir and temp_dir.exists():
            tqdm.write(f"Cleaning up temporary directory: {temp_dir}")
            shutil.rmtree(temp_dir)

    if not combined_data:
        raise ValueError("No data could be processed from any CSV files")

    # Combine all successful dataframes
    success_df = pd.concat(combined_data, ignore_index=True)

    # Create failed dataframe
    failed_df = pd.DataFrame(failed_data) if failed_data else pd.DataFrame()

    # Log processing results
    total_files = len(csv_files)
    success_files = len(combined_data)
    del combined_data
    failed_files = len(failed_data)

    tqdm.write(f"Successfully processed {success_files}/{total_files} files")

    if failed_files > 0:
        tqdm.write(f"Failed to process {failed_files} files")
        if not failed_df.empty:
            error_types = failed_df["error_type"].value_counts()
            tqdm.write(f"Error types: {dict(error_types)}")

    metadata_columns = ["DMS_filename", "source_doi", "source_url", "measured_property", "label_direction", "assay"]
    if metadata_path is not None:
        metadata = pd.read_csv(metadata_path, skipinitialspace=True, keep_default_na=False, dtype=str, usecols=lambda column: column.strip() in metadata_columns)
        metadata = metadata.rename(columns=str.strip)[metadata_columns]
        for column in metadata_columns:
            metadata[column] = metadata[column].str.strip()
        filenames = metadata["DMS_filename"]
        if filenames.eq("").any():
            raise ValueError("Empty DMS_filename in ProteinGym metadata")
        duplicate_filenames = filenames[filenames.duplicated()].unique()
        if len(duplicate_filenames):
            raise ValueError(f"Duplicate DMS_filename in ProteinGym metadata: {', '.join(duplicate_filenames)}")
        assay_filenames = success_df["DMS_filename"].unique()
        missing_filenames = sorted(set(assay_filenames).difference(filenames))
        if missing_filenames:
            raise ValueError(f"Missing ProteinGym metadata for: {', '.join(missing_filenames)}")

        reference_metadata = metadata.loc[filenames.isin(assay_filenames)].astype(object).replace("", None)
        # Repeated assay annotations share categorical codes across mutation rows.
        success_df = success_df.merge(reference_metadata.astype("category"), on="DMS_filename", how="left", validate="many_to_one", suffixes=(None, None))
    else:
        reference_metadata = pd.DataFrame(columns=metadata_columns)

    tqdm.write(f"Combined ProteinGym dataset shape: {success_df.shape}")
    return success_df, failed_df, reference_metadata
