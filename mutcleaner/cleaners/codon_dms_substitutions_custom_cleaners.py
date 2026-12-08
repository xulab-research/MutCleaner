from __future__ import annotations

import tempfile
import zipfile
from pathlib import Path

import pandas as pd
from tqdm import tqdm

from ..core.pipeline import multiout_step
from ..utils.sequence_io import load_sequences


@multiout_step(main="data", reference_metadata="reference_metadata")
def read_codon_dms_substitutions_dataset(data_path: str | Path, metadata_path: str | Path | None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read the Codon DMS assays and their MaveDB experiment metadata.

    Parameters
    ----------
    data_path : str or Path
        ZIP archive or extracted directory containing the score set directories.
        Each score set supplies a ``data.csv`` and a ``wt.fasta``.
    metadata_path : str, Path or None
        CSV keyed by score set directory name in the ``urn_name`` column.
        Pass None to read only the assay data.

    Returns
    -------
    MultiOutput
        ``main`` contains the combined mutation rows with ``name`` and
        ``wt_sequence``. The ``reference_metadata`` side output contains one
        row per score set and is empty when no metadata path is supplied.

    Raises
    ------
    FileNotFoundError
        If a supplied input path does not exist.
    ValueError
        If no valid assays are found, an assay FASTA does not contain exactly
        one sequence, or the supplied metadata CSV contains no score sets.
    """
    fields = ["urn_name", "experiment_title", "shortDescription", "abstractText", "methodText", "urn"]
    if metadata_path is None:
        reference_metadata = pd.DataFrame(columns=fields)
    else:
        reference_metadata = pd.read_csv(metadata_path, usecols=fields, dtype=str, keep_default_na=False)
        if reference_metadata.empty:
            raise ValueError("The MaveDB metadata CSV contains no score sets.")

    data_path = Path(data_path)

    if not data_path.exists():
        raise FileNotFoundError(f"Data path does not exist: {data_path}")

    temp_dir = None

    try:
        if data_path.suffix.lower() == ".zip":
            tqdm.write(f"Extracting Codon DMS Substitutions Dataset: {data_path}")
            temp_dir = tempfile.TemporaryDirectory(prefix="codon_dms_")
            working_dir = Path(temp_dir.name)

            with zipfile.ZipFile(data_path, "r") as zip_ref:
                zip_ref.extractall(working_dir)
        elif data_path.is_dir():
            working_dir = data_path
        else:
            raise ValueError(f"Data path must be a directory or ZIP file: {data_path}")

        assay_dirs = sorted(path for path in working_dir.rglob("*") if path.is_dir() and (path / "data.csv").exists() and (path / "wt.fasta").exists())

        if not assay_dirs:
            raise ValueError(f"No assay directories found in {data_path}")

        tqdm.write(f"Found {len(assay_dirs)} MaveDB assays to process")

        datasets = []

        for assay_dir in tqdm(assay_dirs, desc="Reading Codon DMS assays"):
            wt_sequences = load_sequences(assay_dir / "wt.fasta")

            if len(wt_sequences) != 1:
                raise ValueError(f"Expected one wild-type sequence in {assay_dir / 'wt.fasta'}, " f"found {len(wt_sequences)}")

            df = pd.read_csv(assay_dir / "data.csv")
            df["wt_sequence"] = next(iter(wt_sequences.values()))
            df["name"] = assay_dir.name
            datasets.append(df)

        dataset = pd.concat(datasets, ignore_index=True)

        tqdm.write(f"Loaded Codon DMS Substitutions Dataset: " f"{len(dataset)} mutation records from {len(assay_dirs)} assays")

        return dataset, reference_metadata

    finally:
        if temp_dir is not None:
            temp_dir.cleanup()
