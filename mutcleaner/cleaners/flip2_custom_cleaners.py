"""Read FLIP2 assay tables and their metadata."""

from __future__ import annotations

import zipfile
from pathlib import Path, PurePosixPath

import pandas as pd

from ..core.pipeline import multiout_step

__all__ = ["read_flip2_data"]


@multiout_step(main="success", reference_metadata="reference_metadata")
def read_flip2_data(data_path: str | Path, metadata_path: str | Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Combine FLIP2 assay CSVs and attach their metadata by filename stem.

    Parameters
    ----------
    data_path : str or Path
        ZIP archive containing one CSV per assay, optionally inside a directory.
    metadata_path : str or Path
        Metadata CSV keyed by ``name``, for example ``amylase`` for ``amylase.csv``.

    Returns
    -------
    MultiOutput
        The main DataFrame contains the original assay columns, the filename stem
        in ``name``, and the seven metadata fields. The ``reference_metadata``
        artifact contains one metadata row per assay in the archive.
    """
    metadata_path = Path(metadata_path)
    metadata = pd.read_csv(metadata_path)
    metadata = metadata.set_index("name", verify_integrity=True)

    assays = {}
    with zipfile.ZipFile(data_path) as archive:
        for member in archive.infolist():
            path = PurePosixPath(member.filename)
            if member.is_dir() or path.suffix.lower() != ".csv":
                continue
            name = path.stem
            if name in assays:
                raise ValueError(f"Multiple FLIP2 CSV files have the same name: {name}")
            if name not in metadata.index:
                if path.name == metadata_path.name:
                    continue
                raise ValueError(f"Missing FLIP2 metadata for {member.filename}")

            with archive.open(member) as source:
                assay = pd.read_csv(source, keep_default_na=False, na_values=[""], float_precision="round_trip")
            missing = {"sequence", "target"}.difference(assay.columns)
            if missing:
                raise ValueError(f"{member.filename} is missing columns: {', '.join(sorted(missing))}")
            assay.insert(0, "name", name)
            assays[name] = assay

    if not assays:
        raise ValueError("No FLIP2 assay CSV files found in the ZIP archive")

    data = pd.concat(assays.values(), ignore_index=True)
    reference_metadata = metadata.loc[list(assays)].reset_index()
    data = data.merge(reference_metadata.astype("category"), on="name", how="left", validate="many_to_one", suffixes=(None, None))
    
    return data, reference_metadata
