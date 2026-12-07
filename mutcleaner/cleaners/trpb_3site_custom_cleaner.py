"""Dataset-specific cleaning steps."""

from __future__ import annotations

import pandas as pd

from pathlib import Path

from ..core.pipeline import pipeline_step
from .basic_cleaners import read_dataset

_REFERENCE = "MKGYFGPYGGQYVPEILMGALEELEAAYEGIMKDESFWKEFNDLLRDYAGRPTPLYFARRLSEKYGARVYLKREDLLHTGAHKINNAIGQVLLAKLMGKTRIIAETGAGQHGVATATAAALFGMECVIYMGEEDTIRQKLNVERMKLLGAKVVPVKSGSRTLKDAIDEALRDWITNLQTTYYVFGSVVGPHPYPIIVRNFQKVIGEETKKQIPEKEGRLPDYIVACVSGGSNAAGIFYPFIDSGVKLIGVEAGGEGLETGKHAASLLKGKIGYLHGSKTFVLQDDWGQVQVSHSVSAGLDYSGVGPEHAYWRETGKVLYDAVTDEEALDAFIELSRLEGIIPALESSHALAYLKKINIKGKVVVVNLSGRGDKDLESVLNHPYVRERIRLEHHHHHH"
_LIBRARY_POSITIONS = {
    "LibA": (103, 104, 105),
    "LibB": (104, 105, 106),
    "LibC": (105, 106, 107),
    "LibD": (116, 117, 118),
    "LibE": (183, 184, 185),
    "LibF": (161, 165, 300),
    "LibG": (226, 227, 300),
    "LibH": (227, 229, 230),
    "LibI": (181, 182, 183),
}


@pipeline_step
def read_source(dataset_path: str | Path) -> pd.DataFrame:
    """Read the combined table or the author's per-library directory.

    Parameters
    ----------
    dataset_path : str or Path
        Combined fitness CSV or extracted per-library directory.

    Returns
    -------
    pd.DataFrame
        Combined fitness table with a library identifier for each row.
    """
    dataset_path = Path(dataset_path)
    if not dataset_path.is_dir():
        return read_dataset(dataset_path, file_format="csv", float_precision="round_trip")
    tables = []
    for library in _LIBRARY_POSITIONS:
        (library_path,) = (dataset_path / library).glob(f"*/{library}_simplified_AA_data.csv")
        tables.append(read_dataset(library_path, file_format="csv", float_precision="round_trip").assign(lib=library))
    return pd.concat(tables, ignore_index=True)


@pipeline_step
def prepare_table(table: pd.DataFrame) -> pd.DataFrame:
    """Map source rows to the reference, sequence and label columns.

    Parameters
    ----------
    table : pd.DataFrame
        Source rows to standardize.

    Returns
    -------
    pd.DataFrame
        Standardized input rows for the remaining pipeline steps.
    """
    datasets = []
    for library, rows in table.groupby("lib", sort=False, dropna=False):
        positions = _LIBRARY_POSITIONS[library]
        variants = rows["AAs"].astype("string")
        if not variants.str.len().eq(len(positions)).fillna(False).all():
            raise ValueError(f"Unexpected triplet length in {library}")
        sequences = variants.str[0].radd(_REFERENCE[: positions[0]])
        for index, (left, right) in enumerate(zip(positions, positions[1:]), start=1):
            sequences = sequences + _REFERENCE[left + 1 : right] + variants.str[index]
        sequences = sequences + _REFERENCE[positions[-1] + 1 :]
        datasets.append(pd.DataFrame({"name": library, "wt_seq": _REFERENCE, "mut_seq": sequences, "label": pd.to_numeric(rows["fitness"], errors="coerce"), "wt_marker": sequences.eq(_REFERENCE).map({True: "WT", False: "variant"})}))
    return pd.concat(datasets, ignore_index=True)
