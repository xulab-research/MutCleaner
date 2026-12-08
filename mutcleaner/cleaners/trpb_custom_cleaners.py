# mutcleaner/cleaners/trpb_custom_cleaners.py
from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

from ..core.pipeline import pipeline_step

if TYPE_CHECKING:
    from typing import Dict, List, Tuple

__all__ = ["standardize_trpb_mutation_dataset"]


def __dir__() -> List[str]:
    return __all__


@pipeline_step
def standardize_trpb_mutation_dataset(df: pd.DataFrame, positions: Dict[str, Tuple[str, int]]) -> pd.DataFrame:
    """Standardize TrpB amino acid columns into a unified mutation string column.

    Parameters
    ----------
    df : pandas.DataFrame
        Raw TrpB mutation dataset containing amino acid state columns listed in
        ``positions`` (for example, ``AA1``-``AA4`` for the 4-site library or
        ``AA1``-``AA3`` for a 3-site library).
    positions : Dict[str, Tuple[str, int]]
        Mapping from each amino acid column name to its ``(wt_aa, pos)`` pair,
        where ``pos`` is the zero-based residue index in the Tm9D8* reference
        sequence.

    Returns
    -------
    pandas.DataFrame
        Copy of ``df`` with a ``mutation_name`` column containing comma-separated
        zero-based substitutions or ``"WT"`` when all targeted sites match the
        parent sequence.
    """
    df = df.copy()
    columns = list(positions)
    specs = [positions[col] for col in columns]
    df["mutation_name"] = [
        ",".join(f"{wt}{pos}{mut}" for mut, (wt, pos) in zip(values, specs) if mut != wt) or "WT"
        for values in zip(*(df[col].tolist() for col in columns))
    ]
    return df
