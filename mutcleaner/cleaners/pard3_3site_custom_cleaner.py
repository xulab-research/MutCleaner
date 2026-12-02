"""Dataset-specific cleaning steps."""

from __future__ import annotations

import pandas as pd

from ..core.pipeline import pipeline_step

_REFERENCE = "MANVEKMSVAVTPQQAAVMREAVEAGEYATASEIVREAVRDWLAKRELRHDDIRRLRQLWDEGKASGRPEPVDFDALRKEARQKLTEVPPNGR"


@pipeline_step
def _prepare_table(table: pd.DataFrame, label_column: str) -> pd.DataFrame:
    """Map source rows to the reference, sequence and label columns.

    Parameters
    ----------
    table : pd.DataFrame
        Source rows to standardize.
    label_column : str
        Name of the source fitness measurement to use as the label.

    Returns
    -------
    pd.DataFrame
        Standardized input rows for the remaining pipeline steps.
    """
    reference = _REFERENCE
    positions = (60, 63, 79)
    variants = table["Variant"].astype("string")
    if not variants.str.len().eq(len(positions)).fillna(False).all():
        raise ValueError("Unexpected length in Variant")
    sequences = variants.str[0].radd(reference[: positions[0]])
    for index, (left, right) in enumerate(zip(positions, positions[1:]), start=1):
        sequences = sequences + reference[left + 1 : right] + variants.str[index]
    sequences = sequences + reference[positions[-1] + 1 :]
    return pd.DataFrame({"name": "ParD3", "wt_seq": reference, "mut_seq": sequences, "label": pd.to_numeric(table[label_column], errors="coerce"), "wt_marker": sequences.eq(reference).map({True: "WT", False: "variant"})})
