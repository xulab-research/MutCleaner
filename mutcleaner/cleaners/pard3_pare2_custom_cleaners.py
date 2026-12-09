"""Dataset-specific cleaning steps."""

from __future__ import annotations

import pandas as pd

from ..core.pipeline import pipeline_step

__all__ = ["prepare_table"]

_REFERENCE = "MANVEKMSVAVTPQQAAVMREAVEAGEYATASEIVREAVRDWLAKRELRHDDIRRLRQLWDEGKASGRPEPVDFDALRKEARQKLTEVPPNGR"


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
    reference = _REFERENCE
    positions = (60, 63, 79)
    variants = table["Variant"].astype("string")
    if not variants.str.len().eq(len(positions)).fillna(False).all():
        raise ValueError("Unexpected length in Variant")
    sequences = variants.str[0].radd(reference[: positions[0]])
    for index, (left, right) in enumerate(zip(positions, positions[1:]), start=1):
        sequences = sequences + reference[left + 1 : right] + variants.str[index]
    sequences = sequences + reference[positions[-1] + 1 :]
    return pd.DataFrame({"name": "ParD3", "wt_seq": reference, "mut_seq": sequences, "label": pd.to_numeric(table["W_ParE2"], errors="coerce"), "wt_marker": sequences.eq(reference).map({True: "WT", False: "variant"})})
