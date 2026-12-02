"""Dataset-specific cleaning steps."""

from __future__ import annotations

import pandas as pd

from pathlib import Path

from ..core.pipeline import pipeline_step
from ..core.sequence import ProteinSequence, load_sequences_from_fasta


@pipeline_step
def _prepare_table(table: pd.DataFrame, reference_fasta: str | Path) -> pd.DataFrame:
    """Map source rows to the reference, sequence and label columns.

    Parameters
    ----------
    table : pd.DataFrame
        Source rows to standardize.
    reference_fasta : str or Path
        Path to a FASTA file containing the reference sequence.

    Returns
    -------
    pd.DataFrame
        Standardized input rows for the remaining pipeline steps.
    """
    (reference,) = (str(sequence) for sequence in load_sequences_from_fasta(reference_fasta, ProteinSequence).values())
    positions = (283, 284, 287, 288)
    variants = table["Variants"].astype("string")
    if not variants.str.len().eq(len(positions)).fillna(False).all():
        raise ValueError("Unexpected length in Variants")
    sequences = variants.str[0].radd(reference[: positions[0]])
    for index, (left, right) in enumerate(zip(positions, positions[1:]), start=1):
        sequences = sequences + reference[left + 1 : right] + variants.str[index]
    sequences = sequences + reference[positions[-1] + 1 :]
    fitness = pd.to_numeric(table["Fitness"], errors="coerce")
    reference_rows = sequences.eq(reference)
    baseline = fitness.loc[reference_rows].item()
    if not 0 < baseline < float("inf"):
        raise ValueError("PhoQ requires a positive finite wild-type fitness")
    return pd.DataFrame({"name": "PhoQ", "wt_seq": reference, "mut_seq": sequences.loc[~reference_rows], "label": fitness.loc[~reference_rows] / baseline})
