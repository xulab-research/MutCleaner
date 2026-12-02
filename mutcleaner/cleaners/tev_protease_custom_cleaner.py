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
    sequences = table["Complete Sequence"]
    return pd.DataFrame({"name": "TEV_wt_sequence", "wt_seq": reference, "mut_seq": sequences, "label": pd.to_numeric(table["Fitness Mean"], errors="coerce"), "wt_marker": sequences.eq(reference).map({True: "WT", False: "variant"})})
