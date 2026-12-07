"""Prepare published CRX activity scores."""

from __future__ import annotations

import pandas as pd

from pathlib import Path

from ..core.pipeline import pipeline_step
from ..core.sequence import ProteinSequence, load_sequences_from_fasta

__all__ = ["prepare_crx_activity"]


@pipeline_step
def prepare_crx_activity(table: pd.DataFrame, reference_fasta: str | Path) -> pd.DataFrame:
    """Map Supplemental Table S3 residues and activity scores to the pipeline schema."""
    (reference,) = load_sequences_from_fasta(reference_fasta, ProteinSequence).values()
    if len(reference) != 299:
        raise ValueError("CRX requires the 299-residue O43186 reference")
    return pd.DataFrame(
        {
            "name": "CRX",
            "wt_seq": str(reference),
            "mut_info": table["var_ref"] + table["var_pos"].astype(int).astype(str) + table["var_alt"],
            "label": pd.to_numeric(table["normalized_activity_score_mean"], errors="coerce"),
        },
    )
