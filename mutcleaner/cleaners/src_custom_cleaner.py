"""Prepare published Src fitness and MoCHI scores."""

from __future__ import annotations

import pandas as pd

from pathlib import Path

from ..core.pipeline import pipeline_step
from ..core.sequence import ProteinSequence, load_sequences_from_fasta

__all__ = ["prepare_src_scores", "average_src_fitness"]

SRC_REFERENCE_IDS = {
    "FL": "c-Src_full_length_UNIPROT_P12931",
    "KD": "c-Src_KD_E261_L536_UNIPROT_P12931",
}


@pipeline_step
def prepare_src_scores(table: pd.DataFrame, reference_fasta: str | Path, construct: str, label_column: str, score_type: str) -> pd.DataFrame:
    """Select a score column and pair its annotations with the matching reference.

    Fitness uses UniProt numbering and MoCHI uses numbering relative to residue
    268. Convert both to zero-based indices before validating annotations.
    """
    (reference,) = load_sequences_from_fasta(reference_fasta, ProteinSequence).values()
    if len(reference) != 536:
        raise ValueError("Src requires the 536-residue P12931 reference")
    ref_seq = str(reference) if construct == "FL" else str(reference)[260:]
    first_position = 1 if construct == "FL" else 261
    annotation = table["variant_name"] if score_type == "fitness" else table["id"]
    labels = pd.to_numeric(table[label_column], errors="coerce")
    valid = annotation.notna() & annotation.str.upper().ne("WT") & ~annotation.str.contains("*", regex=False, na=False)
    valid &= labels.between(-float("inf"), float("inf"), inclusive="neither")
    offset = first_position if score_type == "fitness" else first_position - 267

    def normalize(annotation: str) -> str:
        parts = []
        for token in annotation.split():
            if len(token) < 3 or not token[1:-1].isdigit():
                raise ValueError(f"Invalid Src substitution: {token!r}")
            index = int(token[1:-1]) - offset
            if index < 0:
                raise ValueError(f"Src position precedes the reference: {token!r}")
            parts.append(f"{token[0]}{index}{token[-1]}")
        return ",".join(parts)

    return pd.DataFrame(
        {
            "name": SRC_REFERENCE_IDS[construct],
            "wt_seq": ref_seq,
            "mut_info": annotation.loc[valid].map(normalize),
            "label": labels.loc[valid],
        },
    )


@pipeline_step
def average_src_fitness(table: pd.DataFrame) -> pd.DataFrame:
    """Average finite scores that represent the same variant across library blocks."""
    columns = ["name", "wt_seq", "mut_info"]
    return table.groupby(columns, sort=False, as_index=False)["label"].mean()
