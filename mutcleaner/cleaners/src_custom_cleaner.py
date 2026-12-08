"""Prepare published Src fitness and MoCHI scores."""

from __future__ import annotations

import pandas as pd

from pathlib import Path

from ..core.pipeline import multiout_step
from ..core.sequence import ProteinSequence, load_sequences_from_fasta

__all__ = ["prepare_src_scores"]

SRC_REFERENCE_IDS = {
    "FL": "c-Src_full_length_UNIPROT_P12931",
    "KD": "c-Src_KD_E261_L536_UNIPROT_P12931",
}


@multiout_step(main="prepared", trait_metadata="trait_metadata")
def prepare_src_scores(table: pd.DataFrame, reference_fasta: str | Path, construct: str, score_type: str) -> tuple[pd.DataFrame, dict[str, str]]:
    """Select the experimental construct and retain metadata from the source table."""
    (reference,) = load_sequences_from_fasta(reference_fasta, ProteinSequence).values()
    if len(reference) != 536:
        raise ValueError("Src requires the 536-residue P12931 reference")
    ref_seq = str(reference) if construct == "FL" else str(reference)[260:]
    annotation_column = "variant_name" if score_type == "fitness" else "id"
    prepared = table.assign(name=SRC_REFERENCE_IDS[construct], wt_seq=ref_seq, **{annotation_column: table[annotation_column].str.split().str.join(",")})
    metadata = {}
    if score_type == "weights" and "trait_name" in table:
        traits = table["trait_name"].dropna().unique()
        if len(traits) == 1 and traits[0] in {"Activity", "Folding"}:
            trait = traits[0]
            metadata = {
                "source_table": f"GSE247740_{construct}_weights_{trait}.txt.gz",
                "measured_property": "Stability" if trait == "Folding" else "Activity",
                "assay": f"{construct} MoCHI {trait}",
                "label_direction": "lower_is_more",
            }
    return prepared, metadata
