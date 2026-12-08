"""Dataset-specific helpers for the PhoQ fitness cleaner."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from ..core.pipeline import pipeline_step
from ..core.sequence import ProteinSequence, load_sequences_from_fasta

__all__ = ["PHOQ_POSITIONS", "PHOQ_WT_COMBINATION", "prepare_phoq_variants"]

PHOQ_POSITIONS = (283, 284, 287, 288)
PHOQ_WT_COMBINATION = "AVST"


@pipeline_step
def prepare_phoq_variants(table: pd.DataFrame, reference_fasta: str | Path) -> pd.DataFrame:
    """Expand the four mutated PhoQ positions and normalize fitness by wild type.

    Parameters
    ----------
    table : pd.DataFrame
        Input table containing ``variant`` (4-residue combination at PhoQ
        positions 284, 285, 288, and 289) and numeric ``label`` columns.
    reference_fasta : str or Path
        Path to a FASTA file containing the full-length PhoQ reference sequence
        (UniProt ``P23837``).

    Returns
    -------
    pd.DataFrame
        Non-wild-type rows with ``wt_seq``, ``mut_seq``, and wild-type-divided
        ``label`` columns ready for mutation inference.

    Raises
    ------
    ValueError
        If ``reference_fasta`` does not contain a single matching PhoQ sequence,
        if any variant string does not have length 4, or if the wild-type row
        is missing, duplicated, or lacks a positive finite fitness value.
    """
    reference_sequences = tuple(str(sequence) for sequence in load_sequences_from_fasta(reference_fasta, ProteinSequence, alphabet=None, header_func=None, allow_duplicates=False).values())
    if len(reference_sequences) != 1:
        raise ValueError(f"PhoQ reference_fasta must contain exactly one sequence, got {len(reference_sequences)}")
    reference = reference_sequences[0]
    if len(reference) <= PHOQ_POSITIONS[-1]:
        raise ValueError(f"PhoQ reference sequence is too short ({len(reference)} aa) for mutated positions {PHOQ_POSITIONS}")
    wt_combination = "".join(reference[position] for position in PHOQ_POSITIONS)
    if wt_combination != PHOQ_WT_COMBINATION:
        raise ValueError(f"PhoQ reference sequence has '{wt_combination}' at 0-based positions {PHOQ_POSITIONS}, expected '{PHOQ_WT_COMBINATION}'")

    variants = table["variant"].astype("string")
    if not variants.str.len().eq(len(PHOQ_POSITIONS)).fillna(False).all():
        raise ValueError("Unexpected length in Variants")

    sequences = variants.str[0].radd(reference[: PHOQ_POSITIONS[0]])
    for index, (left, right) in enumerate(zip(PHOQ_POSITIONS, PHOQ_POSITIONS[1:]), start=1):
        sequences = sequences + reference[left + 1 : right] + variants.str[index]
    sequences = sequences + reference[PHOQ_POSITIONS[-1] + 1 :]

    fitness = table["label"]
    reference_rows = sequences.eq(reference)
    wt_count = reference_rows.sum()
    if wt_count != 1:
        raise ValueError(f"PhoQ table must contain exactly one wild-type ('{PHOQ_WT_COMBINATION}') row, found {wt_count}")
    baseline = fitness.loc[reference_rows].item()
    if not 0 < baseline < float("inf"):
        raise ValueError("PhoQ requires a positive finite wild-type fitness")
    return table.loc[~reference_rows].assign(wt_seq=reference, mut_seq=sequences.loc[~reference_rows], label=fitness.loc[~reference_rows] / baseline)
