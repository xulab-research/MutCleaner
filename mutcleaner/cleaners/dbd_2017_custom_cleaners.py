"""Dataset-specific helpers for the DBD-2017 steroid receptor cleaner."""

from __future__ import annotations

import pandas as pd

from ..core.pipeline import pipeline_step

__all__ = ["DBD_POSITIONS", "DBD_WT_COMBINATION", "expand_dbd_variants"]

DBD_POSITIONS = (24, 25, 27, 28)
DBD_WT_COMBINATION = "EGKA"


@pipeline_step
def expand_dbd_variants(table: pd.DataFrame, reference_sequence: str, variant_column: str) -> pd.DataFrame:
    """Expand four-site recognition-helix combinations into full 82-aa DBD sequences.

    Parameters
    ----------
    table : pd.DataFrame
        Filtered variant table containing four-character recognition-helix
        combinations at 1-based DBD positions 25, 26, 28, and 29.
    reference_sequence : str
        Full 82-residue reference DNA-binding domain sequence (AncSR1 or
        AncSR1+11P).
    variant_column : str
        Column containing four-character amino acid combinations.

    Returns
    -------
    pd.DataFrame
        Input table with an added ``mut_seq`` column holding the reconstructed
        82-residue mutant sequences.

    Raises
    ------
    ValueError
        If ``reference_sequence`` does not match the expected wild-type
        residues at the four recognition-helix sites, or if any value in
        ``variant_column`` does not have length 4.
    """
    if len(reference_sequence) <= DBD_POSITIONS[-1]:
        raise ValueError(f"DBD-2017 reference sequence is too short ({len(reference_sequence)} aa) for mutated positions {DBD_POSITIONS}")
    wt_combination = "".join(reference_sequence[position] for position in DBD_POSITIONS)
    if wt_combination != DBD_WT_COMBINATION:
        raise ValueError(f"DBD-2017 reference sequence has '{wt_combination}' at 0-based positions {DBD_POSITIONS}, expected '{DBD_WT_COMBINATION}'")

    variants = table[variant_column].astype("string").str.strip().str.upper()
    if not variants.str.len().eq(len(DBD_POSITIONS)).fillna(False).all():
        raise ValueError(f"Unexpected length in '{variant_column}'; expected 4-character recognition-helix variants")

    sequences = variants.str[0].radd(reference_sequence[: DBD_POSITIONS[0]])
    for index, (left, right) in enumerate(zip(DBD_POSITIONS, DBD_POSITIONS[1:]), start=1):
        sequences = sequences + reference_sequence[left + 1 : right] + variants.str[index]
    sequences = sequences + reference_sequence[DBD_POSITIONS[-1] + 1 :]
    return table.assign(mut_seq=sequences)
