"""Dataset-specific steps placing the DHFR saturation window at nucleotides 76-84 of the full-length chromosomal folA coding sequence (identical to UniProt P0ABQ4)."""

from __future__ import annotations

import pandas as pd

from ..core.codon import CodonTable
from ..core.pipeline import pipeline_step

_REFERENCE = "GCCGATCTC"
FOLA_CDS = "ATGATCAGTCTGATTGCGGCGTTAGCGGTAGATCGCGTTATCGGCATGGAAAACGCCATGCCGTGGAACCTGCCTGCCGATCTCGCCTGGTTTAAACGCAACACCTTAAATAAACCCGTGATTATGGGCCGCCATACCTGGGAATCAATCGGTCGTCCGTTGCCAGGACGCAAAAATATTATCCTCAGCAGTCAACCGGGTACGGACGATCGCGTAACGTGGGTGAAGTCGGTGGATGAAGCCATCGCGGCGTGTGGTGACGTACCAGAAATCATGGTGATTGGCGGCGGTCGCGTTTATGAACAGTTCTTGCCAAAAGCGCAAAAACTGTATCTGACGCATATCGACGCAGAAGTGGAAGGCGACACCCATTTCCCGGATTACGAGCCGGATGACTGGGAATCGGTATTCAGCGAATTCCACGATGCTGATGCGCAGAACTCTCACAGCTATTGCTTTGAGATTCTGGAGCGGCGG"
SATURATION_WINDOW = slice(75, 84)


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
    sequences = table["SV"].astype("string")
    if not sequences.str.fullmatch("[ACGT]{9}", na=False).all():
        raise ValueError("DHFR SV must contain nine DNA bases")
    codon_map = CodonTable.get_standard_table().codon_map
    amino_acids = sequences.str[:3].map(codon_map) + sequences.str[3:6].map(codon_map) + sequences.str[6:].map(codon_map)
    valid = ~amino_acids.str.contains("*", regex=False)
    labels = pd.to_numeric(table["m"], errors="coerce")
    valid &= sequences.ne(_REFERENCE)
    sequences = FOLA_CDS[: SATURATION_WINDOW.start] + sequences + FOLA_CDS[SATURATION_WINDOW.stop:]
    return pd.DataFrame({"name": "folA", "wt_seq": FOLA_CDS, "mut_seq": sequences.loc[valid], "label": labels.loc[valid]})
