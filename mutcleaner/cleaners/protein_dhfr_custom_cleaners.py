"""Dataset-specific helpers for the Protein DHFR fitness cleaner."""

from __future__ import annotations

import pandas as pd

from ..core.codon import CodonTable
from ..core.pipeline import pipeline_step

__all__ = ["DHFR_PROTEIN", "STOP_CODONS", "WT_TRIPLE", "WT_WINDOW", "keep_saturation_window", "translate_saturation_window"]

DHFR_PROTEIN = "MISLIAALAVDRVIGMENAMPWNLPADLAWFKRNTLNKPVIMGRHTWESIGRPLPGRKNIILSSQPGTDDRVTWVKSVDEAIAACGDVPEIMVIGGGRVYEQFLPKAQKLYLTHIDAEVEGDTHFPDYEPDDWESVFSEFHDADAQNSHSYCFEILERR"
WT_WINDOW = "GCCGATCTC"
STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})
WT_TRIPLE = "ADL"


def keep_saturation_window(sv_window: pd.Series) -> pd.Series:
    """Return a boolean mask keeping non-WT, non-stop 9-nt saturation windows.

    Parameters
    ----------
    sv_window : pd.Series
        Series of 9-nucleotide saturation window sequences encoding DHFR
        residues 26 to 28.

    Returns
    -------
    pd.Series
        Boolean mask that is True for rows that are non-null, not the
        wild-type window, and contain no in-frame stop codon.
    """
    stops = sv_window.str[0:3].isin(STOP_CODONS) | sv_window.str[3:6].isin(STOP_CODONS) | sv_window.str[6:9].isin(STOP_CODONS)
    return sv_window.notna() & sv_window.ne(WT_WINDOW) & ~stops


@pipeline_step
def translate_saturation_window(table: pd.DataFrame) -> pd.DataFrame:
    """Translate the 9-nt saturation window (column ``sv_window``) to residues.

    Parameters
    ----------
    table : pd.DataFrame
        Input table containing the 9-nucleotide ``sv_window`` column.

    Returns
    -------
    pd.DataFrame
        Table with an added ``aa_triple`` column holding the translated
        amino-acid triple of the DHFR residues 26 to 28 saturation window.
        The added ``mut_info`` column records each changed codon as an
        amino-acid substitution at a zero-based full-protein position.
        Synonymous changes are retained for mutation validation.
    """
    sv_window = table["sv_window"].astype("string")
    codon_map = CodonTable.get_standard_table(seq_type="DNA").codon_map
    aa_triple = sv_window.str[:3].map(codon_map) + sv_window.str[3:6].map(codon_map) + sv_window.str[6:].map(codon_map)
    mut_info = pd.Series("", index=table.index, dtype="string")
    for index, wt_amino_acid in enumerate(WT_TRIPLE):
        start = index * 3
        codon = sv_window.str[start : start + 3]
        annotation = wt_amino_acid + str(25 + index) + aa_triple.str[index]
        mut_info += (annotation + ",").where(codon.ne(WT_WINDOW[start : start + 3]), "")
    return table.assign(aa_triple=aa_triple, mut_info=mut_info.str.rstrip(","))
