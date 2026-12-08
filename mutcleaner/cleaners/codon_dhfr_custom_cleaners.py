"""Dataset-specific helpers for the Codon DHFR fitness cleaner."""

from __future__ import annotations

import pandas as pd

__all__ = ["FOLA_CDS", "WT_WINDOW", "STOP_CODONS", "keep_saturation_window"]

FOLA_CDS = "ATGATCAGTCTGATTGCGGCGTTAGCGGTAGATCGCGTTATCGGCATGGAAAACGCCATGCCGTGGAACCTGCCTGCCGATCTCGCCTGGTTTAAACGCAACACCTTAAATAAACCCGTGATTATGGGCCGCCATACCTGGGAATCAATCGGTCGTCCGTTGCCAGGACGCAAAAATATTATCCTCAGCAGTCAACCGGGTACGGACGATCGCGTAACGTGGGTGAAGTCGGTGGATGAAGCCATCGCGGCGTGTGGTGACGTACCAGAAATCATGGTGATTGGCGGCGGTCGCGTTTATGAACAGTTCTTGCCAAAAGCGCAAAAACTGTATCTGACGCATATCGACGCAGAAGTGGAAGGCGACACCCATTTCCCGGATTACGAGCCGGATGACTGGGAATCGGTATTCAGCGAATTCCACGATGCTGATGCGCAGAACTCTCACAGCTATTGCTTTGAGATTCTGGAGCGGCGG"
WT_WINDOW = "GCCGATCTC"
STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})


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
