"""Dataset-specific step translating the DHFR saturation window to its amino-acid triple."""

from __future__ import annotations

import pandas as pd

from ..core.codon import CodonTable
from ..core.pipeline import pipeline_step


@pipeline_step
def translate_saturation_window(table: pd.DataFrame) -> pd.DataFrame:
    """Translate the 9-nt saturation window (column ``sv_window``) to residues.

    Returns the table with an ``aa_triple`` column holding the translated
    amino-acid triple of the DHFR residues 26-28 saturation window.
    """
    sv_window = table["sv_window"].astype("string")
    codon_map = CodonTable.get_standard_table().codon_map
    aa_triple = sv_window.str[:3].map(codon_map) + sv_window.str[3:6].map(codon_map) + sv_window.str[6:].map(codon_map)
    return table.assign(aa_triple=aa_triple)
