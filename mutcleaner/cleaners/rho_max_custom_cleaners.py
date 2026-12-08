"""Custom cleaning steps for the RhoMax dataset."""

from __future__ import annotations

import pandas as pd

from ..core.pipeline import pipeline_step

__all__ = ["standardlized_rho_max_dataset"]


@pipeline_step
def standardlized_rho_max_dataset(dataset: pd.DataFrame, name_column: str, mutation_column: str, mut_sequence_column: str, wt_sequence_column: str) -> pd.DataFrame:
    """Standardize RhoMax wildtype names, trimmed sequences, and reference sequences.

    Parameters
    ----------
    dataset : pandas.DataFrame
        Input DataFrame containing renamed RhoMax columns.
    name_column : str
        Column name storing wildtype protein identifiers.
    mutation_column : str
        Column name storing variant names or mutation annotations.
    mut_sequence_column : str
        Column name storing variant amino acid sequences.
    wt_sequence_column : str
        Column name to create for matched wild-type reference sequences.

    Returns
    -------
    pandas.DataFrame
        Standardized table with matched wild-type sequences in
        ``wt_sequence_column`` and entries lacking a reference sequence removed.
    """
    df = dataset.copy()

    # Standardize inconsistent wildtype names
    df.loc[df[name_column] == "GPB BR", name_column] = "GRB BR"
    df.loc[df[name_column] == "HvSR", name_column] = "HvSRI"

    # PoXeR has one row named like wild-type whose residue 179 is T (P179T)
    poxer_p179t = df[mutation_column].eq("PoXeR") & df[mut_sequence_column].str[178].eq("T")
    df.loc[poxer_p179t, mutation_column] = "PoXeR P179T"

    # Mark rows whose variant name matches the wildtype name as WT
    is_wt = df[mutation_column].eq(df[name_column])
    df.loc[is_wt, mutation_column] = "WT"

    # Trim the 61-aa N-terminal extension from 341-aa GlNaR sequences to match the 280-aa reference
    glnar_341 = df[name_column].eq("GlNaR") & df[mut_sequence_column].str.len().eq(341)
    df.loc[glnar_341, mut_sequence_column] = df.loc[glnar_341, mut_sequence_column].str[61:]

    # Match wild-type sequences by protein name
    df[wt_sequence_column] = df[mut_sequence_column].where(is_wt).groupby(df[name_column]).transform("first")

    # Reconstruct IndiR2 wild-type sequence from IndiR2 S60P when no WT row is present
    indir2_missing_wt = df[name_column].eq("IndiR2") & df[wt_sequence_column].isna()
    if indir2_missing_wt.any():
        s60p = df.loc[df[name_column].eq("IndiR2") & df[mutation_column].eq("IndiR2 S60P"), mut_sequence_column].iat[0]
        df.loc[indir2_missing_wt, wt_sequence_column] = s60p[:59] + "S" + s60p[60:]

    # Drop records without a wild-type reference sequence
    df = df[df[wt_sequence_column].notna()]

    # Trim the 13-aa N-terminal propeptide from 262-aa BR sequences to match the 249-aa reference
    br_262 = df[name_column].eq("BR") & df[mut_sequence_column].str.len().eq(262)
    df.loc[br_262, mut_sequence_column] = df.loc[br_262, mut_sequence_column].str[13:]

    return df.reset_index(drop=True)
