"""Dataset-specific steps for the AncSR1+11P DNA-binding domain.

The reference adds McKeown et al. (2014), Figure S4A substitutions
W22L, V39H, V42L, K74L, G76A, Q77R, R78K, K79S, E80K, R81K, and R82L
to the AncSR1 domain in GenBank AJC02122.1.
"""

from __future__ import annotations

import pandas as pd

from ..core.pipeline import multiout_step, pipeline_step

ANCSR1_11P_DBD = "SKPKRLCQVCGDHASGFHYGVLSCEGCKAFFKRSIQGHHDYLCPATNNCTIDKHRRKSCQACRLRKCLEVGMTLGARKSKKL"
RECOGNITION_WINDOW = slice(24, 29)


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
    reference_rows = table["mutations"].eq("WT")
    reference_window = table.loc[reference_rows, "variant5"].item()
    if reference_window != ANCSR1_11P_DBD[RECOGNITION_WINDOW]:
        raise ValueError("Wild-type variant5 does not match AncSR1+11P residues 25-29")

    variants = table["variant5"].astype("string")
    valid_windows = variants.where(variants.str.fullmatch("[A-Z]{2}C[A-Z]{2}", na=False))
    sequences = ANCSR1_11P_DBD[:RECOGNITION_WINDOW.start] + valid_windows + ANCSR1_11P_DBD[RECOGNITION_WINDOW.stop:]
    return pd.DataFrame(
        {
            "name": table["reference_id"],
            "wt_seq": ANCSR1_11P_DBD,
            "mut_seq": sequences,
            "label": pd.to_numeric(table["meanF_pooled"], errors="coerce"),
            "wt_marker": table["mutations"].where(reference_rows, "variant"),
            "source_mutation": table["mutations"],
        },
    )


@multiout_step(main="success", failed="failed")
def check_reported_mutations(table: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Keep rows whose reported substitutions agree with the supplied sequence.

    Parameters
    ----------
    table : pd.DataFrame
        Source rows to standardize.

    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame]
        Matching rows and rejected rows, respectively.
    """
    matches = table["source_mutation"].eq(table["inferred_mutations"])
    failures = table.loc[~matches].assign(error_message="Reported substitutions do not match variant5")
    return table.loc[matches], failures
