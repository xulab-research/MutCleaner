"""Dataset-specific cleaning steps."""

from __future__ import annotations

import pandas as pd

from ..core.pipeline import multiout_step, pipeline_step


@pipeline_step
def _prepare_table(table: pd.DataFrame) -> pd.DataFrame:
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
    reference = table.loc[reference_rows, "variant5"].item()
    return pd.DataFrame({"name": table["reference_id"], "wt_seq": reference, "mut_seq": table["variant5"], "label": pd.to_numeric(table["meanF_pooled"], errors="coerce"), "wt_marker": table["mutations"].where(reference_rows, "variant"), "source_mutation": table["mutations"]})


@multiout_step(main="success", failed="failed")
def _check_reported_mutations(table: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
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
