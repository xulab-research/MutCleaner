"""Clean the DBD-2017 prepared AncSR1+11P fluorescence table."""

from __future__ import annotations

import pandas as pd

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline, multiout_step, pipeline_step
from .base_config import BaseCleanerConfig
from .basic_cleaners import convert_to_mutation_dataset_format, filter_and_clean_data, infer_mutations_from_sequences, read_dataset, subtract_labels_by_wt, validate_mutations

__all__ = ["DBD2017CleanerConfig", "create_dbd_2017_cleaner", "clean_dbd_2017_dataset"]


@dataclass
class DBD2017CleanerConfig(BaseCleanerConfig):
    """Settings for the DBD-2017 pipeline."""

    pipeline_name: str = "DBD-2017"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


@pipeline_step
def _prepare_table(table: pd.DataFrame) -> pd.DataFrame:
    """Map source rows to the reference, sequence and label columns."""
    reference_rows = table["mutations"].eq("WT")
    reference = table.loc[reference_rows, "variant5"].item()
    return pd.DataFrame({"name": table["reference_id"], "wt_seq": reference, "mut_seq": table["variant5"], "label": pd.to_numeric(table["meanF_pooled"], errors="coerce"), "wt_marker": table["mutations"].where(reference_rows, "variant"), "source_mutation": table["mutations"]})


@multiout_step(main="success", failed="failed")
def _check_reported_mutations(table: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Keep rows whose reported substitutions agree with the supplied sequence."""
    matches = table["source_mutation"].eq(table["inferred_mutations"])
    failures = table.loc[~matches].assign(error_message="Reported substitutions do not match variant5")
    return table.loc[matches], failures


def create_dbd_2017_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: DBD2017CleanerConfig | dict[str, Any] | str | Path | None = None,
) -> Pipeline:
    """Create a pipeline for the DBD-2017 prepared AncSR1+11P fluorescence table."""
    if config is None:
        config = DBD2017CleanerConfig()
    elif isinstance(config, dict):
        config = DBD2017CleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = DBD2017CleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="csv", float_precision="round_trip")

    pipeline.delayed_then(_prepare_table)
    pipeline.delayed_then(filter_and_clean_data, filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")})
    pipeline.delayed_then(subtract_labels_by_wt, name_column="name", label_columns="label", mutation_column="wt_marker", wt_identifier="WT", in_place=True, drop_wt_row=True)
    pipeline.delayed_then(validate_mutations, mutation_column="source_mutation", offset=25, num_workers=config.num_workers)
    pipeline.delayed_then(infer_mutations_from_sequences, sequence_type="protein", num_workers=config.num_workers)
    pipeline.delayed_then(_check_reported_mutations)
    pipeline.delayed_then(convert_to_mutation_dataset_format, name_column="name", mutation_column="inferred_mutations", sequence_column="wt_seq", mutated_sequence_column="mut_seq", sequence_type="protein", label_column="label", offset=0)
    return pipeline


def clean_dbd_2017_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the cleaning steps and return the standardized dataset."""
    pipeline.execute()
    mutations, references = pipeline.data
    return pipeline, MutationDataset.from_dataframe(mutations, references, name=pipeline.name)
