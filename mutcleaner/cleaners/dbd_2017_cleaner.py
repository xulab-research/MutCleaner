"""Clean the DBD-2017 prepared AncSR1+11P fluorescence table."""

from __future__ import annotations

import pandas as pd

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .. import __version__
from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    add_columns,
    convert_data_types,
    extract_and_rename_columns,
    convert_to_mutation_dataset_format,
    filter_and_clean_data,
    infer_mutations_from_sequences,
    read_dataset,
    subtract_labels_by_wt,
    validate_mutations,
)
from .dbd_2017_custom_cleaner import ANCSR1_11P_DBD, check_reported_mutations, expand_recognition_window

__all__ = [
    "DBD2017CleanerConfig",
    "create_dbd_2017_cleaner",
    "clean_dbd_2017_dataset",
]


@dataclass
class DBD2017CleanerConfig(BaseCleanerConfig):
    """Settings for the DBD-2017 pipeline."""

    pipeline_name: str = "DBD-2017"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_dbd_2017_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: DBD2017CleanerConfig | dict[str, Any] | str | Path | None = None,
) -> Pipeline:
    """Create a pipeline for the DBD-2017 prepared AncSR1+11P fluorescence table.

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        Prepared ERE or SRE fluorescence table, or a path to its CSV file.
    config : DBD2017CleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = DBD2017CleanerConfig()
    elif isinstance(config, dict):
        config = DBD2017CleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = DBD2017CleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.artifacts["dataset_metadata"] = {"source_table": Path(dataset_or_path).name}
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="csv", float_precision="round_trip")

    pipeline.delayed_then(extract_and_rename_columns, column_mapping={"reference_id": "name", "variant5": "variant5", "meanF_pooled": "label", "mutations": "source_mutation"})
    pipeline.delayed_then(convert_data_types, type_conversions={"label": float}, optimize_memory=False)
    pipeline.delayed_then(add_columns, columns_to_add={"wt_seq": ANCSR1_11P_DBD})
    pipeline.delayed_then(expand_recognition_window)
    pipeline.delayed_then(
        filter_and_clean_data,
        filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")},
        drop_na_columns=["mut_seq"],
    )
    pipeline.delayed_then(
        subtract_labels_by_wt,
        name_column="name",
        label_columns="label",
        mutation_column="source_mutation",
        wt_identifier="WT",
        suffix="_minus_wt",
        in_place=True,
        drop_wt_row=True,
        keep_without_wt=False,
    )
    pipeline.delayed_then(
        validate_mutations,
        mutation_column="source_mutation",
        offset=1,
        num_workers=config.num_workers,
    )
    pipeline.delayed_then(
        infer_mutations_from_sequences,
        sequence_type="protein",
        num_workers=config.num_workers,
    )
    pipeline.delayed_then(check_reported_mutations)
    pipeline.delayed_then(
        convert_to_mutation_dataset_format,
        name_column="name",
        mutation_column="inferred_mutations",
        sequence_column="wt_seq",
        mutated_sequence_column="mut_seq",
        sequence_type="protein",
        label_column="label",
        offset=0,
    )
    return pipeline


def clean_dbd_2017_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the cleaning steps and return the standardized dataset.

    Parameters
    ----------
    pipeline : Pipeline
        Pipeline constructed by the matching create function.

    Returns
    -------
    tuple[Pipeline, MutationDataset]
        Executed pipeline and standardized mutation dataset.
    """
    pipeline.execute()
    mutations, references = pipeline.data
    dataset = MutationDataset.from_dataframe(mutations, references, name=pipeline.name)
    dataset.metadata.update(
        {
            "mutcleaner_version": __version__,
            "source_doi": "10.1038/nature23902",
            "source_url": "https://doi.org/10.1038/nature23902",
            "source_data_url": "https://github.com/JoeThorntonLab/nature-2017_RH-scanning",
            "source_table": "Prepared shared AncSR1+11P ERE or SRE table",
            "source_column": "meanF_pooled",
            "reference_scope": "Full 82-residue AncSR1+11P DNA-binding domain",
            "reference_accession": "AJC02122.1",
            "reference_background_source": "https://doi.org/10.1016/j.cell.2014.09.003",
            "measured_property": "Reporter Activity",
            "measurement_type": "Pooled log fluorescence minus the measured wild-type value",
            "label_unit": "dimensionless",
            "label_direction": "higher_is_more",
            "assay": "AncSR1+11P yeast fluorescent reporter assay",
        },
    )
    dataset.metadata.update(pipeline.artifacts.get("dataset_metadata", {}))
    return pipeline, dataset
