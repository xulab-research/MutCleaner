"""Clean the CLADE PhoQ fitness workbook."""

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
)
from .phoq_custom_cleaner import prepare_phoq_variants

__all__ = [
    "PhoQCleanerConfig",
    "create_phoq_cleaner",
    "clean_phoq_dataset",
]


@dataclass
class PhoQCleanerConfig(BaseCleanerConfig):
    """Settings for the PhoQ pipeline."""

    pipeline_name: str = "PhoQ"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_phoq_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: PhoQCleanerConfig | dict[str, Any] | str | Path | None = None,
    *,
    reference_fasta: str | Path,
) -> Pipeline:
    """Create a pipeline for the CLADE PhoQ fitness workbook.

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        CLADE PhoQ fitness table, or a path to its Excel workbook.
    config : PhoQCleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.
    reference_fasta : str or Path
        Path to a FASTA file containing the reference sequence.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = PhoQCleanerConfig()
    elif isinstance(config, dict):
        config = PhoQCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = PhoQCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="xlsx")

    pipeline.delayed_then(extract_and_rename_columns, column_mapping={"Variants": "variant", "Fitness": "label"})
    pipeline.delayed_then(convert_data_types, type_conversions={"label": float}, optimize_memory=False)
    pipeline.delayed_then(add_columns, columns_to_add={"name": "PhoQ"})
    pipeline.delayed_then(prepare_phoq_variants, reference_fasta=reference_fasta)
    pipeline.delayed_then(
        filter_and_clean_data,
        filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")},
    )
    pipeline.delayed_then(
        infer_mutations_from_sequences,
        sequence_type="protein",
        num_workers=config.num_workers,
    )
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


def clean_phoq_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
            "source_doi": "10.1038/s43588-021-00168-y",
            "source_url": "https://doi.org/10.1038/s43588-021-00168-y",
            "source_data_url": "https://github.com/WeilabMSU/CLADE/blob/main/Input/PhoQ.xlsx",
            "source_table": "PhoQ.xlsx",
            "source_column": "Fitness",
            "measured_property": "Reporter Activity",
            "measurement_type": "Published enrichment fitness divided by the measured wild-type value",
            "label_unit": "dimensionless",
            "label_direction": "higher_is_more",
            "assay": "FACS enrichment in the wild-type activity gate",
        },
    )
    return pipeline, dataset
