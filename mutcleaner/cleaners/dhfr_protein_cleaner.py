"""Clean the DHFR fitness table at protein resolution."""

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
    convert_to_mutation_dataset_format,
    filter_and_clean_data,
    infer_mutations_from_sequences,
    read_dataset,
)
from .dhfr_protein_custom_cleaner import prepare_table

__all__ = [
    "DHFRProteinCleanerConfig",
    "create_dhfr_protein_cleaner",
    "clean_dhfr_protein_dataset",
]


@dataclass
class DHFRProteinCleanerConfig(BaseCleanerConfig):
    """Settings for the DHFR-protein pipeline."""

    pipeline_name: str = "DHFR-protein"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_dhfr_protein_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: DHFRProteinCleanerConfig | dict[str, Any] | str | Path | None = None,
) -> Pipeline:
    """Create a pipeline for the DHFR fitness table at protein resolution.

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        Published DHFR fitness table, or a path to its CSV file.
    config : DHFRProteinCleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = DHFRProteinCleanerConfig()
    elif isinstance(config, dict):
        config = DHFRProteinCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = DHFRProteinCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="csv", float_precision="round_trip")

    pipeline.delayed_then(prepare_table)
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


def clean_dhfr_protein_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
            "source_doi": "10.1126/science.adh3860",
            "source_url": "https://doi.org/10.1126/science.adh3860",
            "source_data_url": "https://doi.org/10.5281/zenodo.13837982",
            "source_table": "fitness_data_wt.csv",
            "source_column": "m",
            "reference_scope": "Full 159-aa chromosomal DHFR protein",
            "reference_accession": "UniProt P0ABQ4 (GenBank NP_414590)",
            "source_residue_range": [26, 28],
            "measured_property": "Organismal Fitness",
            "measurement_type": "Mean published log fitness relative to wild type across synonymous genotypes",
            "label_unit": "dimensionless",
            "label_direction": "higher_is_more",
            "assay": "Pooled growth selection under trimethoprim",
        },
    )
    return pipeline, dataset
