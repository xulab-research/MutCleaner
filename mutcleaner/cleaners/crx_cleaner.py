"""Clean Supplemental Table S3 from Shepherdson et al.."""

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
    apply_mutations_to_sequences,
    convert_to_mutation_dataset_format,
    read_dataset,
)
from .crx_custom_cleaner import prepare_crx_activity

__all__ = [
    "CRXCleanerConfig",
    "create_crx_cleaner",
    "clean_crx_dataset",
]


@dataclass
class CRXCleanerConfig(BaseCleanerConfig):
    """Settings for the CRX-GenomeResearch2024 pipeline."""

    pipeline_name: str = "CRX-GenomeResearch2024"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_crx_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: CRXCleanerConfig | dict[str, Any] | str | Path | None = None,
    *,
    reference_fasta: str | Path,
) -> Pipeline:
    """Create a pipeline for Supplemental Table S3 from Shepherdson et al..

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        Published input table or a path to the original file.
    config : CRXCleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.
    reference_fasta : str or Path
        Path to a FASTA file containing the reference sequence.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = CRXCleanerConfig()
    elif isinstance(config, dict):
        config = CRXCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = CRXCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="xlsx", sheet_name=0, header=1)

    pipeline.delayed_then(prepare_crx_activity, reference_fasta=reference_fasta)
    pipeline.delayed_then(
        apply_mutations_to_sequences,
        sequence_column="wt_seq",
        mutation_column="mut_info",
        offset=1,
        num_workers=config.num_workers,
    )
    annotation_column = "mut_info"
    annotation_offset = 1
    pipeline.delayed_then(
        convert_to_mutation_dataset_format,
        name_column="name",
        mutation_column=annotation_column,
        sequence_column="wt_seq",
        mutated_sequence_column="mut_seq",
        sequence_type="protein",
        label_column="label",
        offset=annotation_offset,
    )
    return pipeline


def clean_crx_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
    dataset = MutationDataset.from_dataframe(mutations, reference_sequences=references, name=pipeline.name)
    dataset.metadata.update(
        {
            "mutcleaner_version": __version__,
            "source_doi": "10.1101/gr.279415.124",
            "source_url": "https://doi.org/10.1101/gr.279415.124",
            "source_data_url": "https://doi.org/10.1101/gr.279415.124",
            "source_table": "Supplemental Table S3",
            "source_column": "normalized_activity_score_mean",
            "measured_property": "Transcriptional Activity",
            "measurement_type": "Mean activity score normalized to wild type",
            "label_unit": "dimensionless",
            "label_direction": "higher_is_more",
            "assay": "Reporter-based mutational scanning",
        },
    )
    return pipeline, dataset
