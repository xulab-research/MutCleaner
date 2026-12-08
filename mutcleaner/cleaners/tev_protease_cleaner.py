"""Clean the FLIGHTED TEV protease fitness table."""

from __future__ import annotations

import pandas as pd

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .. import __version__
from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from ..core.sequence import ProteinSequence, load_sequences_from_fasta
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
)

__all__ = [
    "TEVProteaseCleanerConfig",
    "create_tev_protease_cleaner",
    "clean_tev_protease_dataset",
]


@dataclass
class TEVProteaseCleanerConfig(BaseCleanerConfig):
    """Settings for the TEV-protease pipeline."""

    pipeline_name: str = "TEV-protease"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_tev_protease_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: TEVProteaseCleanerConfig | dict[str, Any] | str | Path | None = None,
    *,
    reference_fasta: str | Path,
) -> Pipeline:
    """Create a pipeline for the FLIGHTED TEV protease fitness table.

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        FLIGHTED TEV protease fitness table, or a path to its CSV file.
    config : TEVProteaseCleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.
    reference_fasta : str or Path
        Path to a FASTA file containing the reference sequence.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = TEVProteaseCleanerConfig()
    elif isinstance(config, dict):
        config = TEVProteaseCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = TEVProteaseCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="csv", float_precision="round_trip")

    (reference,) = load_sequences_from_fasta(reference_fasta, ProteinSequence).values()
    pipeline.delayed_then(extract_and_rename_columns, column_mapping={"Complete Sequence": "mut_seq", "Fitness Mean": "label"})
    pipeline.delayed_then(convert_data_types, type_conversions={"label": float}, optimize_memory=False)
    pipeline.delayed_then(add_columns, columns_to_add={"name": "TEV_wt_sequence", "wt_seq": str(reference)})
    pipeline.delayed_then(
        filter_and_clean_data,
        filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")},
    )
    pipeline.delayed_then(
        subtract_labels_by_wt,
        name_column="name",
        label_columns="label",
        mutation_column="mut_seq",
        wt_identifier=str(reference),
        suffix="_minus_wt",
        in_place=True,
        drop_wt_row=True,
        keep_without_wt=False,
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


def clean_tev_protease_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
            "source_doi": "10.1101/2024.03.26.586797",
            "source_url": "https://doi.org/10.1101/2024.03.26.586797",
            "source_data_url": "https://doi.org/10.5281/zenodo.10779337",
            "source_table": "flighted_fitnesses.csv",
            "source_column": "Fitness Mean",
            "measured_property": "Activity",
            "measurement_type": "Inferred fitness mean minus the measured wild-type value",
            "label_unit": "arbitrary units",
            "label_direction": "higher_is_more",
            "assay": "DHARMA protease activity assay",
        },
    )
    return pipeline, dataset
