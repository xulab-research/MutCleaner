"""Clean Table S4 fitness or Table S5 free-energy data from Weng et al.."""

from __future__ import annotations

import pandas as pd

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    apply_mutations_to_sequences,
    convert_to_mutation_dataset_format,
    infer_mutations_from_sequences,
    read_dataset,
)
from .kras_custom_cleaner import prepare_kras_ddg, prepare_kras_fitness

__all__ = [
    "KRASCleanerConfig",
    "create_kras_cleaner",
    "clean_kras_dataset",
]


@dataclass
class KRASCleanerConfig(BaseCleanerConfig):
    """Settings for the KRAS-Nature2023 pipeline."""

    pipeline_name: str = "KRAS-Nature2023"
    num_workers: int = 1
    score_type: str = "fitness"
    assay: str | None = None

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()
        if self.score_type not in {"fitness", "ddg"}:
            raise ValueError("score_type must be fitness or ddg")


def create_kras_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: KRASCleanerConfig | dict[str, Any] | str | Path | None = None,
    *,
    reference_fasta: str | Path,
    k27_directory: str | Path | None = None,
) -> Pipeline:
    """Create a pipeline for Table S4 fitness or Table S5 free-energy data from Weng et al..

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        Published input table or a path to the original file.
    config : KRASCleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.
    reference_fasta : str or Path
        Path to a FASTA file containing the reference sequence.
    k27_directory : str or Path, optional
        Directory containing the three MAVEdb K27 block exports. Required for K27.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = KRASCleanerConfig()
    elif isinstance(config, dict):
        config = KRASCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = KRASCleanerConfig.from_json(config)

    assay = config.assay or ("BindingPCA RAF1RBD" if config.score_type == "fitness" else "folding")
    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        sheet = "TableS4" if config.score_type == "fitness" else "TableS5"
        pipeline.delayed_then(read_dataset, file_format="xlsx", sheet_name=sheet)

    if config.score_type == "fitness":
        if assay == "BindingPCA DARPin K27" and k27_directory is None:
            raise ValueError("Fitness cleaning requires all three MAVEdb K27 block files")
        pipeline.delayed_then(prepare_kras_fitness, reference_fasta=reference_fasta, assay=assay, k27_directory=k27_directory)
        pipeline.delayed_then(infer_mutations_from_sequences, sequence_type="protein", num_workers=config.num_workers)
        annotation_column = "inferred_mutations"
        annotation_offset = 0
    else:
        pipeline.delayed_then(prepare_kras_ddg, reference_fasta=reference_fasta, assay=assay)
        pipeline.delayed_then(
            apply_mutations_to_sequences,
            sequence_column="wt_seq",
            mutation_column="mut_info",
            offset=2,
            num_workers=config.num_workers,
        )
        annotation_column = "mut_info"
        annotation_offset = 2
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


def clean_kras_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
    return pipeline, MutationDataset.from_dataframe(mutations, reference_sequences=references, name=pipeline.name)
