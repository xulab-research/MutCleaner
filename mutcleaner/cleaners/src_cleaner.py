"""Clean GEO Src fitness or MoCHI tables from Beltran et al.."""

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
    read_dataset,
    validate_mutations,
)
from .src_custom_cleaner import average_src_fitness, prepare_src_scores

__all__ = [
    "SrcCleanerConfig",
    "create_src_cleaner",
    "clean_src_dataset",
]


@dataclass
class SrcCleanerConfig(BaseCleanerConfig):
    """Settings for the Src-SciAdv2026 pipeline."""

    pipeline_name: str = "Src-SciAdv2026"
    num_workers: int = 1
    construct: str = "FL"
    score_type: str = "fitness"
    fitness_readout: str = "kinase"

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()
        if self.construct not in {"FL", "KD"}:
            raise ValueError("construct must be FL or KD")
        if self.score_type not in {"fitness", "weights"}:
            raise ValueError("score_type must be fitness or weights")
        if self.fitness_readout not in {"kinase", "abundance"}:
            raise ValueError("fitness_readout must be kinase or abundance")


def create_src_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: SrcCleanerConfig | dict[str, Any] | str | Path | None = None,
    *,
    reference_fasta: str | Path,
) -> Pipeline:
    """Create a pipeline for GEO Src fitness or MoCHI tables from Beltran et al..

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        Published input table or a path to the original file.
    config : SrcCleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.
    reference_fasta : str or Path
        Path to a FASTA file containing the reference sequence.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = SrcCleanerConfig()
    elif isinstance(config, dict):
        config = SrcCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = SrcCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="tsv")

    label_column = f"{config.construct}_{config.fitness_readout}_fitness_scaled" if config.score_type == "fitness" else "mean_kcal/mol"
    pipeline.delayed_then(
        prepare_src_scores,
        reference_fasta=reference_fasta,
        construct=config.construct,
        label_column=label_column,
        score_type=config.score_type,
    )
    pipeline.delayed_then(
        validate_mutations,
        mutation_column="mut_info",
        offset=0,
        num_workers=config.num_workers,
    )
    if config.score_type == "fitness":
        pipeline.delayed_then(average_src_fitness)
    pipeline.delayed_then(
        apply_mutations_to_sequences,
        sequence_column="wt_seq",
        mutation_column="mut_info",
        offset=0,
        num_workers=config.num_workers,
    )
    annotation_column = "mut_info"
    annotation_offset = 0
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


def clean_src_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
