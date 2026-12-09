"""Clean Src scaled growth and abundance scores from Beltran et al."""

from __future__ import annotations

import pandas as pd

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import read_dataset
from .src_custom_cleaner import add_src_cleaning_steps
from .src_custom_cleaner import clean_src_dataset as clean_src_fitness_dataset

__all__ = [
    "SrcFitnessCleanerConfig",
    "create_src_fitness_cleaner",
    "clean_src_fitness_dataset",
]


@dataclass
class SrcFitnessCleanerConfig(BaseCleanerConfig):
    """Settings for the Src fitness cleaner."""

    pipeline_name: str = "Src-SciAdv2026"
    num_workers: int = 1
    construct: str = "FL"
    fitness_readout: str = "kinase"

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()
        if self.construct not in {"FL", "KD"}:
            raise ValueError("construct must be FL or KD")
        if self.fitness_readout not in {"kinase", "abundance"}:
            raise ValueError("fitness_readout must be kinase or abundance")


def create_src_fitness_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: SrcFitnessCleanerConfig | dict[str, Any] | str | Path | None = None,
    *,
    reference_fasta: str | Path,
) -> Pipeline:
    """Create a pipeline for Src scaled growth and abundance scores.

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        Published input table or a path to the original file.
    config : SrcFitnessCleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.
    reference_fasta : str or Path
        Path to a FASTA file containing the reference sequence.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = SrcFitnessCleanerConfig()
    elif isinstance(config, dict):
        config = SrcFitnessCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = SrcFitnessCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="tsv")

    label_column = f"{config.construct}_{config.fitness_readout}_fitness_scaled"
    kinase = config.fitness_readout == "kinase"
    pipeline.artifacts["dataset_metadata"] = {
        "source_table": "GSE247740_Fitness_scores.txt.gz",
        "source_column": label_column,
        "measured_property": "Activity" if kinase else "Expression",
        "measurement_type": "Published block-scaled DiMSum fitness, averaged for repeated variants",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_less" if kinase else "higher_is_more",
        "assay": f"{config.construct} " + ("kinase toxicity" if kinase else "protein abundance"),
    }
    first_position = 1 if config.construct == "FL" else 261
    add_src_cleaning_steps(
        pipeline,
        reference_fasta=reference_fasta,
        construct=config.construct,
        annotation_column="variant_name",
        label_column=label_column,
        position_offset=-first_position,
        num_workers=config.num_workers,
        average_repeats=True,
    )
    return pipeline
