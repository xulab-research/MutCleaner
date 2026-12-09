"""Clean Src MoCHI free-energy weights from Beltran et al."""

from __future__ import annotations

import pandas as pd

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import read_dataset
from .src_custom_cleaner import add_src_cleaning_steps
from .src_custom_cleaner import clean_src_dataset as clean_src_mochi_dataset

__all__ = [
    "SrcMoCHICleanerConfig",
    "create_src_mochi_cleaner",
    "clean_src_mochi_dataset",
]


@dataclass
class SrcMoCHICleanerConfig(BaseCleanerConfig):
    """Settings for the Src MoCHI cleaner."""

    pipeline_name: str = "Src-SciAdv2026"
    num_workers: int = 1
    construct: str = "FL"

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()
        if self.construct not in {"FL", "KD"}:
            raise ValueError("construct must be FL or KD")


def create_src_mochi_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: SrcMoCHICleanerConfig | dict[str, Any] | str | Path | None = None,
    *,
    reference_fasta: str | Path,
) -> Pipeline:
    """Create a pipeline for Src MoCHI free-energy weights.

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        Published input table or a path to the original file.
    config : SrcMoCHICleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.
    reference_fasta : str or Path
        Path to a FASTA file containing the reference sequence.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = SrcMoCHICleanerConfig()
    elif isinstance(config, dict):
        config = SrcMoCHICleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = SrcMoCHICleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="tsv")

    label_column = "mean_kcal/mol"
    pipeline.artifacts["dataset_metadata"] = {
        "source_table": "GSE247740 MoCHI weights",
        "source_column": label_column,
        "measured_property": "Free Energy",
        "measurement_type": "MoCHI mean additive free-energy change relative to wild type",
        "label_unit": "kcal/mol",
        "assay": f"{config.construct} MoCHI",
    }
    first_position = 1 if config.construct == "FL" else 261
    add_src_cleaning_steps(
        pipeline,
        reference_fasta=reference_fasta,
        construct=config.construct,
        annotation_column="id",
        label_column=label_column,
        position_offset=267 - first_position,
        num_workers=config.num_workers,
        average_repeats=False,
    )
    return pipeline
