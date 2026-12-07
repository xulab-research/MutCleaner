"""Clean the TrpB three-site libraries from Johnston et al."""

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
    subtract_labels_by_wt,
)
from .trpb_3site_custom_cleaner import prepare_table, read_source

__all__ = [
    "TrpB3SiteCleanerConfig",
    "create_trpb_3site_cleaner",
    "clean_trpb_3site_dataset",
]


@dataclass
class TrpB3SiteCleanerConfig(BaseCleanerConfig):
    """Settings for the TrpB-3site pipeline."""

    pipeline_name: str = "TrpB-3site"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_trpb_3site_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: TrpB3SiteCleanerConfig | dict[str, Any] | str | Path | None = None,
) -> Pipeline:
    """Create a pipeline for the TrpB three-site libraries from Johnston et al.

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        Combined fitness table or path to a CSV file or per-library directory.
    config : TrpB3SiteCleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = TrpB3SiteCleanerConfig()
    elif isinstance(config, dict):
        config = TrpB3SiteCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = TrpB3SiteCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_source)

    pipeline.delayed_then(prepare_table)
    pipeline.delayed_then(
        filter_and_clean_data,
        filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")},
    )
    pipeline.delayed_then(
        subtract_labels_by_wt,
        name_column="name",
        label_columns="label",
        mutation_column="wt_marker",
        wt_identifier="WT",
        in_place=True,
        drop_wt_row=True,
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


def clean_trpb_3site_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
            "source_doi": "10.1073/pnas.2400439121",
            "source_url": "https://doi.org/10.1073/pnas.2400439121",
            "source_data_url": "https://doi.org/10.22002/h5rah-5z170",
            "source_table": "*_simplified_AA_data.csv",
            "source_column": "fitness",
            "reference_scope": "Full 397-residue Tm9D8* growth construct, including the C-terminal tag",
            "measured_property": "Organismal Fitness",
            "measurement_type": "Normalized growth fitness minus the library-specific parent value",
            "label_unit": "dimensionless",
            "label_direction": "higher_is_more",
            "assay": "Pooled-culture enrichment",
        },
    )
    return pipeline, dataset
