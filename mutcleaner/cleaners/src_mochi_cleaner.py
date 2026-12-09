"""Clean Src MoCHI free-energy weights from Beltran et al."""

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
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    read_dataset,
    remap_mutation_positions_by_name,
    validate_mutations,
)
from .src_custom_cleaner import SRC_REFERENCE_IDS, prepare_src_scores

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
    pipeline.delayed_then(
        prepare_src_scores,
        reference_fasta=reference_fasta,
        construct=config.construct,
        annotation_column="id",
    )
    pipeline.delayed_then(extract_and_rename_columns, column_mapping={"id": "mut_info", label_column: "label", "name": "name", "wt_seq": "wt_seq"})
    pipeline.delayed_then(convert_data_types, type_conversions={"label": float}, optimize_memory=False)
    pipeline.delayed_then(
        filter_and_clean_data,
        filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither"), "mut_info": lambda annotations: annotations.str.upper().ne("WT")},
        exclude_patterns={"mut_info": r"\*"},
        drop_na_columns=["mut_info"],
    )
    pipeline.delayed_then(remap_mutation_positions_by_name, position_offsets={SRC_REFERENCE_IDS[config.construct]: 267 - first_position})
    pipeline.delayed_then(
        validate_mutations,
        mutation_column="mut_info",
        offset=0,
        num_workers=config.num_workers,
    )
    pipeline.delayed_then(
        apply_mutations_to_sequences,
        sequence_column="wt_seq",
        mutation_column="mut_info",
        offset=0,
        num_workers=config.num_workers,
    )
    pipeline.delayed_then(
        convert_to_mutation_dataset_format,
        name_column="name",
        mutation_column="mut_info",
        sequence_column="wt_seq",
        mutated_sequence_column="mut_seq",
        sequence_type="protein",
        label_column="label",
        offset=0,
    )
    return pipeline


def clean_src_mochi_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
            "source_doi": "10.1126/sciadv.aea2726",
            "source_url": "https://doi.org/10.1126/sciadv.aea2726",
            "source_data_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247740",
        },
    )
    dataset.metadata.update(pipeline.artifacts.get("dataset_metadata", {}))
    dataset.metadata.update(pipeline.artifacts.get("prepare_src_scores.trait_metadata", {}))
    return pipeline, dataset
