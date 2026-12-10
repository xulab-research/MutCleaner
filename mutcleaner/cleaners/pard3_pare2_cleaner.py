"""Clean the ParD3-ParE2 three-site GEO fitness measurements from Lite et al."""

from __future__ import annotations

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
    subtract_labels_by_wt
)
from .pard3_pare2_custom_cleaners import prepare_table

__all__ = ["ParD3ParE2CleanerConfig", "create_pard3_pare2_cleaner", "clean_pard3_pare2_dataset"]


@dataclass
class ParD3ParE2CleanerConfig(BaseCleanerConfig):
    """Settings for the ParD3-ParE2 pipeline."""

    # Pipeline name
    pipeline_name: str = "ParD3-ParE2 Pipeline"

    # Worker count for mutation inference
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_pard3_pare2_cleaner(data_path: str | Path, config: ParD3ParE2CleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Create a pipeline for the ParD3 three-site ParE2 fitness measurements from Lite et al.

    Parameters
    ----------
    data_path : str or Path
        Path to the published GEO fitness CSV or CSV.GZ file.
    config : ParD3ParE2CleanerConfig or dict or str or Path or None
        Configuration instance, overrides, path to a JSON configuration, or
        ``None`` for default settings.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if not isinstance(data_path, (str, Path)):
        raise TypeError("data_path must be a str or Path")

    if config is None:
        config = ParD3ParE2CleanerConfig()
    elif isinstance(config, dict):
        config = ParD3ParE2CleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = ParD3ParE2CleanerConfig.from_json(config)
    elif not isinstance(config, ParD3ParE2CleanerConfig):
        raise TypeError("config must be a ParD3ParE2CleanerConfig, dict, JSON path or None")

    pipeline = create_pipeline(data_path, config.pipeline_name)
    pipeline = (
        pipeline.delayed_then(
            read_dataset,
            file_format="csv",
            float_precision="round_trip"
        )
        .delayed_then(
            prepare_table
        )
        .delayed_then(
            filter_and_clean_data,
            filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")},
            exclude_patterns=None,
            drop_na_columns=None
        )
        .delayed_then(
            subtract_labels_by_wt,
            name_column="name",
            label_columns="label",
            mutation_column="wt_marker",
            wt_identifier="WT",
            suffix="_minus_wt",
            in_place=True,
            drop_wt_row=True,
            keep_without_wt=False
        )
        .delayed_then(
            infer_mutations_from_sequences,
            wt_sequence_column="wt_seq",
            mut_sequence_column="mut_seq",
            mutation_sep=",",
            sequence_type="protein",
            num_workers=config.num_workers,
            alphabet=None,
            include_ambiguous=False,
            include_sec_pyl=False
        )
        .delayed_then(
            convert_to_mutation_dataset_format,
            name_column="name",
            mutation_column="inferred_mutations",
            sequence_column="wt_seq",
            mutated_sequence_column="mut_seq",
            sequence_type="protein",
            label_column="label",
            mutation_set_prefix="set",
            additional_metadata=None,
            offset=0,
            include_ambiguous=False,
            include_sec_pyl=False
        )
    )
    return pipeline


def clean_pard3_pare2_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
    pipeline.execute(steps=None)
    mutations, references = pipeline.data
    dataset = MutationDataset.from_dataframe(mutations, references, name=pipeline.name, specific_mutation_type=None)
    dataset.metadata.update({
        "mutcleaner_version": __version__,
        "source_doi": "10.7554/eLife.60924",
        "source_url": "https://doi.org/10.7554/eLife.60924",
        "source_data_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153897",
        "reference_scope": "Full-length Mesorhizobium opportunistum ParD3 antitoxin, residues 1-93 (combinatorial mutations at positions 61, 64, and 80)",
        "reference_accession": "UniProt F7YBW8",
        "measured_property": "Organismal Fitness",
        "measurement_type": "ParE2 fitness minus the measured wild-type score",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
        "assay": "ParE2 neutralization by pooled growth selection"
    })
    return pipeline, dataset
