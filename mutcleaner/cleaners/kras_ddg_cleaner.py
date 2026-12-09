"""Clean Weng et al. Table S5 free-energy changes."""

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
    add_columns,
    apply_mutations_to_sequences,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    merge_columns,
    read_dataset,
)
from .kras_custom_cleaner import read_reference

__all__ = [
    "KRASDDGCleanerConfig",
    "create_kras_ddg_cleaner",
    "clean_kras_ddg_dataset",
]


@dataclass
class KRASDDGCleanerConfig(BaseCleanerConfig):
    """Settings for the KRAS Table S5 cleaner."""

    assay: str = "folding"
    pipeline_name: str = "KRAS-Nature2023"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_kras_ddg_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: KRASDDGCleanerConfig | dict[str, Any] | str | Path | None = None,
    *,
    reference_fasta: str | Path,
) -> Pipeline:
    """Create a pipeline for KRAS Table S5 free-energy changes.

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        Published input table or a path to the original file.
    config : KRASDDGCleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.
    reference_fasta : str or Path
        Path to a full-length KRAS4B FASTA or its residues 2-188 fragment.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = KRASDDGCleanerConfig()
    elif isinstance(config, dict):
        config = KRASDDGCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = KRASDDGCleanerConfig.from_json(config)

    assay = config.assay or "folding"
    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    metadata = {"assay": assay, "reference_scope": "Full-length KRAS4B, residues 1-188"}
    metadata.update(
        source_data_url="https://doi.org/10.1038/s41586-023-06954-0",
        source_table="Table S5",
        source_column="mean_kcal/mol",
        measured_property="Stability" if assay == "folding" else "Binding Affinity",
        measurement_type="MoCHI-inferred free-energy change (delta-delta G)",
        label_unit="kcal/mol",
        label_direction="lower_is_more",
    )
    pipeline.artifacts["dataset_metadata"] = metadata
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="xlsx", sheet_name="TableS5")

    reference = read_reference(reference_fasta)
    pipeline.delayed_then(
        extract_and_rename_columns,
        column_mapping={"assay": "assay", "Pos_real": "position", "wt_codon": "wt_codon", "mt_codon": "mt_codon", "mean_kcal/mol": "label"},
    )
    pipeline.delayed_then(convert_data_types, type_conversions={"label": float, "position": "Int64"}, optimize_memory=False)
    pipeline.delayed_then(
        filter_and_clean_data,
        filters={"assay": assay, "label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")},
        drop_na_columns=["position"],
    )
    pipeline.delayed_then(merge_columns, columns_to_merge=["wt_codon", "position", "mt_codon"], new_column_name="mut_info", separator="", drop_original=True)
    pipeline.delayed_then(filter_and_clean_data, filters={"mut_info": lambda mutations: ~mutations.str.fullmatch(r"(.)\d+\1", na=False)})
    pipeline.delayed_then(add_columns, columns_to_add={"name": "KRAS4B", "wt_seq": reference})
    pipeline.delayed_then(
        apply_mutations_to_sequences,
        sequence_column="wt_seq",
        mutation_column="mut_info",
        offset=1,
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
        offset=1,
    )
    return pipeline


def clean_kras_ddg_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
            "source_doi": "10.1038/s41586-023-06954-0",
            "source_url": "https://doi.org/10.1038/s41586-023-06954-0",
        },
    )
    dataset.metadata.update(pipeline.artifacts.get("dataset_metadata", {}))
    return pipeline, dataset
