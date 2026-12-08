"""Clean Table S4 fitness or Table S5 free-energy data from Weng et al.."""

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
    average_labels_by_name,
    convert_data_types,
    extract_and_rename_columns,
    filter_and_clean_data,
    merge_columns,
    apply_mutations_to_sequences,
    convert_to_mutation_dataset_format,
    infer_mutations_from_sequences,
    read_dataset,
)
from .kras_custom_cleaner import prepare_kras_fitness, read_reference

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
        Path to a full-length KRAS4B FASTA or its residues 2-188 fragment.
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
    metadata = {"assay": assay, "reference_scope": "Full-length KRAS4B, residues 1-188"}
    if config.score_type == "ddg":
        metadata.update(
            source_data_url="https://doi.org/10.1038/s41586-023-06954-0",
            source_table="Table S5",
            source_column="mean_kcal/mol",
            measured_property="Stability" if assay == "folding" else "Binding Affinity",
            measurement_type="MoCHI-inferred free-energy change (delta-delta G)",
            label_unit="kcal/mol",
            label_direction="lower_is_more",
        )
    else:
        metadata.update(
            source_data_url="https://doi.org/10.1038/s41586-023-06954-0",
            source_table="Table S4",
            source_column="nor_fitness",
            measured_property="Organismal Fitness",
            measurement_type="Published normalized binding fitness, averaged for repeated variants",
            label_unit="dimensionless",
            label_direction="higher_is_more",
        )
        if assay == "BindingPCA DARPin K27":
            metadata.update(
                source_data_url="https://www.mavedb.org/experiment-sets/urn:mavedb:00000115",
                source_table="MaveDB K27 block score tables",
                source_column="score",
                source_score_set_urns=["urn:mavedb:00000115-a-12", "urn:mavedb:00000115-a-11", "urn:mavedb:00000115-a-10"],
            )
    pipeline.artifacts["dataset_metadata"] = metadata
    if isinstance(dataset_or_path, (str, Path)):
        sheet = "TableS4" if config.score_type == "fitness" else "TableS5"
        pipeline.delayed_then(read_dataset, file_format="xlsx", sheet_name=sheet)

    reference = read_reference(reference_fasta)
    if config.score_type == "fitness":
        if assay == "BindingPCA DARPin K27" and k27_directory is None:
            raise ValueError("Fitness cleaning requires all three MAVEdb K27 block files")
        pipeline.delayed_then(prepare_kras_fitness, reference=reference, assay=assay, k27_directory=k27_directory)
        pipeline.delayed_then(extract_and_rename_columns, column_mapping={"aa_seq": "mut_seq", "nor_fitness": "label"})
        pipeline.delayed_then(convert_data_types, type_conversions={"label": float}, optimize_memory=False)
        pipeline.delayed_then(
            filter_and_clean_data,
            filters={"mut_seq": lambda sequences: sequences.ne(reference), "label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")},
            exclude_patterns={"mut_seq": r"\*"},
            drop_na_columns=["mut_seq"],
        )
        pipeline.delayed_then(average_labels_by_name, name_columns="mut_seq", label_columns="label")
        pipeline.delayed_then(add_columns, columns_to_add={"name": "KRAS4B", "wt_seq": reference})
        pipeline.delayed_then(infer_mutations_from_sequences, sequence_type="protein", num_workers=config.num_workers)
        annotation_column = "inferred_mutations"
        annotation_offset = 0
    else:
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
