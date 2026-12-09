"""Clean Weng et al. DARPin K27 binding fitness from MaveDB."""

from __future__ import annotations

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
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    infer_mutations_from_sequences,
)
from .kras_custom_cleaner import read_k27_scores, read_reference

__all__ = [
    "KRASMaveDBCleanerConfig",
    "create_kras_mavedb_cleaner",
    "clean_kras_mavedb_dataset",
]


@dataclass
class KRASMaveDBCleanerConfig(BaseCleanerConfig):
    """Settings for the KRAS MaveDB K27 cleaner."""

    pipeline_name: str = "KRAS-Nature2023"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_kras_mavedb_cleaner(
    k27_directory: str | Path,
    config: KRASMaveDBCleanerConfig | dict[str, Any] | str | Path | None = None,
    *,
    reference_fasta: str | Path,
) -> Pipeline:
    """Create a pipeline for the three KRAS MaveDB K27 block exports.

    Parameters
    ----------
    k27_directory : str or Path
        Directory containing the three MaveDB K27 block CSV files.
    config : KRASMaveDBCleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.
    reference_fasta : str or Path
        Path to a full-length KRAS4B FASTA or its residues 2-188 fragment.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = KRASMaveDBCleanerConfig()
    elif isinstance(config, dict):
        config = KRASMaveDBCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = KRASMaveDBCleanerConfig.from_json(config)

    pipeline = create_pipeline(k27_directory, config.pipeline_name)
    pipeline.artifacts["dataset_metadata"] = {
        "assay": "BindingPCA DARPin K27",
        "reference_scope": "Full-length KRAS4B, residues 1-188",
        "source_data_url": "https://www.mavedb.org/experiment-sets/urn:mavedb:00000115",
        "source_table": "MaveDB K27 block score tables",
        "source_column": "score",
        "source_score_set_urns": ["urn:mavedb:00000115-a-12", "urn:mavedb:00000115-a-11", "urn:mavedb:00000115-a-10"],
        "measured_property": "Organismal Fitness",
        "measurement_type": "Published normalized binding fitness, averaged for repeated variants",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
    }

    reference = read_reference(reference_fasta)
    pipeline.delayed_then(read_k27_scores, reference=reference)
    pipeline.delayed_then(extract_and_rename_columns, column_mapping={"aa_seq": "mut_seq", "score": "label"})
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


def clean_kras_mavedb_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
