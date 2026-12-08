"""Clean the PhoQ four-site combinatorial fitness workbook."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd

from .. import __version__
from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    add_columns,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    infer_mutations_from_sequences,
    read_dataset
)
from .phoq_custom_cleaners import prepare_phoq_variants

__all__ = ["PhoQCleanerConfig", "create_phoq_cleaner", "clean_phoq_dataset"]


@dataclass
class PhoQCleanerConfig(BaseCleanerConfig):
    """Settings for the PhoQ pipeline.

    Attributes
    ----------
    pipeline_name : str
        Name of the cleaning pipeline in execution logs.
    num_workers : int
        Number of parallel workers for mutation inference.
    """

    # Pipeline name
    pipeline_name: str = "PhoQ"

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_phoq_cleaner(dataset_or_path: pd.DataFrame | str | Path, config: PhoQCleanerConfig | dict[str, Any] | str | Path | None, *, reference_fasta: str | Path) -> Pipeline:
    """Create a pipeline for the PhoQ combinatorial fitness workbook.

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        PhoQ fitness table (``Variants`` and ``Fitness`` columns), or a path to
        its Excel workbook.
    config : PhoQCleanerConfig or dict or str or Path or None
        Configuration instance, overrides, path to a JSON configuration, or
        ``None`` for default settings.
    reference_fasta : str or Path
        Path to a FASTA file containing the full-length *E. coli* PhoQ
        reference sequence (UniProt ``P23837``).

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = PhoQCleanerConfig()
    elif isinstance(config, dict):
        config = PhoQCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = PhoQCleanerConfig.from_json(config)
    elif not isinstance(config, PhoQCleanerConfig):
        raise TypeError("config must be a PhoQCleanerConfig, dict, JSON path or None")

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="xlsx")
    elif not isinstance(dataset_or_path, pd.DataFrame):
        raise TypeError("dataset_or_path must be a DataFrame or file path")

    pipeline.delayed_then(
        extract_and_rename_columns,
        column_mapping={"Variants": "variant", "Fitness": "label"},
        required_columns=None
    )
    pipeline.delayed_then(
        convert_data_types,
        type_conversions={"label": float},
        handle_errors="coerce",
        optimize_memory=False,
        use_batch_processing=False,
        chunk_size=10000
    )
    pipeline.delayed_then(
        add_columns,
        columns_to_add={"name": "PhoQ"},
        overwrite=True
    )
    pipeline.delayed_then(
        prepare_phoq_variants,
        reference_fasta=reference_fasta
    )
    pipeline.delayed_then(
        filter_and_clean_data,
        filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")},
        exclude_patterns=None,
        drop_na_columns=None
    )
    pipeline.delayed_then(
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
    pipeline.delayed_then(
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
    return pipeline


def clean_phoq_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
        "source_doi": "10.1126/science.1257360",
        "source_url": "https://www.science.org/doi/10.1126/science.1257360",
        "source_data_url": "https://github.com/WeilabMSU/CLADE/blob/main/Input/PhoQ.xlsx",
        "source_table": "PhoQ.xlsx",
        "source_column": "Fitness",
        "reference_scope": "Full 486-aa E. coli K-12 PhoQ sensor histidine kinase",
        "reference_accession": "UniProt P23837",
        "source_residue_positions": [284, 285, 288, 289],
        "measured_property": "Activity",
        "measurement_type": "High-Mg2+ FACS enrichment ratio divided by the measured wild-type value (WT = 1)",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
        "assay": "High-Mg2+ FACS enrichment of PmgrB-yfp reporter cells in the wild-type activity gate"
    })
    return pipeline, dataset
