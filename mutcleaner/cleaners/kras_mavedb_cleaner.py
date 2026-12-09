"""Clean Weng et al. DARPin K27 binding fitness scores from MaveDB."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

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
    infer_mutations_from_sequences
)
from .kras_custom_cleaners import KRAS4B_SEQUENCE, read_k27_scores

__all__ = ["KRASMaveDBCleanerConfig", "create_kras_mavedb_cleaner", "clean_kras_mavedb_dataset"]


def __dir__() -> list[str]:
    return __all__


@dataclass
class KRASMaveDBCleanerConfig(BaseCleanerConfig):
    """Settings for the KRAS MaveDB DARPin K27 binding fitness pipeline.

    Attributes
    ----------
    column_mapping : dict of str to str
        Mapping from prepared MaveDB table columns (``aa_seq``, ``score``) to
        standardized pipeline column names.
    type_conversions : dict of str to Any
        Data type conversion specifications for standardized columns.
    columns_to_add : dict of str to str
        Constant columns added to the table, providing the protein identifier
        and full-length 188-aa human KRAS4B wild-type sequence (UniProt
        ``P01116-2``).
    filters : dict of str to Callable
        Filter conditions retaining non-wild-type variants with finite numeric
        binding fitness scores.
    exclude_patterns : dict of str to str
        Regex patterns excluded from standardized columns (stop codons by
        default).
    drop_na_columns : list of str
        Columns required to be non-null.
    pipeline_name : str
        Name of the cleaning pipeline in execution logs.
    num_workers : int
        Number of parallel workers for mutation inference.
    """

    # Column mapping configuration
    column_mapping: dict[str, str] = field(default_factory=lambda: {
        "aa_seq": "mut_seq",
        "score": "label"
    })

    # Type conversion configuration
    type_conversions: dict[str, Any] = field(default_factory=lambda: {"label": float})

    # Constant protein name and full-length 188-aa human KRAS4B (UniProt P01116-2) wild-type sequence
    columns_to_add: dict[str, str] = field(default_factory=lambda: {
        "name": "KRAS4B",
        "wt_seq": KRAS4B_SEQUENCE
    })

    # Data filtering configuration
    filters: dict[str, Callable[[pd.Series], pd.Series]] = field(default_factory=lambda: {
        "mut_seq": lambda sequences: sequences.ne(KRAS4B_SEQUENCE),
        "label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")
    })

    # Pattern exclusion configuration
    exclude_patterns: dict[str, str] = field(default_factory=lambda: {"mut_seq": r"\*"})

    # Columns required to be non-null
    drop_na_columns: list[str] = field(default_factory=lambda: ["mut_seq"])

    # Pipeline name
    pipeline_name: str = "KRAS-Nature2023"

    # Worker count for mutation inference
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the KRAS MaveDB K27 cleaner configuration.

        Raises
        ------
        ValueError
            If ``column_mapping`` or ``columns_to_add`` is invalid.
        """
        super().validate()
        if self.column_mapping.keys() != {"aa_seq", "score"}:
            raise ValueError("KRASMaveDB column_mapping must define 'aa_seq' and 'score'")
        mapped_names = set(self.column_mapping.values())
        if not all(isinstance(value, str) and value.strip() for value in mapped_names):
            raise ValueError("KRASMaveDB column_mapping output names must be non-empty strings")
        if len(mapped_names) != 2:
            raise ValueError("KRASMaveDB column_mapping output names must be distinct")
        if not {"name", "wt_seq"}.issubset(self.columns_to_add):
            raise ValueError("KRASMaveDB columns_to_add must define 'name' and 'wt_seq'")
        if not all(isinstance(value, str) and value.strip() for value in self.columns_to_add.values()):
            raise ValueError("KRASMaveDB columns_to_add values must be non-empty strings")
        reserved = {"inferred_mutations", "error_message"} | set(self.columns_to_add)
        if mapped_names.intersection(reserved):
            raise ValueError("KRASMaveDB column_mapping output names collide with added or internal columns")


def create_kras_mavedb_cleaner(data_path: str | Path, config: KRASMaveDBCleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Create a pipeline for the three KRAS MaveDB DARPin K27 block CSVs.

    Parameters
    ----------
    data_path : str or Path
        Directory containing ``urn_mavedb_00000115-a-12_scores.csv``,
        ``urn_mavedb_00000115-a-11_scores.csv``, and
        ``urn_mavedb_00000115-a-10_scores.csv`` from MaveDB
        ``urn:mavedb:00000115``.
    config : KRASMaveDBCleanerConfig or dict or str or Path or None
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
        config = KRASMaveDBCleanerConfig()
    elif isinstance(config, dict):
        config = KRASMaveDBCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = KRASMaveDBCleanerConfig.from_json(config)
    elif not isinstance(config, KRASMaveDBCleanerConfig):
        raise TypeError("config must be a KRASMaveDBCleanerConfig, dict, JSON path or None")

    mut_seq_column = config.column_mapping["aa_seq"]
    label_column = config.column_mapping["score"]

    pipeline = create_pipeline(data_path, config.pipeline_name)
    pipeline = (
        pipeline.delayed_then(
            read_k27_scores,
            reference=config.columns_to_add["wt_seq"]
        )
        .delayed_then(
            extract_and_rename_columns,
            column_mapping=config.column_mapping,
            required_columns=None
        )
        .delayed_then(
            convert_data_types,
            type_conversions=config.type_conversions,
            handle_errors="coerce",
            optimize_memory=False,
            use_batch_processing=False,
            chunk_size=10000
        )
        .delayed_then(
            add_columns,
            columns_to_add=config.columns_to_add,
            overwrite=True
        )
        .delayed_then(
            filter_and_clean_data,
            filters=config.filters,
            exclude_patterns=config.exclude_patterns,
            drop_na_columns=config.drop_na_columns
        )
        .delayed_then(
            average_labels_by_name,
            name_columns=mut_seq_column,
            label_columns=label_column,
            remove_origin_columns=True
        )
        .delayed_then(
            infer_mutations_from_sequences,
            wt_sequence_column="wt_seq",
            mut_sequence_column=mut_seq_column,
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
            mutated_sequence_column=mut_seq_column,
            sequence_type="protein",
            label_column=label_column,
            mutation_set_prefix="set",
            additional_metadata=None,
            offset=0,
            include_ambiguous=False,
            include_sec_pyl=False
        )
    )
    return pipeline


def clean_kras_mavedb_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the KRAS MaveDB K27 cleaning steps and return the standardized dataset.

    Parameters
    ----------
    pipeline : Pipeline
        Pipeline constructed by ``create_kras_mavedb_cleaner``.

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
        "source_doi": "10.1038/s41586-023-06954-0",
        "source_url": "https://www.nature.com/articles/s41586-023-06954-0",
        "source_data_url": "https://www.mavedb.org/experiment-sets/urn:mavedb:00000115",
        "source_table": "MaveDB K27 block score tables",
        "source_column": "score",
        "source_score_set_urns": ["urn:mavedb:00000115-a-12", "urn:mavedb:00000115-a-11", "urn:mavedb:00000115-a-10"],
        "reference_scope": "Full-length KRAS4B, residues 1-188 (mutated positions 2-188)",
        "reference_accession": "UniProt P01116-2",
        "measured_property": "Binding",
        "measurement_type": "Published block-normalized binding fitness, averaged for repeated variants",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
        "assay": "BindingPCA DARPin K27"
    })
    return pipeline, dataset
