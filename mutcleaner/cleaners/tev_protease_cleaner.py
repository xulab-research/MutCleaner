"""Clean the FLIGHTED TEV protease four-site fitness table."""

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
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    infer_mutations_from_sequences,
    read_dataset,
    subtract_labels_by_wt
)

__all__ = ["TEVProteaseCleanerConfig", "create_tev_protease_cleaner", "clean_tev_protease_dataset"]


def __dir__() -> list[str]:
    return __all__


@dataclass
class TEVProteaseCleanerConfig(BaseCleanerConfig):
    """Settings for the FLIGHTED TEV protease cleaning pipeline.

    Attributes
    ----------
    column_mapping : dict of str to str
        Mapping from source columns (``Complete Sequence`` and ``Fitness Mean``)
        to standardized pipeline column names.
    type_conversions : dict of str to Any
        Data type conversion specifications for standardized columns.
    columns_to_add : dict of str to str
        Constant columns added to the table, providing the protein identifier
        and the experimental 233-aa TEV protease wild-type sequence (N-terminal
        ``GESL`` replaced by ``M``, C-terminal ``ELVYSQ`` truncated, and
        ``S219V`` background).
    filters : dict of str to Callable
        Filter conditions applied to retain finite numeric fitness values.
    pipeline_name : str
        Name of the cleaning pipeline in execution logs.
    num_workers : int
        Number of parallel workers for mutation inference.
    """

    # Column mapping configuration
    column_mapping: dict[str, str] = field(default_factory=lambda: {
        "Complete Sequence": "mut_seq",
        "Fitness Mean": "label"
    })

    # Type conversion configuration
    type_conversions: dict[str, Any] = field(default_factory=lambda: {"label": float})

    # Constant protein name and experimental 233-aa TEV protease (S219V) wild-type sequence
    columns_to_add: dict[str, str] = field(default_factory=lambda: {
        "name": "TEV_wt_sequence",
        "wt_seq": "MFKGPRDYNPISSTICHLTNESDGHTTSLYGIGFGPFIITNKHLFRRNNGTLLVQSLHGVFKVKNTTTLQQHLIDGRDMIIIRMPKDFPPFPQKLKFREPQREERICLVTTNFQTKSMSSMVSDTSCTFPSSDGIFWKHWIQTKDGQCGSPLVSTRDGFIVGIHSASNFTNTNNYFTSVPKNFMELLTNQEAQQWVSGWRLNADSVLWGGHKVFMVKPEEPFQPVKEATQLMN"
    })

    # Data filtering configuration
    filters: dict[str, Callable[[pd.Series], pd.Series]] = field(default_factory=lambda: {
        "label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")
    })

    # Pipeline name
    pipeline_name: str = "TEV-protease"

    def validate(self) -> None:
        """Validate the TEV protease cleaner configuration.

        Raises
        ------
        ValueError
            If required column mappings or constant columns are missing, empty,
            duplicated, or collide with internal pipeline columns.
        """
        super().validate()
        if self.column_mapping.keys() != {"Complete Sequence", "Fitness Mean"}:
            raise ValueError("TEVProtease column_mapping must define 'Complete Sequence' and 'Fitness Mean'")
        mapped_names = set(self.column_mapping.values())
        if not all(isinstance(value, str) and value.strip() for value in mapped_names):
            raise ValueError("TEVProtease column_mapping output names must be non-empty strings")
        if len(mapped_names) != 2:
            raise ValueError("TEVProtease column_mapping output names must be distinct")
        if not {"name", "wt_seq"}.issubset(self.columns_to_add):
            raise ValueError("TEVProtease columns_to_add must define 'name' and 'wt_seq'")
        if not all(isinstance(value, str) and value.strip() for value in self.columns_to_add.values()):
            raise ValueError("TEVProtease columns_to_add values must be non-empty strings")
        reserved = {"inferred_mutations", "error_message"} | set(self.columns_to_add)
        if mapped_names.intersection(reserved):
            raise ValueError("TEVProtease column_mapping output names collide with added or internal columns")


def create_tev_protease_cleaner(data_path: str | Path, config: TEVProteaseCleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Create a pipeline for the FLIGHTED TEV protease fitness table.

    Parameters
    ----------
    data_path : str or Path
        Path to the FLIGHTED TEV protease fitness CSV file containing
        ``Complete Sequence`` and ``Fitness Mean`` columns.
    config : TEVProteaseCleanerConfig or dict or str or Path or None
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
        config = TEVProteaseCleanerConfig()
    elif isinstance(config, dict):
        config = TEVProteaseCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = TEVProteaseCleanerConfig.from_json(config)
    elif not isinstance(config, TEVProteaseCleanerConfig):
        raise TypeError("config must be a TEVProteaseCleanerConfig, dict, JSON path or None")

    mut_seq_column = config.column_mapping["Complete Sequence"]
    label_column = config.column_mapping["Fitness Mean"]

    pipeline = create_pipeline(data_path, config.pipeline_name)
    pipeline = (
        pipeline.delayed_then(
            read_dataset,
            file_format="csv",
            usecols=list(config.column_mapping)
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
            exclude_patterns=None,
            drop_na_columns=None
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
            subtract_labels_by_wt,
            name_column="name",
            label_columns=label_column,
            mutation_column="inferred_mutations",
            wt_identifier="WT",
            suffix="_minus_wt",
            in_place=True,
            drop_wt_row=True,
            keep_without_wt=False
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


def clean_tev_protease_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the cleaning steps and return the standardized dataset.

    Parameters
    ----------
    pipeline : Pipeline
        Pipeline constructed by ``create_tev_protease_cleaner``.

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
        "source_doi": "10.1016/j.cels.2026.101739",
        "source_url": "https://doi.org/10.1016/j.cels.2026.101739",
        "source_data_url": "https://doi.org/10.5281/zenodo.10779337",
        "source_table": "flighted_fitnesses.csv",
        "source_column": "Fitness Mean",
        "reference_scope": "Engineered 233-aa TEV NIa protease catalytic domain (N-terminal GESL replaced by M, C-terminal ELVYSQ truncated, S219V background)",
        "reference_accession": "UniProt P04517 (residues 2042-2273 with N-terminal M and S219V)",
        "source_residue_positions": [146, 148, 167, 170],
        "measured_property": "Activity",
        "measurement_type": "FLIGHTED-DHARMA inferred fitness mean minus the measured wild-type value (WT = 0)",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
        "assay": "DHARMA base-editing molecular recording assay of TEV protease cleavage activity on the wild-type substrate"
    })
    return pipeline, dataset
