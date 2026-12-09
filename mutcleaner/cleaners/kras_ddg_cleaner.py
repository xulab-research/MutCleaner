"""Clean Weng et al. Table S5 MoCHI-inferred KRAS free-energy changes."""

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
    apply_mutations_to_sequences,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    merge_columns,
    read_dataset
)
from .kras_custom_cleaners import KRAS4B_SEQUENCE, KRAS_DDG_ASSAYS

__all__ = ["KRASDDGCleanerConfig", "create_kras_ddg_cleaner", "clean_kras_ddg_dataset"]


def __dir__() -> list[str]:
    return __all__


@dataclass
class KRASDDGCleanerConfig(BaseCleanerConfig):
    """Settings for the KRAS Table S5 free-energy change cleaning pipeline.

    Attributes
    ----------
    assay : str
        Published Table S5 assay name to clean (``folding`` or one of the seven
        binding partner assays).
    column_mapping : dict of str to str
        Mapping from source Table S5 columns (``assay``, ``Pos_real``,
        ``wt_codon``, ``mt_codon``, ``mean_kcal/mol``) to standardized pipeline
        column names.
    type_conversions : dict of str to Any
        Data type conversion specifications for standardized columns.
    columns_to_add : dict of str to str
        Constant columns added to the table, providing the protein identifier
        and full-length 188-aa human KRAS4B wild-type sequence (UniProt
        ``P01116-2``).
    filters : dict of str to Callable
        Filter conditions retaining finite numeric free-energy changes.
    drop_na_columns : list of str
        Columns required to be non-null (removes wild-type ``WT`` rows whose
        ``Pos_real`` is empty).
    pipeline_name : str
        Name of the cleaning pipeline in execution logs.
    num_workers : int
        Number of parallel workers for sequence reconstruction.
    """

    # Target Table S5 free-energy assay
    assay: str = "folding"

    # Column mapping configuration
    column_mapping: dict[str, str] = field(default_factory=lambda: {
        "assay": "assay",
        "Pos_real": "position",
        "wt_codon": "wt_codon",
        "mt_codon": "mt_codon",
        "mean_kcal/mol": "label"
    })

    # Type conversion configuration
    type_conversions: dict[str, Any] = field(default_factory=lambda: {
        "label": float,
        "position": "Int64"
    })

    # Constant protein name and full-length 188-aa human KRAS4B (UniProt P01116-2) wild-type sequence
    columns_to_add: dict[str, str] = field(default_factory=lambda: {
        "name": "KRAS4B",
        "wt_seq": KRAS4B_SEQUENCE
    })

    # Data filtering configuration
    filters: dict[str, Callable[[pd.Series], pd.Series]] = field(default_factory=lambda: {
        "label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")
    })

    # Columns required to be non-null
    drop_na_columns: list[str] = field(default_factory=lambda: ["position"])

    # Pipeline name
    pipeline_name: str = "KRAS-Nature2023"

    # Worker count for mutation application
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the KRAS Table S5 free-energy cleaner configuration.

        Raises
        ------
        ValueError
            If ``assay``, ``column_mapping``, or ``columns_to_add`` is invalid.
        """
        super().validate()
        if self.assay not in KRAS_DDG_ASSAYS:
            raise ValueError(f"Unsupported KRAS free-energy assay: {self.assay!r}. Expected one of {KRAS_DDG_ASSAYS}")
        if self.column_mapping.keys() != {"assay", "Pos_real", "wt_codon", "mt_codon", "mean_kcal/mol"}:
            raise ValueError("KRASDDG column_mapping must define 'assay', 'Pos_real', 'wt_codon', 'mt_codon', and 'mean_kcal/mol'")
        mapped_names = set(self.column_mapping.values())
        if not all(isinstance(value, str) and value.strip() for value in mapped_names):
            raise ValueError("KRASDDG column_mapping output names must be non-empty strings")
        if len(mapped_names) != 5:
            raise ValueError("KRASDDG column_mapping output names must be distinct")
        if not {"name", "wt_seq"}.issubset(self.columns_to_add):
            raise ValueError("KRASDDG columns_to_add must define 'name' and 'wt_seq'")
        if not all(isinstance(value, str) and value.strip() for value in self.columns_to_add.values()):
            raise ValueError("KRASDDG columns_to_add values must be non-empty strings")
        reserved = {"mut_info", "mut_seq", "error_message"} | set(self.columns_to_add)
        if mapped_names.intersection(reserved):
            raise ValueError("KRASDDG column_mapping output names collide with added or internal columns")


def create_kras_ddg_cleaner(data_path: str | Path, config: KRASDDGCleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Create a pipeline for one Weng et al. Table S5 KRAS free-energy assay.

    Parameters
    ----------
    data_path : str or Path
        Path to Supplementary Table 5 (``41586_2023_6954_MOESM6_ESM.xlsx``)
        containing worksheet ``TableS5``.
    config : KRASDDGCleanerConfig or dict or str or Path or None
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
        config = KRASDDGCleanerConfig()
    elif isinstance(config, dict):
        config = KRASDDGCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = KRASDDGCleanerConfig.from_json(config)
    elif not isinstance(config, KRASDDGCleanerConfig):
        raise TypeError("config must be a KRASDDGCleanerConfig, dict, JSON path or None")

    assay_column = config.column_mapping["assay"]
    position_column = config.column_mapping["Pos_real"]
    wt_codon_column = config.column_mapping["wt_codon"]
    mt_codon_column = config.column_mapping["mt_codon"]
    label_column = config.column_mapping["mean_kcal/mol"]
    assay_filters = {assay_column: config.assay, **config.filters}

    pipeline = create_pipeline(data_path, config.pipeline_name)
    pipeline = (
        pipeline.delayed_then(
            read_dataset,
            file_format="xlsx",
            sheet_name="TableS5",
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
            filter_and_clean_data,
            filters=assay_filters,
            exclude_patterns=None,
            drop_na_columns=config.drop_na_columns
        )
        .delayed_then(
            merge_columns,
            columns_to_merge=[wt_codon_column, position_column, mt_codon_column],
            new_column_name="mut_info",
            separator="",
            drop_original=True,
            na_rep=None,
            prefix=None,
            suffix=None,
            custom_formatter=None
        )
        .delayed_then(
            filter_and_clean_data,
            filters={"mut_info": lambda mutations: ~mutations.str.fullmatch(r"(.)\d+\1", na=False)},
            exclude_patterns=None,
            drop_na_columns=None
        )
        .delayed_then(
            add_columns,
            columns_to_add=config.columns_to_add,
            overwrite=True
        )
        .delayed_then(
            apply_mutations_to_sequences,
            sequence_column="wt_seq",
            name_column="name",
            mutation_column="mut_info",
            position_columns=None,
            mutation_sep=",",
            sequence_type="protein",
            mutation_type=None,
            alphabet=None,
            num_workers=config.num_workers,
            offset=1,
            include_ambiguous=False,
            include_sec_pyl=False,
            reject_redundant=True,
            mutated_sequence_column="mut_seq"
        )
        .delayed_then(
            convert_to_mutation_dataset_format,
            name_column="name",
            mutation_column="mut_info",
            sequence_column="wt_seq",
            mutated_sequence_column="mut_seq",
            sequence_type="protein",
            label_column=label_column,
            mutation_set_prefix="set",
            additional_metadata=None,
            offset=1,
            include_ambiguous=False,
            include_sec_pyl=False
        )
    )
    return pipeline


def clean_kras_ddg_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the KRAS Table S5 cleaning steps and return the standardized dataset.

    Parameters
    ----------
    pipeline : Pipeline
        Pipeline constructed by ``create_kras_ddg_cleaner``.

    Returns
    -------
    tuple[Pipeline, MutationDataset]
        Executed pipeline and standardized mutation dataset.
    """
    pipeline.execute(steps=None)
    mutations, references = pipeline.data
    assay_column = next(step.kwargs["column_mapping"]["assay"] for step in pipeline.steps if step.name == "extract_and_rename_columns")
    assay = next(step.kwargs["filters"][assay_column] for step in pipeline.steps if step.name == "filter_and_clean_data" and assay_column in (step.kwargs.get("filters") or {}))
    reference_scope = "Full-length KRAS4B, residues 1-188 (mutated positions 2-64, block 1 only)" if assay == "full length RAF1" else "Full-length KRAS4B, residues 1-188 (mutated positions 2-188)"
    dataset = MutationDataset.from_dataframe(mutations, references, name=pipeline.name, specific_mutation_type=None)
    dataset.metadata.update({
        "mutcleaner_version": __version__,
        "source_doi": "10.1038/s41586-023-06954-0",
        "source_url": "https://www.nature.com/articles/s41586-023-06954-0",
        "source_data_url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06954-0/MediaObjects/41586_2023_6954_MOESM6_ESM.xlsx",
        "source_table": "Supplementary Table 5 (TableS5)",
        "source_column": "mean_kcal/mol",
        "reference_scope": reference_scope,
        "reference_accession": "UniProt P01116-2",
        "measured_property": "Stability" if assay == "folding" else "Binding",
        "measurement_type": "MoCHI-inferred free-energy change (ΔΔG)",
        "label_unit": "kcal/mol",
        "label_direction": "lower_is_more",
        "assay": assay
    })
    return pipeline, dataset
