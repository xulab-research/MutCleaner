"""Clean microbial rhodopsin maximum absorption wavelength data from the RhoMax dataset."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    infer_mutations_from_sequences,
    read_dataset
)
from .rho_max_custom_cleaners import standardlized_rho_max_dataset

__all__ = ["RhoMaxCleanerConfig", "create_rho_max_cleaner", "clean_rho_max_dataset"]


@dataclass
class RhoMaxCleanerConfig(BaseCleanerConfig):
    """Configure the RhoMax cleaning pipeline.

    Attributes
    ----------
    column_mapping : dict of str to str
        Mapping from source RhoMax columns (``Name``, ``Wildtype``, ``Sequence``,
        ``lmax``) to standardized pipeline column names.
    num_workers : int
        Number of workers used to infer amino acid substitutions.
    pipeline_name : str
        Name used in pipeline logs.
    """

    # Column mapping configuration
    column_mapping: dict[str, str] = field(default_factory=lambda: {
        "Name": "mut_info",
        "Wildtype": "name",
        "Sequence": "mut_sequence",
        "lmax": "label"
    })

    # Override default pipeline name
    pipeline_name: str = "RhoMax Pipeline"

    def validate(self) -> None:
        """Validate the RhoMax column mapping and inherited pipeline settings.

        Raises
        ------
        ValueError
            If required column mappings are missing, empty, duplicated, or
            collide with internally created columns.
        """
        super().validate()
        if self.column_mapping.keys() != {"Name", "Wildtype", "Sequence", "lmax"}:
            raise ValueError("RhoMax column_mapping must define Name, Wildtype, Sequence, and lmax")
        names = set(self.column_mapping.values())
        if not all(isinstance(value, str) and value.strip() for value in names):
            raise ValueError("RhoMax output column names must be non-empty strings")
        if len(names) != 4 or names.intersection({"wt_sequence", "inferred_mutations", "error_message"}):
            raise ValueError("RhoMax output column names must be distinct from each other and from columns created by the pipeline")


def create_rho_max_cleaner(dataset_or_path: pd.DataFrame | str | Path, config: RhoMaxCleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Build the RhoMax dataset cleaning pipeline.

    Parameters
    ----------
    dataset_or_path : pandas.DataFrame, str or Path
        Raw RhoMax table or path to the RhoMax CSV/Excel file containing
        ``Name``, ``Wildtype``, ``Sequence``, and ``lmax``.
    config : RhoMaxCleanerConfig, dict, str, Path or None
        Configuration instance, partial settings dictionary, JSON path, or
        ``None`` to use default settings.

    Returns
    -------
    Pipeline
        Configured delayed pipeline whose final step produces the formatted
        mutation DataFrame and wild-type reference sequence dictionary.
    """
    if config is None:
        final_config = RhoMaxCleanerConfig()
    elif isinstance(config, RhoMaxCleanerConfig):
        final_config = config
    elif isinstance(config, dict):
        final_config = RhoMaxCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        final_config = RhoMaxCleanerConfig.from_json(config)
    else:
        raise TypeError("config must be a RhoMaxCleanerConfig, dict, JSON path or None")

    columns = final_config.column_mapping
    pipeline = create_pipeline(dataset_or_path, final_config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(
            read_dataset,
            file_format=None,
            usecols=list(columns)
        )
    elif not isinstance(dataset_or_path, pd.DataFrame):
        raise TypeError("dataset_or_path must be a DataFrame or file path")

    pipeline = (
        pipeline.delayed_then(
            extract_and_rename_columns,
            column_mapping=columns,
            required_columns=None
        )
        .delayed_then(
            standardlized_rho_max_dataset,
            name_column=columns["Wildtype"],
            mutation_column=columns["Name"],
            mut_sequence_column=columns["Sequence"],
            wt_sequence_column="wt_sequence"
        )
        .delayed_then(
            infer_mutations_from_sequences,
            wt_sequence_column="wt_sequence",
            mut_sequence_column=columns["Sequence"],
            mutation_sep=",",
            sequence_type="protein",
            num_workers=final_config.num_workers,
            alphabet=None,
            include_ambiguous=False,
            include_sec_pyl=False
        )
        .delayed_then(
            filter_and_clean_data,
            filters=None,
            exclude_patterns={"inferred_mutations": "^WT$"},
            drop_na_columns=None
        )
        .delayed_then(
            convert_to_mutation_dataset_format,
            name_column=columns["Wildtype"],
            mutation_column="inferred_mutations",
            sequence_column="wt_sequence",
            mutated_sequence_column=columns["Sequence"],
            sequence_type="protein",
            label_column=columns["lmax"],
            mutation_set_prefix="set",
            additional_metadata=None,
            offset=0,
            include_ambiguous=False,
            include_sec_pyl=False
        )
    )

    return pipeline


def clean_rho_max_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the RhoMax cleaning pipeline and package the cleaned dataset.

    Parameters
    ----------
    pipeline : Pipeline
        Pipeline returned by ``create_rho_max_cleaner``.

    Returns
    -------
    tuple of Pipeline and MutationDataset
        Executed pipeline and resulting :class:`MutationDataset`.
    """
    pipeline.execute(steps=None)
    mutations, references = pipeline.data
    dataset = MutationDataset.from_dataframe(mutations, references, name="RhoMax", specific_mutation_type=None)
    return pipeline, dataset
