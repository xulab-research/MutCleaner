"""Clean protein stability measurements from the Hydro dataset (GSE266299)."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    add_sequences_to_dataset,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    infer_mutations_from_sequences,
    read_dataset,
    subtract_labels_by_wt
)

__all__ = ["HydroCleanerConfig", "create_hydro_cleaner", "clean_hydro_dataset"]


@dataclass
class HydroCleanerConfig(BaseCleanerConfig):
    """Configure the Hydro cleaning pipeline.

    Attributes
    ----------
    column_mapping : dict of str to str
        Output names for the protein identifier, measured sequence and raw fitness.
    sequence_source : dict of str to str
        Native reference fragment for each identifier in the source Protein column.
    num_workers : int
        Number of workers used to infer amino acid substitutions.
    pipeline_name : str
        Name used in pipeline logs.
    """

    # Source columns and their output names
    column_mapping: dict[str, str] = field(default_factory=lambda: {
        "Protein": "name", 
        "aa_seq": "mut_sequence", 
        "fitness_raw": "label",
    })

    # Native fragments in assay coordinates, as mapped in the Hydro source notebook
    sequence_source: dict[str, str] = field(default_factory=lambda: {
        "FYN-SH3": "TLFVALYDYEARTEDDLSFHKGEKFQILNSSEGDWWEARSLTTGETGYIPSNYVAPV",
        "CI-2A": "KTEWPELVGKSVEEAKKVILQDKPEAQIIVLPVGTIVTMEYRIDRVRLFVDKLDNIAQVPRVG",
        "CspA": "MTGIVKWFNADKGFGFITPDDGSKDVFVHFSAIQNDGYKSLDEGQKVSFTIESGAKGPAAGNVTS"
    })

    # Pipeline name
    pipeline_name: str = "Hydro Pipeline"

    def validate(self) -> None:
        """Check the Hydro column mapping and inherited worker setting."""
        super().validate()
        if self.column_mapping.keys() != {"Protein", "aa_seq", "fitness_raw"}:
            raise ValueError("Hydro column_mapping must define Protein, aa_seq and fitness_raw")
        names = set(self.column_mapping.values())
        if len(names) != 3 or names.intersection({"wt_sequence", "inferred_mutations", "error_message"}):
            raise ValueError("Hydro column names must be distinct from each other and from columns created by the pipeline")


def create_hydro_cleaner(dataset_or_path: pd.DataFrame | str | Path, config: HydroCleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Build the Hydro cleaning pipeline.

    Parameters
    ----------
    dataset_or_path : pandas.DataFrame, str or Path
        Hydro source table or CSV containing Protein, aa_seq and fitness_raw.
    config : HydroCleanerConfig, dict, str, Path or None
        Configuration instance, partial settings, JSON path or None for defaults.

    Returns
    -------
    Pipeline
        Delayed pipeline subtracting native WT fitness_raw within each protein.
        Proteins without a measured WT row retain their original fitness_raw values.
    """
    if config is None:
        config = HydroCleanerConfig()
    elif isinstance(config, dict):
        config = HydroCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = HydroCleanerConfig.from_json(config)
    elif not isinstance(config, HydroCleanerConfig):
        raise TypeError("config must be a HydroCleanerConfig, dict, JSON path or None")

    columns = config.column_mapping
    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="csv", usecols=list(columns))
    elif not isinstance(dataset_or_path, pd.DataFrame):
        raise TypeError("dataset_or_path must be a DataFrame or CSV path")

    return (
        pipeline.delayed_then(
            extract_and_rename_columns,
            column_mapping=columns,
            required_columns=None
        )
        .delayed_then(
            add_sequences_to_dataset,
            sequence_source=config.sequence_source,
            name_column=columns["Protein"],
            sequence_column="wt_sequence",
            header_parser=None
        )
        .delayed_then(
            infer_mutations_from_sequences,
            wt_sequence_column="wt_sequence",
            mut_sequence_column=columns["aa_seq"],
            mutation_sep=",",
            sequence_type="protein",
            num_workers=config.num_workers,
            alphabet=None,
            include_ambiguous=False,
            include_sec_pyl=False
        )
        .delayed_then(
            subtract_labels_by_wt,
            name_column=columns["Protein"],
            label_columns=columns["fitness_raw"],
            mutation_column="inferred_mutations",
            wt_identifier="WT",
            suffix="_minus_wt",
            in_place=True,
            drop_wt_row=True,
            keep_without_wt=True
        )
        .delayed_then(
            convert_to_mutation_dataset_format,
            name_column=columns["Protein"],
            mutation_column="inferred_mutations",
            sequence_column="wt_sequence",
            mutated_sequence_column=columns["aa_seq"],
            sequence_type="protein",
            label_column=columns["fitness_raw"],
            mutation_set_prefix="set",
            additional_metadata=None,
            offset=0,
            include_ambiguous=False,
            include_sec_pyl=False
        )
    )


def clean_hydro_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the Hydro cleaning pipeline and package its fitness labels.

    Parameters
    ----------
    pipeline : Pipeline
        Pipeline returned by create_hydro_cleaner.

    Returns
    -------
    tuple of Pipeline and MutationDataset
        Executed pipeline and mutation dataset with one label per measured variant.
    """
    pipeline.execute(steps=None)

    mutations, references = pipeline.data

    dataset = MutationDataset.from_dataframe(mutations, references, name="Hydro", specific_mutation_type=None)

    return pipeline, dataset
