"""Clean the DHFR fitness table at protein resolution."""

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
    aggregate_labels_by_name,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    infer_mutations_from_sequences,
    merge_columns,
    read_dataset,
)
from .dhfr_protein_custom_cleaner import translate_saturation_window

__all__ = [
    "DHFRProteinCleanerConfig",
    "create_dhfr_protein_cleaner",
    "clean_dhfr_protein_dataset",
]


DHFR_PROTEIN = "MISLIAALAVDRVIGMENAMPWNLPADLAWFKRNTLNKPVIMGRHTWESIGRPLPGRKNIILSSQPGTDDRVTWVKSVDEAIAACGDVPEIMVIGGGRVYEQFLPKAQKLYLTHIDAEVEGDTHFPDYEPDDWESVFSEFHDADAQNSHSYCFEILERR"
WT_WINDOW = "GCCGATCTC"
STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})
WT_TRIPLE = "ADL"


def keep_saturation_window(sv_window: pd.Series) -> pd.Series:
    """Keep rows that are neither the wild-type window nor a stop codon."""
    stops = (
        sv_window.str[0:3].isin(STOP_CODONS)
        | sv_window.str[3:6].isin(STOP_CODONS)
        | sv_window.str[6:9].isin(STOP_CODONS)
    )
    return sv_window.ne(WT_WINDOW) & ~stops


@dataclass
class DHFRProteinCleanerConfig(BaseCleanerConfig):
    """Settings for the DHFR-protein pipeline."""

    pipeline_name: str = "DHFR-protein"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_dhfr_protein_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: DHFRProteinCleanerConfig | dict[str, Any] | str | Path | None = None,
) -> Pipeline:
    """Create a pipeline for the DHFR fitness table at protein resolution.

    Parameters
    ----------
    dataset_or_path : pd.DataFrame or str or Path
        Published DHFR fitness table, or a path to its CSV file.
    config : DHFRProteinCleanerConfig or dict or str or Path, optional
        Configuration instance, overrides, or path to a JSON configuration.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.
    """
    if config is None:
        config = DHFRProteinCleanerConfig()
    elif isinstance(config, dict):
        config = DHFRProteinCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = DHFRProteinCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="csv", float_precision="round_trip")

    pipeline.delayed_then(extract_and_rename_columns, column_mapping={"SV": "sv_window", "m": "label"})
    pipeline.delayed_then(convert_data_types, type_conversions={"label": float}, optimize_memory=False)
    pipeline.delayed_then(translate_saturation_window)
    pipeline.delayed_then(
        filter_and_clean_data,
        filters={
            "sv_window": keep_saturation_window,
            "aa_triple": lambda aa: ~aa.str.contains("*", regex=False) & aa.ne(WT_TRIPLE),
            "label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither"),
        },
    )
    pipeline.delayed_then(
        aggregate_labels_by_name,
        name_columns="aa_triple",
        label_columns="label",
        strategy="mean",
        remove_origin_columns=True,
    )
    pipeline.delayed_then(
        add_columns,
        columns_to_add={"name": "folA", "wt_seq": DHFR_PROTEIN, "prot_prefix": DHFR_PROTEIN[:25], "prot_suffix": DHFR_PROTEIN[28:]},
    )
    pipeline.delayed_then(
        merge_columns,
        columns_to_merge=["prot_prefix", "aa_triple", "prot_suffix"],
        new_column_name="mut_seq",
        separator="",
        drop_original=True,
    )
    pipeline.delayed_then(
        infer_mutations_from_sequences,
        sequence_type="protein",
        num_workers=config.num_workers,
    )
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


def clean_dhfr_protein_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
    dataset = MutationDataset.from_dataframe(mutations, references, name=pipeline.name)
    dataset.metadata.update(
        {
            "mutcleaner_version": __version__,
            "source_doi": "10.1126/science.adh3860",
            "source_url": "https://doi.org/10.1126/science.adh3860",
            "source_data_url": "https://doi.org/10.5281/zenodo.13837982",
            "source_table": "fitness_data_wt.csv",
            "source_column": "m",
            "reference_scope": "Full 159-aa chromosomal DHFR protein",
            "reference_accession": "UniProt P0ABQ4 (GenBank NP_414590)",
            "source_residue_range": [26, 28],
            "measured_property": "Organismal Fitness",
            "measurement_type": "Mean published log fitness relative to wild type across synonymous genotypes",
            "label_unit": "dimensionless",
            "label_direction": "higher_is_more",
            "assay": "Pooled growth selection under trimethoprim",
        },
    )
    return pipeline, dataset
