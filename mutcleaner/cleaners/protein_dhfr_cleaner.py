"""Clean the DHFR fitness table at protein resolution."""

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
    aggregate_labels_by_name,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    infer_mutations_from_sequences,
    merge_columns,
    read_dataset,
    validate_mutations
)
from .protein_dhfr_custom_cleaners import (
    DHFR_PROTEIN,
    WT_TRIPLE,
    keep_saturation_window,
    translate_saturation_window
)

__all__ = ["ProteinDHFRCleanerConfig", "create_protein_dhfr_cleaner", "clean_protein_dhfr_dataset"]


@dataclass
class ProteinDHFRCleanerConfig(BaseCleanerConfig):
    """Settings for the Protein-DHFR pipeline."""

    # Pipeline name
    pipeline_name: str = "Protein-DHFR"

    # Worker count for mutation inference
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


def create_protein_dhfr_cleaner(data_path: str | Path, config: ProteinDHFRCleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Create a pipeline for the DHFR fitness table at protein resolution.

    Parameters
    ----------
    data_path : str or Path
        Path to the published DHFR fitness CSV file.
    config : ProteinDHFRCleanerConfig or dict or str or Path or None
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
        config = ProteinDHFRCleanerConfig()
    elif isinstance(config, dict):
        config = ProteinDHFRCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = ProteinDHFRCleanerConfig.from_json(config)
    elif not isinstance(config, ProteinDHFRCleanerConfig):
        raise TypeError("config must be a ProteinDHFRCleanerConfig, dict, JSON path or None")

    pipeline = create_pipeline(data_path, config.pipeline_name)
    pipeline = (
        pipeline.delayed_then(
            read_dataset,
            file_format="csv",
            float_precision="round_trip"
        )
        .delayed_then(
            extract_and_rename_columns,
            column_mapping={"SV": "sv_window", "m": "label"},
            required_columns=None
        )
        .delayed_then(
            convert_data_types,
            type_conversions={"label": float},
            handle_errors="coerce",
            optimize_memory=False,
            use_batch_processing=False,
            chunk_size=10000
        )
        .delayed_then(
            translate_saturation_window
        )
        .delayed_then(
            filter_and_clean_data,
            filters={
                "sv_window": keep_saturation_window,
                "aa_triple": lambda aa: aa.notna() & ~aa.str.contains("*", na=False, regex=False) & aa.ne(WT_TRIPLE).fillna(False),
                "label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")
            },
            exclude_patterns=None,
            drop_na_columns=None
        )
        .delayed_then(
            validate_mutations,
            mutation_column="mut_info",
            format_mutations=True,
            mutation_sep=",",
            mutation_type=None,
            alphabet=None,
            exclude_patterns=None,
            cache_results=True,
            offset=0,
            num_workers=config.num_workers,
            include_ambiguous=False,
            include_sec_pyl=False,
            reject_redundant=True
        )
        .delayed_then(
            aggregate_labels_by_name,
            name_columns="aa_triple",
            label_columns="label",
            remove_origin_columns=True,
            strategy="mean",
            nearest_by=None,
            nearest_weights=None,
            output_suffix=None
        )
        .delayed_then(
            add_columns,
            columns_to_add={"name": "folA", "wt_seq": DHFR_PROTEIN, "prot_prefix": DHFR_PROTEIN[:25], "prot_suffix": DHFR_PROTEIN[28:]},
            overwrite=True
        )
        .delayed_then(
            merge_columns,
            columns_to_merge=["prot_prefix", "aa_triple", "prot_suffix"],
            new_column_name="mut_seq",
            separator="",
            drop_original=True,
            na_rep=None,
            prefix=None,
            suffix=None,
            custom_formatter=None
        )
        .delayed_then(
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
        .delayed_then(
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
    )
    return pipeline


def clean_protein_dhfr_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
        "source_doi": "10.1126/science.adh3860",
        "source_url": "https://doi.org/10.1126/science.adh3860",
        "source_data_url": "https://doi.org/10.5281/zenodo.13837982",
        "reference_scope": "Full 159-aa chromosomal DHFR protein",
        "reference_accession": "UniProt P0ABQ4 (RefSeq NP_414590.1)",
        "measured_property": "Organismal Fitness",
        "measurement_type": "Mean relative growth rate difference (selection coefficient m, per generation) from grouped-binomial logit regression across synonymous genotypes",
        "label_unit": "per generation",
        "label_direction": "higher_is_more",
        "assay": "Pooled competitive growth selection under trimethoprim (0.4 µg/mL)"
    })
    return pipeline, dataset
