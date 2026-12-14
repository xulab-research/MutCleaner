# mutcleaner/cleaners/trpb_cleaner.py
from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

import pandas as pd

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    add_columns,
    apply_mutations_to_sequences,
    average_labels_by_name,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    read_dataset,
    subtract_labels_by_wt,
    validate_mutations
)
from .trpb_custom_cleaners import standardize_trpb_mutation_dataset

if TYPE_CHECKING:
    from typing import Any, Callable, Dict, List, Optional, Tuple, Union

__all__ = [
    "TrpBCleanerConfig",
    "create_trpb_cleaner",
    "clean_trpb_dataset"
]


def __dir__() -> List[str]:
    return __all__


# Create module logger
logger = logging.getLogger(__name__)


@dataclass
class TrpBCleanerConfig(BaseCleanerConfig):
    """Configuration class for TrpB 4-site and 3-site dataset cleaners.

    Inherits from ``BaseCleanerConfig`` and adds TrpB-specific configuration
    options for the Johnston et al. (2024) Tm9D8* combinatorial libraries.

    Raw source files can be obtained from CaltechDATA
    (https://doi.org/10.22002/h5rah-5z170) or, for the 4-site dataset, via
    ``mutcleaner.download_trpb_source_file()``.

    Attributes
    ----------
    positions : Dict[str, Tuple[str, int]]
        Mapping from amino acid columns (e.g. ``AA1``-``AA4`` or ``AA1``-``AA3``)
        to ``(parent_aa, zero_based_position)`` pairs on ``wt_sequence``.
    column_mapping : Dict[str, str]
        Mapping from source to target column names.
    filters : Dict[str, Callable]
        Filter conditions for data cleaning.
    type_conversions : Dict[str, str]
        Data type conversion specifications.
    wt_sequence : str
        397-residue Tm9D8* growth-assay parent sequence including its C-terminal
        ``LEHHHHHH`` tag (SI Appendix, Table S3).
    num_workers : int
        Number of workers for parallel mutation validation and sequence building.
    label_columns : List[str]
        List of score columns to process.
    primary_label_column : str
        Primary score column for the dataset.
    pipeline_name : str
        Name of the cleaning pipeline.
    """

    # Target residue positions (column -> (parent_aa, 0-based index)); defaults to the 4-site library
    positions: Dict[str, Tuple[str, int]] = field(
        default_factory=lambda: {
            "AA1": ("V", 182),
            "AA2": ("F", 183),
            "AA3": ("V", 226),
            "AA4": ("S", 227)
        }
    )

    # Column mapping configuration
    column_mapping: Dict[str, str] = field(
        default_factory=lambda: {
            "mutation_name": "mut_info",
            "fitness": "label"
        }
    )

    # Data filtering configuration
    filters: Dict[str, Callable] = field(
        default_factory=lambda: {
            "label": lambda s: pd.to_numeric(s, errors="coerce").between(-float("inf"), float("inf"), inclusive="neither")
        }
    )

    # Type conversion configuration
    type_conversions: Dict[str, str] = field(default_factory=lambda: {"label": "float"})

    # 397-residue Tm9D8* growth-assay construct (pBAD24-Tm9D8*, SI Appendix Table S3)
    wt_sequence: str = "MKGYFGPYGGQYVPEILMGALEELEAAYEGIMKDESFWKEFNDLLRDYAGRPTPLYFARRLSEKYGARVYLKREDLLHTGAHKINNAIGQVLLAKLMGKTRIIAETGAGQHGVATATAAALFGMECVIYMGEEDTIRQKLNVERMKLLGAKVVPVKSGSRTLKDAIDEALRDWITNLQTTYYVFGSVVGPHPYPIIVRNFQKVIGEETKKQIPEKEGRLPDYIVACVSGGSNAAGIFYPFIDSGVKLIGVEAGGEGLETGKHAASLLKGKIGYLHGSKTFVLQDDWGQVQVSHSVSAGLDYSGVGPEHAYWRETGKVLYDAVTDEEALDAFIELSRLEGIIPALESSHALAYLKKINIKGKVVVVNLSGRGDKDLESVLNHPYVRERIRLEHHHHHH"

    # Parallel worker configuration
    num_workers: int = 16

    # Score columns configuration
    label_columns: List[str] = field(default_factory=lambda: ["label"])

    # Primary score column
    primary_label_column: str = "label"

    # Override default pipeline name
    pipeline_name: str = "TrpB Cleaning Pipeline"

    def validate(self) -> None:
        """Validate TrpB-specific configuration parameters.

        Raises
        ------
        ValueError
            If configuration parameters or residue positions are invalid.
        """
        super().validate()

        if not self.label_columns:
            raise ValueError("label_columns cannot be empty")

        if self.primary_label_column not in self.label_columns:
            raise ValueError(f"primary_label_column '{self.primary_label_column}' must be in label_columns {self.label_columns}")

        required_mappings = {"mutation_name", "fitness"}
        missing = required_mappings - set(self.column_mapping.keys())
        if missing:
            raise ValueError(f"Missing required column mappings: {missing}")

        if not self.positions:
            raise ValueError("positions cannot be empty")

        for col, (wt_aa, pos) in self.positions.items():
            if pos < 0 or pos >= len(self.wt_sequence):
                raise ValueError(f"Position {pos} for column '{col}' is out of range for wt_sequence (len={len(self.wt_sequence)})")
            if self.wt_sequence[pos] != wt_aa:
                raise ValueError(f"Wild-type amino acid mismatch at position {pos} for column '{col}': expected '{self.wt_sequence[pos]}', got '{wt_aa}'")

    def merge(self, partial_config: Dict[str, Any]) -> TrpBCleanerConfig:
        """Merge partial configuration, replacing ``positions`` wholesale when provided."""
        if "positions" not in partial_config:
            return super().merge(partial_config)
        without_positions = {k: v for k, v in partial_config.items() if k != "positions"}
        merged = super().merge({**without_positions, "validate_config": False})
        merged.positions = dict(partial_config["positions"])
        merged.validate_config = partial_config.get("validate_config", self.validate_config)
        if merged.validate_config:
            merged.validate()
        return merged


def create_trpb_cleaner(data_path: Union[str, Path], config: Optional[Union[TrpBCleanerConfig, Dict[str, Any], str, Path]] = None) -> Pipeline:
    """Create TrpB dataset cleaning pipeline.

    Parameters
    ----------
    data_path : Union[str, Path]
        File path to a TrpB combinatorial library CSV.
    config : Optional[Union[TrpBCleanerConfig, Dict[str, Any], str, Path]], default=None
        Configuration for the cleaning pipeline. Can be:
        - ``TrpBCleanerConfig`` object
        - Dictionary with configuration parameters (merged with defaults, e.g.
          custom ``positions`` for a 3-site library)
        - Path to JSON configuration file (str or Path)
        - ``None`` (uses default 4-site configuration)

    Returns
    -------
    Pipeline
        The configured cleaning pipeline.

    Raises
    ------
    TypeError
        If ``data_path`` or ``config`` has an invalid type.
    ValueError
        If configuration validation fails.
    """
    if not isinstance(data_path, (str, Path)):
        raise TypeError(f"data_path must be str or Path, got {type(data_path)}")

    if config is None:
        final_config = TrpBCleanerConfig()
    elif isinstance(config, TrpBCleanerConfig):
        final_config = config
    elif isinstance(config, dict):
        final_config = TrpBCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        final_config = TrpBCleanerConfig.from_json(config)
    else:
        raise TypeError(f"config must be TrpBCleanerConfig, dict, str, Path or None, got {type(config)}")

    logger.info(f"TrpB dataset will clean with pipeline: {final_config.pipeline_name}")
    logger.debug(f"Configuration:\n{final_config.get_summary()}")

    try:
        pipeline = create_pipeline(data_path, final_config.pipeline_name)

        pipeline = (
            pipeline.delayed_then(
                read_dataset,
                file_format=None
            )
            .delayed_then(
                standardize_trpb_mutation_dataset,
                positions=final_config.positions
            )
            .delayed_then(
                extract_and_rename_columns,
                column_mapping=final_config.column_mapping,
                required_columns=None
            )
            .delayed_then(
                filter_and_clean_data,
                filters=final_config.filters,
                exclude_patterns=None,
                drop_na_columns=None
            )
            .delayed_then(
                convert_data_types,
                type_conversions=final_config.type_conversions,
                handle_errors="coerce",
                optimize_memory=True,
                use_batch_processing=False,
                chunk_size=10000
            )
            .delayed_then(
                add_columns,
                columns_to_add={"name": "TrpB", "wt_seq": final_config.wt_sequence},
                overwrite=True
            )
            .delayed_then(
                validate_mutations,
                mutation_column=final_config.column_mapping.get("mutation_name", "mutation_name"),
                format_mutations=True,
                mutation_sep=",",
                mutation_type=None,
                alphabet=None,
                cache_results=True,
                offset=0,
                num_workers=final_config.num_workers,
                exclude_patterns=["WT"],
                include_ambiguous=False,
                include_sec_pyl=False,
                reject_redundant=True
            )
            .delayed_then(
                average_labels_by_name,
                name_columns=final_config.column_mapping.get("mutation_name", "mutation_name"),
                label_columns=final_config.label_columns,
                remove_origin_columns=True
            )
            .delayed_then(
                subtract_labels_by_wt,
                name_column="name",
                label_columns=final_config.label_columns,
                mutation_column=final_config.column_mapping.get("mutation_name", "mutation_name"),
                wt_identifier="WT",
                suffix="_minus_wt",
                in_place=True,
                drop_wt_row=True,
                keep_without_wt=False
            )
            .delayed_then(
                apply_mutations_to_sequences,
                sequence_column="wt_seq",
                name_column="name",
                mutation_column=final_config.column_mapping.get("mutation_name", "mutation_name"),
                position_columns=None,
                mutation_sep=",",
                sequence_type="protein",
                mutation_type=None,
                alphabet=None,
                offset=0,
                num_workers=final_config.num_workers,
                include_ambiguous=False,
                include_sec_pyl=False,
                reject_redundant=True,
                mutated_sequence_column="mut_seq"
            )
            .delayed_then(
                convert_to_mutation_dataset_format,
                name_column="name",
                mutation_column=final_config.column_mapping.get("mutation_name", "mutation_name"),
                sequence_column="wt_seq",
                mutated_sequence_column="mut_seq",
                sequence_type="protein",
                label_column=final_config.primary_label_column,
                mutation_set_prefix="set",
                additional_metadata=None,
                offset=0,
                include_ambiguous=False,
                include_sec_pyl=False
            )
        )

        return pipeline

    except Exception as e:
        logger.error(f"Error in creating TrpB cleaning pipeline: {str(e)}")
        raise RuntimeError(f"Error in creating TrpB cleaning pipeline: {str(e)}")


def clean_trpb_dataset(pipeline: Pipeline) -> Tuple[Pipeline, MutationDataset]:
    """Clean TrpB dataset using configurable pipeline.

    Parameters
    ----------
    pipeline : Pipeline
        TrpB dataset cleaning pipeline.

    Returns
    -------
    Tuple[Pipeline, MutationDataset]
        - Pipeline: The executed pipeline.
        - MutationDataset: The cleaned TrpB dataset.
    """
    try:
        pipeline.execute(steps=None)

        trpb_dataset_df, trpb_ref_seq = pipeline.data
        trpb_dataset = MutationDataset.from_dataframe(trpb_dataset_df, trpb_ref_seq, name=None, specific_mutation_type=None)

        logger.info(f"Successfully cleaned TrpB dataset: {len(trpb_dataset_df)} mutations from {len(trpb_ref_seq)} proteins")

        return pipeline, trpb_dataset
    except Exception as e:
        logger.error(f"Error in running TrpB dataset cleaning pipeline: {str(e)}")
        raise RuntimeError(f"Error in running TrpB dataset cleaning pipeline: {str(e)}")
