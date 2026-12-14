# mutcleaner/cleaners/mgnify_ddg_cleaner.py
from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    aggregate_labels_by_name,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    infer_mutations_from_sequences,
    read_dataset
)

if TYPE_CHECKING:
    from typing import Any, Dict, List, Literal, Optional, Tuple, Union

__all__ = [
    "MGnifyddGCleanerConfig",
    "create_mgnify_ddg_cleaner",
    "clean_mgnify_ddg_dataset",
]


def __dir__() -> List[str]:
    return __all__


logger = logging.getLogger(__name__)


@dataclass
class MGnifyddGCleanerConfig(BaseCleanerConfig):
    """
    Configuration class for MGnify protein stability dataset cleaner.
    Inherits from BaseCleanerConfig and adds MGnify-specific configuration options.

    This configuration is specifically optimized for the MGnify cluster-subset
    schema which pre-calculates ddG values from sequence pairs without extra
    environmental columns (such as pH or temperature).

    Attributes
    ----------
    column_mapping : Dict[str, str]
        Mapping from source columns to MutCleaner standard columns.
        Default targets are: 'WT_name' -> 'name', 'wt_seq' -> 'wt_seq',
        'mut_seq' -> 'mut_seq', 'ddG' -> 'label'.
    type_conversions : Dict[str, str]
        Data type conversion specifications. Default forces 'label' to 'float32'.
    infer_mut_workers : int
        Number of parallel workers used for mutation inference. Set to -1 to use all CPUs.
    aggregation_strategy : Literal["mean", "first", "nearest"]
        Strategy to aggregate labels sharing identical mutation keys. Defaults to "mean".
    nearest_by : List[Tuple[str, float]]
        Keep mutation by distance metrics. Unused for pure computational subsets.
    label_columns : List[str]
        List of score/label columns to process.
    primary_label_column : str
        Primary score column for the dataset package.
    """

    column_mapping: Dict[str, str] = field(
        default_factory=lambda: {
            "WT_name": "name",
            "wt_seq": "wt_seq",
            "mut_seq": "mut_seq",
            "ddG": "label",
        }
    )

    type_conversions: Dict[str, str] = field(default_factory=lambda: {"label": "float32"})

    infer_mut_workers: int = 16

    aggregation_strategy: Literal["mean", "first", "nearest"] = "mean"
    nearest_by: List[Tuple[str, float]] = field(default_factory=list)

    label_columns: List[str] = field(default_factory=lambda: ["label"])
    primary_label_column: str = "label"

    pipeline_name: str = "MGnify-ddG"

    def __post_init__(self):
        self.nearest_by = [(str(col), float(target)) for col, target in self.nearest_by]

    def validate(self) -> None:
        """
        Validate MGnify-specific configuration parameters.

        Raises
        ------
        ValueError
            If label columns are misconfigured or required mappings are missing.
        """
        super().validate()

        if not self.label_columns:
            raise ValueError("label_columns cannot be empty")

        if self.primary_label_column not in self.label_columns:
            raise ValueError(f"primary_label_column '{self.primary_label_column}' " f"must be contained in label_columns {self.label_columns}")

        required_mappings = {"name", "wt_seq", "mut_seq", "label"}
        missing = required_mappings - set(self.column_mapping.values())
        if missing:
            raise ValueError(f"Missing required target column mappings inside column_mapping: {missing}")


def create_mgnify_ddg_cleaner(data_path: Union[str, Path], config: Optional[Union[MGnifyddGCleanerConfig, Dict[str, Any], str, Path]] = None) -> Pipeline:
    """
    Create MGnify protein stability dataset cleaning pipeline.

    This function pieces together modular basic cleaners to standardize the MGnify
    subsets into regularized training matrices for deep learning architectures.

    Parameters
    ----------
    data_path : Union[str, Path]
        File path to the raw MGnify_ddG_Dataset.csv file.
    config : Optional[Union[MGnifyddGCleanerConfig, Dict[str, Any], str, Path]]
        Configuration instance, parameter dictionary, or path to a JSON config.

    Returns
    -------
    Pipeline
        The constructed cleaning pipeline instance populated with delayed steps.
    """
    if not isinstance(data_path, (str, Path)):
        raise TypeError(f"data_path must be str or Path, got {type(data_path)}")

    if config is None:
        final_config = MGnifyddGCleanerConfig()
    elif isinstance(config, MGnifyddGCleanerConfig):
        final_config = config
    elif isinstance(config, dict):
        default_config = MGnifyddGCleanerConfig()
        final_config = default_config.merge(config)
    elif isinstance(config, (str, Path)):
        final_config = MGnifyddGCleanerConfig.from_json(config)
    else:
        raise TypeError(f"config must be MGnifyddGCleanerConfig, dict, str, Path or None, got {type(config)}")

    logger.info(f"MGnify_ddG dataset will be cleaned with pipeline: {final_config.pipeline_name}")
    logger.debug(f"Configuration summary:\n{final_config.get_summary()}")

    try:
        pipeline = create_pipeline(data_path, final_config.pipeline_name)
        pipeline = (
            pipeline.delayed_then(
                read_dataset,
                file_format=None
            )
            .delayed_then(
                extract_and_rename_columns,
                column_mapping=final_config.column_mapping,
                required_columns=None
            )
            .delayed_then(
                infer_mutations_from_sequences,
                wt_sequence_column=final_config.column_mapping.get("wt_seq", "wt_seq"),
                mut_sequence_column=final_config.column_mapping.get("mut_seq", "mut_seq"),
                mutation_sep=",",
                sequence_type="protein",
                num_workers=final_config.infer_mut_workers,
                alphabet=None,
                include_ambiguous=False,
                include_sec_pyl=False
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
                aggregate_labels_by_name,
                name_columns=[
                    final_config.column_mapping.get("name", "name"),
                    "inferred_mutations"
                ],
                label_columns=final_config.label_columns,
                remove_origin_columns=True,
                strategy=final_config.aggregation_strategy,
                nearest_by=final_config.nearest_by,
                nearest_weights=None,
                output_suffix=None
            )
            .delayed_then(
                convert_to_mutation_dataset_format,
                name_column=final_config.column_mapping.get("name", "name"),
                mutation_column="inferred_mutations",
                sequence_column=final_config.column_mapping.get("wt_seq", "wt_seq"),
                mutated_sequence_column=final_config.column_mapping.get("mut_seq", "mut_seq"),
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
        logger.error(f"Failed to initialize MGnify-ddG cleaning pipeline: {str(e)}")
        raise RuntimeError(f"Failed to initialize MGnify-ddG cleaning pipeline: {str(e)}")


def clean_mgnify_ddg_dataset(
    pipeline: Pipeline,
) -> Tuple[Pipeline, MutationDataset]:
    """
    Execute the MGnify_ddG dataset cleaning pipeline and package into a MutationDataset.

    Parameters
    ----------
    pipeline : Pipeline
        The pre-constructed MGnify_ddG dataset cleaning pipeline.

    Returns
    -------
    Tuple[Pipeline, MutationDataset]
        - pipeline: The executed pipeline instance.
        - mgnify_ddg_dataset: Standardized MutationDataset object containing data.csv,
          wt.fasta, and metadata.json.
    """
    try:
        pipeline.execute(steps=None)
        formatted_df, ref_dict = pipeline.data

        mgnify_dataset = MutationDataset.from_dataframe(formatted_df, reference_sequences=ref_dict, name=None, specific_mutation_type=None)

        logger.info(f"Successfully executed MGnify-ddG pipeline: {len(formatted_df)} mutations across {len(ref_dict)} unique proteins.")

        return pipeline, mgnify_dataset

    except Exception as e:
        logger.error(f"Error encountered during MGnify-ddG pipeline execution: {str(e)}")
        raise RuntimeError(f"Error encountered during MGnify-ddG pipeline execution: {str(e)}")
