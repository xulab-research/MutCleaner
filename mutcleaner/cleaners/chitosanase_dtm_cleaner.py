# mutcleaner/cleaners/chitosanase_dtm_cleaner.py
from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    add_columns,
    apply_mutations_to_sequences,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    subtract_labels_by_wt,
)
from .chitosanase_dtm_custom_cleaners import parse_chitosanase_raw_file
from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline

if TYPE_CHECKING:
    from typing import Any, Dict, List, Optional, Tuple, Union

__all__ = [
    "ChitosanasedTmCleanerConfig",
    "create_chitosanase_dtm_cleaner",
    "clean_chitosanase_dtm_dataset",
]


def __dir__() -> List[str]:
    return __all__


# Create module logger
logger = logging.getLogger(__name__)


@dataclass
class ChitosanasedTmCleanerConfig(BaseCleanerConfig):
    """Configuration for the Chitosanase_dTm cleaning pipeline.

    Holds dataset-specific defaults for the Chitosanase pipeline. The
    pipeline expects each raw input file to contain a CSV block followed by
    a WT sequence separated by ``wt_separator``.

    Attributes
    ----------
    infer_mut_workers : int
        Number of workers used when inferring/applying mutations (default 16).
    pipeline_name : str
        Human-readable pipeline name used in logs and artifacts.
    wt_separator : str
        Token that separates CSV block and WT sequence in raw files.
    column_mapping : Dict[str, str]
        Mapping from raw Chitosanase columns to pipeline column names.
    columns_to_add : Dict[str, Any]
        Constant columns to attach during preprocessing.
    """

    infer_mut_workers: int = 16
    pipeline_name: str = "Chitosanase_dTm"
    wt_separator: str = '">wt'
    column_mapping: dict[str, str] = field(
        default_factory=lambda: {
            "aa_mut": "mut_info",
            "Tm": "label",
            "wt_seq": "sequence",
        }
    )
    columns_to_add: dict[str, Any] = field(
        default_factory=lambda: {
            "name": "Chitosanase",
        }
    )

    def validate(self) -> None:
        super().validate()


def create_chitosanase_dtm_cleaner(data_path: Union[str, Path], config: Optional[Union[ChitosanasedTmCleanerConfig, Dict[str, Any], str, Path]] = None) -> Pipeline:
    """Create a configured Pipeline for cleaning Chitosanase_dTm raw files.

    Parameters
    ----------
    data_path : Union[str, Path]
        Path to a raw Chitosanase_dTm input file. Raw files must contain a CSV
        block followed by the WT sequence separated by ``wt_separator``.
    config : Optional[Union[ChitosanasedTmCleanerConfig, Dict[str, Any], str, Path]]
        Pipeline configuration. Accepts a `ChitosanasedTmCleanerConfig` instance,
        a dict of overrides merged with defaults, or a path to a JSON
        configuration file.

    Returns
    -------
    Pipeline
        A :class:`Pipeline` instance ready for execution via
        ``pipeline.execute()``.

    Examples
    --------
    >>> pipeline = create_chitosanase_dtm_cleaner("/path/to/Chitosanase_dTm_Dataset.csv")
    >>> pipeline.execute()
    """
    if not isinstance(data_path, (str, Path)):
        raise TypeError(f"data_path must be str or Path, got {type(data_path)}")

    # Handle config
    if config is None:
        final_config = ChitosanasedTmCleanerConfig()
    elif isinstance(config, ChitosanasedTmCleanerConfig):
        final_config = config
    elif isinstance(config, dict):
        final_config = ChitosanasedTmCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        final_config = ChitosanasedTmCleanerConfig.from_json(config)
    else:
        raise TypeError(f"config has invalid type: {type(config)}")

    try:
        pipeline = create_pipeline(data_path, final_config.pipeline_name)
        mutation_column = final_config.column_mapping.get("aa_mut", "aa_mut")
        label_column = final_config.column_mapping.get("Tm", "Tm")
        sequence_column = final_config.column_mapping.get("wt_seq", "wt_seq")

        # Add cleaning steps
        pipeline = (
            pipeline.delayed_then(
                parse_chitosanase_raw_file,
                wt_separator=final_config.wt_separator
            )
            .delayed_then(
                filter_and_clean_data,
                filters=None,
                exclude_patterns=None,
                drop_na_columns=["Tm"]
            )
            .delayed_then(
                convert_data_types,
                type_conversions={"Tm": np.float32},
                handle_errors="coerce",
                optimize_memory=True,
                use_batch_processing=False,
                chunk_size=10000
            )
            .delayed_then(
                extract_and_rename_columns,
                column_mapping={
                    "aa_mut": mutation_column,
                    "Tm": label_column,
                    "wt_seq": sequence_column
                },
                required_columns=None
            )
            .delayed_then(
                add_columns,
                columns_to_add=final_config.columns_to_add,
                overwrite=True
            )
            .delayed_then(
                subtract_labels_by_wt,
                name_column="name",
                label_columns=label_column,
                mutation_column=mutation_column,
                wt_identifier="WT",
                suffix="_minus_wt",
                in_place=True,
                drop_wt_row=True,
                keep_without_wt=False
            )
            .delayed_then(
                apply_mutations_to_sequences,
                sequence_column=sequence_column,
                name_column="name",
                mutation_column=mutation_column,
                position_columns=None,
                mutation_sep=",",
                sequence_type="protein",
                mutation_type=None,
                alphabet=None,
                offset=1,
                num_workers=final_config.infer_mut_workers,
                include_ambiguous=False,
                include_sec_pyl=False,
                reject_redundant=True,
                mutated_sequence_column="mut_seq"
            )
            .delayed_then(
                convert_to_mutation_dataset_format,
                name_column="name",
                mutation_column=mutation_column,
                sequence_column=sequence_column,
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
    except Exception as e:
        logger.error(f"Error in creating Chitosanase_dTm cleaning pipeline: {str(e)}")
        raise RuntimeError(f"Error in creating Chitosanase_dTm cleaning pipeline: {str(e)}")


def clean_chitosanase_dtm_dataset(
    pipeline: Pipeline,
) -> Tuple[Pipeline, MutationDataset]:
    """Run the Chitosanase_dtm pipeline and return the formatted dataset.

    Executes the provided :class:`Pipeline`, converts the pipeline output
    into a :class:`MutationDataset`, and returns both the executed pipeline
    and the dataset. Pipeline artifacts and diagnostics may be saved with
    ``pipeline.save_artifacts(path)`` by the caller.

    Parameters
    ----------
    pipeline : Pipeline
        The configured Chitosanase cleaning pipeline to execute.

    Returns
    -------
    Tuple[Pipeline, MutationDataset]
        - The executed :class:`Pipeline`.
        - The resulting :class:`MutationDataset` built from the formatted
          DataFrame emitted by the pipeline.

    Examples
    --------
    >>> pipeline = create_chitosanase_dtm_cleaner("/path/to/file.csv")
    >>> pipeline, dataset = clean_chitosanase_dtm_dataset(pipeline)
    """
    try:
        pipeline.execute(steps=None)

        formatted_df, ref_dict = pipeline.data
        chitosanase_dataset = MutationDataset.from_dataframe(formatted_df, reference_sequences=ref_dict, name=None, specific_mutation_type=None)

        logger.info(f"Successfully cleaned Chitosanase_dtm dataset: {len(formatted_df)} mutations from {len(ref_dict)} proteins")
        return pipeline, chitosanase_dataset
    except Exception as e:
        logger.error(f"Error in running Chitosanase_dtm cleaning pipeline: {str(e)}")
        raise RuntimeError(f"Error in running Chitosanase_dtm cleaning pipeline: {str(e)}")
