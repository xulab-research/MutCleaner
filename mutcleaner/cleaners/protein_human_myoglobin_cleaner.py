from __future__ import annotations

import pandas as pd
from typing import TYPE_CHECKING
from dataclasses import dataclass, field
from pathlib import Path
import logging

from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    read_dataset,
    extract_and_rename_columns,
    filter_and_clean_data,
    convert_data_types,
    convert_to_mutation_dataset_format,
    add_columns,
    average_labels_by_name,
    validate_mutations,
    apply_mutations_to_sequences,
)
from .protein_human_myoglobin_custom_cleaners import convert_codon_to_amino_acid

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline

if TYPE_CHECKING:
    from typing import Any, Callable, Dict, List, Optional, Tuple, Union

__all__ = [
    "ProteinHumanMyoglobinCleanerConfig",
    "create_protein_human_myoglobin_cleaner",
    "clean_protein_human_myoglobin_dataset",
]


def __dir__() -> List[str]:
    return __all__


# Create module logger
logger = logging.getLogger(__name__)


@dataclass
class ProteinHumanMyoglobinCleanerConfig(BaseCleanerConfig):
    """
    Configuration class for Protein human Myoglobin dataset cleaner.
    Inherits from BaseCleanerConfig and adds hMb-specific configuration options.

    Simply run `mutcleaner.download_protein_human_myoglobin_source_file()` to download the dataset.

    Alternatively, the raw hMb file can be obtained from:

    - Hugging Face: https://huggingface.co/datasets/xulab-research/MutCleaner/blob/main/Protein_Human_Myoglobin_Epistasis_Dataset/Protein_Human_Myoglobin_Epistasis_Dataset.csv

    Attributes
    ----------
    column_mapping : Dict[str, str]
        Mapping from source to target column names
    filters : Dict[str, Callable]
        Filter conditions for data cleaning
    type_conversions : Dict[str, str]
        Data type conversion specifications
    validate_mut_workers : int
        Number of workers for mutation validation, set to -1 to use all available CPUs
    process_workers : int
        Number of workers for parallel processing
    label_columns : List[str]
        List of score columns to process
    primary_label_column : str
        Primary score column for the dataset
    """

    # Column mapping configuration
    column_mapping: Dict[str, str] = field(
        default_factory=lambda: {
            "COD": "codon_mutations",
            "fitness": "label",
        }
    )

    # Data filtering configuration
    filters: Dict[str, Callable] = field(default_factory=lambda: {"label": lambda s: pd.to_numeric(s, errors="coerce").notna()})

    # Type conversion configuration
    type_conversions: Dict[str, str] = field(default_factory=lambda: {"label": "float"})

    # obtained from the article
    wt_sequence = "MGLSDGEWQLVLNVWGKVEADIPGHGQEVLIRLFKGHPETLEKFDKFKHLKSEDEMKASEDLKKHGATVLTALGGILKKKGHHEAEIKPLAQSHATKHKIPVKYLEFISECIIQVLQSKHPGDFGADAQGAMNKALELFRKDMASNYKELGFQG"

    # Mutation validation parameters
    validate_mut_workers: int = 16

    # Processing parameters
    process_workers: int = 16

    # Score columns configuration
    label_columns: List[str] = field(default_factory=lambda: ["label"])
    primary_label_column: str = "label"

    # Override default pipeline name
    pipeline_name: str = "hMb Cleaning Pipeline"

    def validate(self) -> None:
        """Validate hMb-specific configuration parameters

        Raises
        ------
        ValueError
            If configuration is invalid
        """
        # Call parent validation
        super().validate()

        # Validate score columns
        if not self.label_columns:
            raise ValueError("label_columns cannot be empty")

        if self.primary_label_column not in self.label_columns:
            raise ValueError(f"primary_label_column '{self.primary_label_column}' must be in label_columns {self.label_columns}")

        # Validate column mapping
        required_mappings = {"COD", "fitness"}
        missing = required_mappings - set(self.column_mapping.keys())
        if missing:
            raise ValueError(f"Missing required column mappings: {missing}")


def create_protein_human_myoglobin_cleaner(data_path: Union[str, Path], config: Optional[Union[ProteinHumanMyoglobinCleanerConfig, Dict[str, Any], str, Path]] = None) -> Pipeline:
    """Create protein human myoglobin dataset cleaning pipeline

    Parameters
    ----------
    data_path : Union[str, Path]
        File path to the raw protein human myoglobin dataset.
    config : Optional[Union[ProteinHumanMyoglobinCleanerConfig, Dict[str, Any], str, Path]]
        Configuration for the cleaning pipeline. Can be:
        - ProteinHumanMyoglobinCleanerConfig object
        - Dictionary with configuration parameters (merged with defaults)
        - Path to JSON configuration file (str or Path)
        - None (uses default configuration)

    Returns
    -------
    Pipeline
        Pipeline: The cleaning pipeline used

    Raises
    ------
    TypeError
        If data_path or config has invalid type
    ValueError
        If configuration validation fails
    """
    if not isinstance(data_path, (str, Path)):
        raise TypeError(f"data_path must be str or Path, got {type(data_path)}")

    # Handle configuration parameter
    if config is None:
        final_config = ProteinHumanMyoglobinCleanerConfig()
    elif isinstance(config, ProteinHumanMyoglobinCleanerConfig):
        final_config = config
    elif isinstance(config, dict):
        # Partial configuration - merge with defaults
        default_config = ProteinHumanMyoglobinCleanerConfig()
        final_config = default_config.merge(config)
    elif isinstance(config, (str, Path)):
        # Load from file
        final_config = ProteinHumanMyoglobinCleanerConfig.from_json(config)
    else:
        raise TypeError(f"config must be ProteinHumanMyoglobinCleanerConfig, dict, str, Path or None, got {type(config)}")

    # Log configuration summary
    logger.info(f"Human myoglobin dataset will be cleaned with pipeline: {final_config.pipeline_name}")
    logger.debug(f"Configuration:\n{final_config.get_summary()}")

    try:
        # Create cleaning pipeline
        pipeline = create_pipeline(data_path, final_config.pipeline_name)

        # Add cleaning steps
        pipeline = (
            pipeline.delayed_then(
                read_dataset,
                file_format="csv"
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
                columns_to_add={
                    "name": "hMb",
                    "wt_seq": final_config.wt_sequence
                },
                overwrite=True
            )
            .delayed_then(
                convert_codon_to_amino_acid,
                codon_column="codon_mutations",
                amino_acid_column="mut_info",
                seq_type="DNA",
                strict=True,
                drop_codon_column=True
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
                offset=1,
                num_workers=final_config.validate_mut_workers,
                include_ambiguous=False,
                include_sec_pyl=False,
                reject_redundant=True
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
                offset=0,
                num_workers=final_config.process_workers,
                include_ambiguous=False,
                include_sec_pyl=False,
                reject_redundant=True,
                mutated_sequence_column="mut_seq"
            )
            .delayed_then(
                average_labels_by_name,
                name_columns="mut_info",
                label_columns=final_config.primary_label_column,
                remove_origin_columns=True
            )
            .delayed_then(
                convert_to_mutation_dataset_format,
                name_column="name",
                mutation_column="mut_info",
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
        logger.error(f"Error in creating human myoglobin cleaning pipeline: {str(e)}")
        raise RuntimeError(f"Error in creating human myoglobin cleaning pipeline: {str(e)}")


def clean_protein_human_myoglobin_dataset(
    pipeline: Pipeline,
) -> Tuple[Pipeline, MutationDataset]:
    """Clean protein human myoglobin dataset using configurable pipeline

    Parameters
    ----------
    pipeline : Pipeline
        Protein Human myoglobin dataset cleaning pipeline

    Returns
    -------
    Tuple[Pipeline, MutationDataset]
        - Pipeline: The cleaned pipeline
        - MutationDataset: The cleaned human myoglobin dataset

    Examples
    --------
    Use default configuration:

    >>> pipeline = create_protein_human_myoglobin_cleaner(df)  # df is raw human myoglobin dataset file

    Use partial configuration:

    >>> pipeline = create_protein_human_myoglobin_cleaner(df, config={
    ...     "validate_mut_workers": 8,
    ... })

    Load configuration from file:

    >>> pipeline = create_protein_human_myoglobin_cleaner(df, config="config.json")
    >>> pipeline, dataset = clean_protein_human_myoglobin_dataset(pipeline)
    """
    try:
        # Run pipeline
        pipeline.execute(steps=None)

        # Extract results
        human_myoglobin_dataset_df, human_myoglobin_ref_seq = pipeline.data
        human_myoglobin_dataset = MutationDataset.from_dataframe(human_myoglobin_dataset_df, human_myoglobin_ref_seq, name=None, specific_mutation_type=None)

        logger.info(f"Successfully cleaned human myoglobin dataset: {len(human_myoglobin_dataset_df)} mutations from {len(human_myoglobin_ref_seq)} proteins")

        return pipeline, human_myoglobin_dataset
    except Exception as e:
        logger.error(f"Error in running human myoglobin dataset cleaning pipeline: {str(e)}")
        raise RuntimeError(f"Error in running human myoglobin dataset cleaning pipeline: {str(e)}")
