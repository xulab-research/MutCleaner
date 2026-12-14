# mutcleaner/cleaners/human_domainome_sup4_cleaner.py
from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from ..utils.sequence_io import parse_uniprot_header
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    add_sequences_to_dataset,
    apply_mutations_to_sequences,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    merge_columns,
    read_dataset
)
from .human_domainome_custom_cleaners import (
    extract_domain_sequences,
    process_domain_positions
)

if TYPE_CHECKING:
    from typing import Any, Callable, Dict, List, Optional, Tuple, Union

__all__ = [
    "HumanDomainomeSup4CleanerConfig",
    "create_human_domainome_sup4_cleaner",
    "clean_human_domainome_sup4_dataset",
]


def __dir__() -> List[str]:
    return __all__


# Create module logger
logger = logging.getLogger(__name__)


@dataclass(kw_only=True)
class HumanDomainomeSup4CleanerConfig(BaseCleanerConfig):
    """
    Configuration class for HumanDomainome dataset cleaner - SupplementaryTable4.
    Inherits from BaseCleanerConfig and adds HumanDomainome-specific configuration options.

    Simply run `mutcleaner.download_human_domainome_source_file()` to download the dataset.

    Attributes
    ----------
    sequence_source : Union[Dict[str, str], str, Path]
        Path to the file containing UniProt ID to sequence mapping
    header_parser : Callable[[str], Tuple[str, Dict[str, str]]]
        Parse Header in fasta files and extract relevant information
    column_mapping : Dict[str, str]
        Mapping from source to target column names
    type_conversions : Dict[str, str]
        Data type conversion specifications
    drop_na_columns: List[str]
        List of column names where null values should be dropped
    process_workers : int
        Number of workers for parallel processing
    label_columns : List[str]
        List of score columns to process
    primary_label_column : str
        Primary score column for the dataset
    """

    # Path to sequence dictionary file
    sequence_source: Union[Dict[str, str], str, Path]

    # Header parser function
    header_parser: Callable[[str], Tuple[str, Dict[str, str]]] = parse_uniprot_header

    # Column mapping configuration
    column_mapping: Dict[str, str] = field(
        default_factory=lambda: {
            "uniprot_ID": "name",
            "wt_aa": "wt_aa",
            "mut_aa": "mut_aa",
            "pos": "pos",
            "PFAM_entry": "PFAM_entry",
            "mean_kcalmol_scaled": "label_humanDomainome",
        }
    )

    # Type conversion configuration
    type_conversions: Dict[str, str] = field(default_factory=lambda: {"label_humanDomainome": "float"})

    # columns to perfrom dropping NA
    drop_na_columns: List = field(default_factory=lambda: ["name", "PFAM_entry", "pos", "wt_aa", "mut_aa"])

    # Processing parameters
    process_workers: int = 16

    # Score columns configuration
    label_columns: List[str] = field(default_factory=lambda: ["label_humanDomainome"])
    primary_label_column: str = "label_humanDomainome"

    # Override default pipeline name
    pipeline_name: str = "human_domainome_cleaner"

    def __post_init__(self):
        self.type_conversions.update({"pos": "int", "mut_rel_pos": "int"})
        return super().__post_init__()

    def validate(self) -> None:
        """Validate HumanDomainome-specific configuration parameters

        Raises
        ------
        ValueError
            If configuration is invalid
        """
        # Call parent validation
        super().validate()

        # Validate sequence dictionary path
        if self.sequence_source is not None:
            seq_path = Path(self.sequence_source)
            if not seq_path.exists():
                raise ValueError(f"Sequence dictionary file not found: {self.sequence_source}")

        # Validate score columns
        if not self.label_columns:
            raise ValueError("label_columns cannot be empty")

        if self.primary_label_column not in self.label_columns:
            raise ValueError(f"primary_label_column '{self.primary_label_column}' " f"must be in label_columns {self.label_columns}")

        # Validate column mapping
        required_mappings = set(self.column_mapping.keys())
        missing = required_mappings - set(self.column_mapping.keys())
        if missing:
            raise ValueError(f"Missing required column mappings: {missing}")


def create_human_domainome_sup4_cleaner(data_path: Union[str, Path], sequence_source: Union[Dict[str, str], str, Path], config: Optional[Union[HumanDomainomeSup4CleanerConfig, Dict[str, Any], str, Path]] = None) -> Pipeline:
    """Create HumanDomainome dataset cleaning pipeline - SupplementaryTable4

    Parameters
    ----------
    data_path : Union[str, Path]
        File path to the raw HumanDomainome SupplementaryTable4 dataset
        - File: `SupplementaryTable4.txt` from the article
          'Site-saturation mutagenesis of 500 human protein domains'
    sequence_source : Union[Dict[str, str], str, Path]
        Path to file containing UniProt ID to sequence mapping
    config : Optional[Union[HumanDomainomeSup4CleanerConfig, Dict[str, Any], str, Path]]
        Configuration for the cleaning pipeline. Can be:
        - HumanDomainomeSup4CleanerConfig object
        - Dictionary with configuration parameters (merged with defaults)
        - Path to JSON configuration file (str or Path)
        - None (uses default configuration)

    Returns
    -------
    Pipeline
        The cleaning pipeline

    Raises
    ------
    FileNotFoundError
        If data file or sequence dictionary file not found
    TypeError
        If data_path or config has invalid type
    ValueError
        If configuration validation fails

    Examples
    --------
    Basic usage:

    >>> pipeline = create_human_domainome_sup4_cleaner(
    ...     "human_domainome.csv",
    ...     "uniprot_sequences.fasta"
    ... )
    >>> pipeline, dataset = clean_human_domainome_dataset(pipeline)

    Custom configuration:

    >>> config = {
    ...     "process_workers": 8,
    ...     "type_conversions": {"label_humanDomainome": "float32"}
    ... }
    >>> pipeline = create_human_domainome_sup4_cleaner(
    ...     "human_domainome.csv",
    ...     "sequences.csv",
    ...     config=config
    ... )

    Load configuration from file:

    >>> pipeline = create_human_domainome_sup4_cleaner(
    ...     "data.csv",
    ...     "sequences.fasta",
    ...     config="config.json"
    ... )
    """
    if not isinstance(data_path, (str, Path)):
        raise TypeError(f"data_path must be str or Path, got {type(data_path)}")

    seq_path_obj = Path(sequence_source)
    if not seq_path_obj.exists():
        raise FileNotFoundError(f"Sequence dictionary file does not exist: {sequence_source}")

    # Handle configuration parameter
    if config is None:
        final_config = HumanDomainomeSup4CleanerConfig(sequence_source=sequence_source)
    elif isinstance(config, HumanDomainomeSup4CleanerConfig):
        final_config = config
        # Override sequence_source if not set
        if final_config.sequence_source is None:
            final_config.sequence_source = sequence_source
    elif isinstance(config, dict):
        # Partial configuration - merge with defaults
        default_config = HumanDomainomeSup4CleanerConfig(sequence_source=sequence_source)
        final_config = default_config.merge(config)
    elif isinstance(config, (str, Path)):
        # Load from file
        final_config = HumanDomainomeSup4CleanerConfig.from_json(config)
        # Override sequence_source if not set
        if final_config.sequence_source is None:
            final_config.sequence_source = sequence_source
    else:
        raise TypeError(f"config must be HumanDomainomeSup4CleanerConfig, dict, str, Path or None, " f"got {type(config)}")

    # Log configuration summary
    logger.info(f"HumanDomainome dataset (SupplementaryTable4) will be cleaned with pipeline: {final_config.pipeline_name}")
    logger.debug(f"Configuration:\n{final_config.get_summary()}")

    try:
        # Create pipeline
        pipeline = create_pipeline(data_path, final_config.pipeline_name)

        # Add cleaning steps
        pipeline = (
            pipeline.delayed_then(
                read_dataset,
                file_format="tsv"
            )
            .delayed_then(
                extract_and_rename_columns,
                column_mapping=final_config.column_mapping,
                required_columns=None
            )
            .delayed_then(
                filter_and_clean_data,
                filters=None,
                exclude_patterns=None,
                drop_na_columns=final_config.drop_na_columns
            )
            .delayed_then(
                process_domain_positions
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
                merge_columns,
                columns_to_merge=[
                    final_config.column_mapping.get("uniprot_ID", "uniprot_ID"),
                    "start_pos",
                    "end_pos"
                ],
                new_column_name="protein_mut_id",
                separator="_",
                drop_original=False,
                na_rep=None,
                prefix=None,
                suffix=None,
                custom_formatter=None
            )
            .delayed_then(
                add_sequences_to_dataset,
                sequence_source=final_config.sequence_source,
                name_column=final_config.column_mapping.get("uniprot_ID", "uniprot_ID"),
                sequence_column="sequence",
                header_parser=None
            )
            .delayed_then(
                extract_domain_sequences,
                sequence_column="sequence",
                start_pos_column="start_pos",
                end_pos_column="end_pos",
                num_workers=final_config.process_workers
            )
            .delayed_then(
                apply_mutations_to_sequences,
                sequence_column="sequence",
                name_column=final_config.column_mapping.get("uniprot_ID", "uniprot_ID"),
                mutation_column="mut_info",
                position_columns=None,
                mutation_sep=",",
                mutation_type=None,
                alphabet=None,
                offset=0,
                sequence_type="protein",
                num_workers=final_config.process_workers,
                include_ambiguous=False,
                include_sec_pyl=False,
                reject_redundant=True,
                mutated_sequence_column="mut_seq"
            )
            .delayed_then(
                convert_to_mutation_dataset_format,
                name_column="protein_mut_id",
                mutation_column="mut_info",
                sequence_column="sequence",
                mutated_sequence_column="mut_seq",
                sequence_type="protein",
                label_column=final_config.primary_label_column,
                mutation_set_prefix="set",
                additional_metadata=None,
                offset=0,  # After process_domain_positions, positions are 0-based
                include_ambiguous=False,
                include_sec_pyl=False
            )
        )

        return pipeline

    except Exception as e:
        logger.error(f"Error in creating HumanDomainome cleaning pipeline: {str(e)}")
        raise RuntimeError(f"Error in creating HumanDomainome cleaning pipeline: {str(e)}")


def clean_human_domainome_sup4_dataset(
    pipeline: Pipeline,
) -> Tuple[Pipeline, MutationDataset]:
    """Clean HumanDomainome dataset using configurable pipeline

    Parameters
    ----------
    pipeline : Pipeline
        HumanDomainome dataset cleaning pipeline

    Returns
    -------
    Tuple[Pipeline, MutationDataset]
        - Pipeline: The cleaned pipeline
        - MutationDataset: The cleaned HumanDomainome dataset

    Raises
    ------
    RuntimeError
        If pipeline execution fails
    """
    try:
        # Run pipeline
        pipeline.execute(steps=None)

        # Extract results
        dataset_df, ref_sequences = pipeline.data
        human_domainome_dataset = MutationDataset.from_dataframe(dataset_df, ref_sequences, name=None, specific_mutation_type=None)

        logger.info(f"Successfully cleaned HumanDomainome dataset: " f"{len(dataset_df)} mutations from {len(ref_sequences)} proteins")

        return pipeline, human_domainome_dataset

    except Exception as e:
        logger.error(f"Error in running HumanDomainome cleaning pipeline: {str(e)}")
        raise RuntimeError(f"Error in running HumanDomainome cleaning pipeline: {str(e)}")
