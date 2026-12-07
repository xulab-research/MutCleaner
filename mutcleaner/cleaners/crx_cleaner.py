"""Clean CRX transcriptional activity scores from Shepherdson et al."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from ..core.dataset import MutationDataset
from ..core.mutation import AminoAcidMutation
from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    add_columns,
    apply_mutations_to_sequences,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    merge_columns,
    read_dataset,
    validate_mutations
)

__all__ = ["CRXCleanerConfig", "create_crx_cleaner", "clean_crx_dataset"]


@dataclass
class CRXCleanerConfig(BaseCleanerConfig):
    """Configure the CRX cleaning pipeline.

    Attributes
    ----------
    merge_columns : list of str
        Source columns merged into ``mut_info`` (default: ``var_ref``,
        ``var_pos``, and ``var_alt``).
    columns_to_add : dict of str to str
        Constant columns added to the table, providing the protein name and
        canonical 299-residue human CRX wild-type sequence (UniProt ``O43186``).
    column_mapping : dict of str to str
        Mapping from intermediate columns (``mut_info``, ``name``,
        ``wt_sequence``, and ``normalized_activity_score_mean``) to
        standardized pipeline column names.
    num_workers : int
        Number of parallel workers for mutation validation and sequence
        generation.
    pipeline_name : str
        Name used in pipeline logs.
    """

    # Columns merged into mut_info
    merge_columns: list[str] = field(default_factory=lambda: ["var_ref", "var_pos", "var_alt"])

    # Constant protein name and canonical UniProt O43186 wild-type sequence (299 aa)
    columns_to_add: dict[str, str] = field(default_factory=lambda: {
        "name": "CRX",
        "wt_sequence": "MMAYMNPGPHYSVNALALSGPSVDLMHQAVPYPSAPRKQRRERTTFTRSQLEELEALFAKTQYPDVYAREEVALKINLPESRVQVWFKNRRAKCRQQRQQQKQQQQPPGGQAKARPAKRKAGTSPRPSTDVCPDPLGISDSYSPPLPGPSGSPTTAVATVSIWSPASESPLPEAQRAGLVASGPSLTSAPYAMTYAPASAFCSSPSAYGSPSSYFSGLDPYLSPMVPQLGGPALSPLSGPSVGPSLAQSPTSLSGQSYGAYSPVDSLEFKDPTGTWKFTYNPMDPLDYKDQSAWKFQIL"
    })

    # Column mapping configuration
    column_mapping: dict[str, str] = field(default_factory=lambda: {
        "mut_info": "mut_info",
        "name": "name",
        "wt_sequence": "wt_sequence",
        "normalized_activity_score_mean": "label"
    })

    # Override default pipeline name
    pipeline_name: str = "CRX Pipeline"

    def validate(self) -> None:
        """Validate the CRX cleaner configuration and inherited settings.

        Raises
        ------
        ValueError
            If merge columns, constant columns, or column mappings are missing,
            empty, duplicated, or collide with internally created columns.
        """
        super().validate()
        if not self.merge_columns or not all(isinstance(col, str) and col.strip() for col in self.merge_columns):
            raise ValueError("CRX merge_columns must be a non-empty list of column names")
        if not {"name", "wt_sequence"}.issubset(self.columns_to_add):
            raise ValueError("CRX columns_to_add must define name and wt_sequence")
        if not all(isinstance(value, str) and value.strip() for value in self.columns_to_add.values()):
            raise ValueError("CRX columns_to_add values must be non-empty strings")
        if self.column_mapping.keys() != {"mut_info", "name", "wt_sequence", "normalized_activity_score_mean"}:
            raise ValueError("CRX column_mapping must define mut_info, name, wt_sequence, and normalized_activity_score_mean")
        names = set(self.column_mapping.values())
        if not all(isinstance(value, str) and value.strip() for value in names):
            raise ValueError("CRX output column names must be non-empty strings")
        if len(names) != 4 or names.intersection({"mut_seq", "error_message"}):
            raise ValueError("CRX output column names must be distinct from each other and from columns created by the pipeline")


def create_crx_cleaner(dataset_or_path: pd.DataFrame | str | Path, config: CRXCleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Build the CRX dataset cleaning pipeline.

    Parameters
    ----------
    dataset_or_path : pandas.DataFrame, str or Path
        Raw Supplemental Table S3 DataFrame or path to the Excel/CSV file
        containing ``var_ref``, ``var_pos``, ``var_alt``, and
        ``normalized_activity_score_mean``.
    config : CRXCleanerConfig, dict, str, Path or None
        Configuration instance, partial settings dictionary, JSON path, or
        ``None`` to use default settings.

    Returns
    -------
    Pipeline
        Configured delayed pipeline whose final step produces the formatted
        mutation DataFrame and wild-type reference sequence dictionary.
    """
    if config is None:
        final_config = CRXCleanerConfig()
    elif isinstance(config, CRXCleanerConfig):
        final_config = config
    elif isinstance(config, dict):
        final_config = CRXCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        final_config = CRXCleanerConfig.from_json(config)
    else:
        raise TypeError("config must be a CRXCleanerConfig, dict, JSON path or None")

    columns = final_config.column_mapping
    pipeline = create_pipeline(dataset_or_path, final_config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(
            read_dataset,
            file_format=None,
            header=1,
            usecols=[*final_config.merge_columns, "normalized_activity_score_mean"]
        )
    elif not isinstance(dataset_or_path, pd.DataFrame):
        raise TypeError("dataset_or_path must be a DataFrame or file path")

    pipeline = (
        pipeline.delayed_then(
            merge_columns,
            columns_to_merge=final_config.merge_columns,
            new_column_name="mut_info",
            separator="",
            drop_original=False,
            na_rep=None,
            prefix=None,
            suffix=None,
            custom_formatter=None
        )
        .delayed_then(
            add_columns,
            columns_to_add=final_config.columns_to_add,
            overwrite=True
        )
        .delayed_then(
            extract_and_rename_columns,
            column_mapping=columns,
            required_columns=None
        )
        .delayed_then(
            validate_mutations,
            mutation_column=columns["mut_info"],
            format_mutations=True,
            mutation_sep=",",
            mutation_type=AminoAcidMutation,
            alphabet=None,
            exclude_patterns=None,
            cache_results=True,
            num_workers=final_config.num_workers,
            offset=1,
            include_ambiguous=False,
            include_sec_pyl=False,
            reject_redundant=True
        )
        .delayed_then(
            apply_mutations_to_sequences,
            sequence_column=columns["wt_sequence"],
            name_column=columns["name"],
            mutation_column=columns["mut_info"],
            position_columns=None,
            mutation_sep=",",
            sequence_type="protein",
            mutation_type=AminoAcidMutation,
            alphabet=None,
            num_workers=final_config.num_workers,
            offset=0,
            include_ambiguous=False,
            include_sec_pyl=False,
            reject_redundant=True,
            mutated_sequence_column="mut_seq"
        )
        .delayed_then(
            convert_to_mutation_dataset_format,
            name_column=columns["name"],
            mutation_column=columns["mut_info"],
            sequence_column=columns["wt_sequence"],
            mutated_sequence_column="mut_seq",
            sequence_type="protein",
            label_column=columns["normalized_activity_score_mean"],
            mutation_set_prefix="set",
            additional_metadata=None,
            offset=0,
            include_ambiguous=False,
            include_sec_pyl=False
        )
    )

    return pipeline


def clean_crx_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the CRX cleaning pipeline and package the cleaned dataset.

    Parameters
    ----------
    pipeline : Pipeline
        Pipeline returned by ``create_crx_cleaner``.

    Returns
    -------
    tuple of Pipeline and MutationDataset
        Executed pipeline and resulting :class:`MutationDataset`.
    """
    pipeline.execute(steps=None)
    mutations, references = pipeline.data
    dataset = MutationDataset.from_dataframe(mutations, references, name="CRX", specific_mutation_type=None)
    return pipeline, dataset
