"""Clean Beltran et al. Src MoCHI-inferred free-energy weights."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from .. import __version__
from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    add_columns,
    apply_mutations_to_sequences,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    read_dataset,
    remap_mutation_positions_by_name,
    validate_mutations
)

__all__ = ["SrcMoCHICleanerConfig", "create_src_mochi_cleaner", "clean_src_mochi_dataset"]


def __dir__() -> list[str]:
    return __all__


@dataclass
class SrcMoCHICleanerConfig(BaseCleanerConfig):
    """Settings for the Src MoCHI free-energy cleaning pipeline.

    Attributes
    ----------
    construct : str
        Experimental c-Src construct matching the input weights file
        (``"FL"`` for full-length residues 1-536 or ``"KD"`` for kinase domain
        residues D261-L536).
    reference_ids : dict of str to str
        Reference sequence identifier for each construct.
    reference_sequences : dict of str to str
        Canonical human c-Src (UniProt ``P12931``) reference sequences for
        ``FL`` (residues 1-536, 536 aa) and ``KD`` (residues D261-L536,
        276 aa).
    column_mapping : dict of str to str
        Mapping from source MoCHI weight columns (``id``, ``mean_kcal/mol``,
        ``trait_name``) to standardized pipeline column names.
    type_conversions : dict of str to Any
        Data type conversion specifications for standardized columns.
    filters : dict of str to Callable
        Filter conditions retaining non-wild-type variants with finite numeric
        free-energy changes.
    exclude_patterns : dict of str to str
        Regex patterns excluded from standardized columns (stop codons by
        default).
    drop_na_columns : list of str
        Columns required to be non-null before position remapping.
    pipeline_name : str
        Name of the cleaning pipeline in execution logs.
    num_workers : int
        Number of parallel workers for mutation validation and sequence
        reconstruction.
    """

    # Experimental construct ("FL" or "KD")
    construct: str = "FL"

    # Reference identifiers per construct
    reference_ids: dict[str, str] = field(default_factory=lambda: {
        "FL": "c-Src_full_length_UNIPROT_P12931",
        "KD": "c-Src_KD_D261_L536_UNIPROT_P12931"
    })

    # Canonical UniProt P12931 wild-type sequences for FL (1-536) and KD (D261-L536)
    reference_sequences: dict[str, str] = field(default_factory=lambda: {
        "FL": (
            "MGSNKSKPKDASQRRRSLEPAENVHGAGGGAFPASQTPSKPASADGHRGPSAAFAPAAAE"
            "PKLFGGFNSSDTVTSPQRAGPLAGGVTTFVALYDYESRTETDLSFKKGERLQIVNNTEGD"
            "WWLAHSLSTGQTGYIPSNYVAPSDSIQAEEWYFGKITRRESERLLLNAENPRGTFLVRES"
            "ETTKGAYCLSVSDFDNAKGLNVKHYKIRKLDSGGFYITSRTQFNSLQQLVAYYSKHADGL"
            "CHRLTTVCPTSKPQTQGLAKDAWEIPRESLRLEVKLGQGCFGEVWMGTWNGTTRVAIKTL"
            "KPGTMSPEAFLQEAQVMKKLRHEKLVQLYAVVSEEPIYIVTEYMSKGSLLDFLKGETGKY"
            "LRLPQLVDMAAQIASGMAYVERMNYVHRDLRAANILVGENLVCKVADFGLARLIEDNEYT"
            "ARQGAKFPIKWTAPEAALYGRFTIKSDVWSFGILLTELTTKGRVPYPGMVNREVLDQVER"
            "GYRMPCPPECPESLHDLMCQCWRKEPEERPTFEYLQAFLEDYFTSTEPQYQPGENL"
        ),
        "KD": (
            "DAWEIPRESLRLEVKLGQGCFGEVWMGTWNGTTRVAIKTL"
            "KPGTMSPEAFLQEAQVMKKLRHEKLVQLYAVVSEEPIYIVTEYMSKGSLLDFLKGETGKY"
            "LRLPQLVDMAAQIASGMAYVERMNYVHRDLRAANILVGENLVCKVADFGLARLIEDNEYT"
            "ARQGAKFPIKWTAPEAALYGRFTIKSDVWSFGILLTELTTKGRVPYPGMVNREVLDQVER"
            "GYRMPCPPECPESLHDLMCQCWRKEPEERPTFEYLQAFLEDYFTSTEPQYQPGENL"
        )
    })

    # Column mapping configuration
    column_mapping: dict[str, str] = field(default_factory=lambda: {
        "id": "mut_info",
        "mean_kcal/mol": "label",
        "trait_name": "trait_name"
    })

    # Type conversion configuration
    type_conversions: dict[str, Any] = field(default_factory=lambda: {"label": float})

    # Data filtering configuration
    filters: dict[str, Callable[[pd.Series], pd.Series]] = field(default_factory=lambda: {
        "label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither"),
        "mut_info": lambda annotations: annotations.str.upper().ne("WT")
    })

    # Pattern exclusion configuration
    exclude_patterns: dict[str, str] = field(default_factory=lambda: {"mut_info": r"\*"})

    # Columns required to be non-null
    drop_na_columns: list[str] = field(default_factory=lambda: ["mut_info"])

    # Pipeline name
    pipeline_name: str = "Src-SciAdv2026"

    # Worker count for validation and sequence reconstruction
    num_workers: int = 1

    @property
    def columns_to_add(self) -> dict[str, str]:
        """Return constant ``name`` and ``wt_seq`` columns for the selected construct."""
        return {
            "name": self.reference_ids[self.construct],
            "wt_seq": self.reference_sequences[self.construct]
        }

    def validate(self) -> None:
        """Validate the Src MoCHI cleaner configuration.

        Raises
        ------
        ValueError
            If ``construct``, ``column_mapping``, or reference entries are invalid.
        """
        super().validate()
        if self.construct not in {"FL", "KD"}:
            raise ValueError(f"construct must be 'FL' or 'KD', got {self.construct!r}")
        if self.construct not in self.reference_ids or not isinstance(self.reference_ids[self.construct], str) or not self.reference_ids[self.construct].strip():
            raise ValueError(f"reference_ids must define a non-empty identifier for construct {self.construct!r}")
        if self.construct not in self.reference_sequences or not isinstance(self.reference_sequences[self.construct], str) or not self.reference_sequences[self.construct].strip():
            raise ValueError(f"reference_sequences must define a non-empty sequence for construct {self.construct!r}")
        if self.column_mapping.keys() != {"id", "mean_kcal/mol", "trait_name"}:
            raise ValueError("SrcMoCHI column_mapping must define 'id', 'mean_kcal/mol', and 'trait_name'")
        mapped_names = set(self.column_mapping.values())
        if not all(isinstance(value, str) and value.strip() for value in mapped_names):
            raise ValueError("SrcMoCHI column_mapping output names must be non-empty strings")
        if len(mapped_names) != 3:
            raise ValueError("SrcMoCHI column_mapping output names must be distinct")
        if mapped_names.intersection({"name", "wt_seq", "mut_seq", "error_message"}):
            raise ValueError("SrcMoCHI column_mapping output names collide with internal pipeline columns")


def create_src_mochi_cleaner(data_path: str | Path, config: SrcMoCHICleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Create a pipeline for Beltran et al. Src MoCHI free-energy weights.

    Parameters
    ----------
    data_path : str or Path
        Path to one GEO MoCHI weights file (e.g.,
        ``GSE247740_FL_weights_Folding.txt.gz``).
    config : SrcMoCHICleanerConfig or dict or str or Path or None
        Configuration instance, overrides, path to a JSON configuration, or
        ``None`` for default settings.

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.

    Raises
    ------
    TypeError
        If ``data_path`` or ``config`` has an invalid type.
    ValueError
        If the filename explicitly encodes a different construct than
        ``config.construct``.
    """
    if not isinstance(data_path, (str, Path)):
        raise TypeError("data_path must be a str or Path")

    if config is None:
        config = SrcMoCHICleanerConfig()
    elif isinstance(config, dict):
        config = SrcMoCHICleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = SrcMoCHICleanerConfig.from_json(config)
    elif not isinstance(config, SrcMoCHICleanerConfig):
        raise TypeError("config must be a SrcMoCHICleanerConfig, dict, JSON path or None")

    filename = Path(data_path).name
    if "_FL_" in filename and config.construct != "FL":
        raise ValueError(f"Input file {filename!r} specifies construct 'FL', which conflicts with config.construct={config.construct!r}")
    if "_KD_" in filename and config.construct != "KD":
        raise ValueError(f"Input file {filename!r} specifies construct 'KD', which conflicts with config.construct={config.construct!r}")

    mutation_column = config.column_mapping["id"]
    label_column = config.column_mapping["mean_kcal/mol"]
    columns_to_add = config.columns_to_add
    first_position = 1 if config.construct == "FL" else 261

    pipeline = create_pipeline(data_path, config.pipeline_name)
    pipeline = (
        pipeline.delayed_then(
            read_dataset,
            file_format="tsv",
            usecols=list(config.column_mapping)
        )
        .delayed_then(
            extract_and_rename_columns,
            column_mapping=config.column_mapping,
            required_columns=None
        )
        .delayed_then(
            add_columns,
            columns_to_add=columns_to_add,
            overwrite=True
        )
        .delayed_then(
            convert_data_types,
            type_conversions=config.type_conversions,
            handle_errors="coerce",
            optimize_memory=False,
            use_batch_processing=False,
            chunk_size=10000
        )
        .delayed_then(
            filter_and_clean_data,
            filters=config.filters,
            exclude_patterns=config.exclude_patterns,
            drop_na_columns=config.drop_na_columns
        )
        .delayed_then(
            remap_mutation_positions_by_name,
            position_offsets={columns_to_add["name"]: 267 - first_position},
            position_maps=None,
            name_column="name",
            mutation_column=mutation_column,
            mutation_separator=",",
            strict=True
        )
        .delayed_then(
            validate_mutations,
            mutation_column=mutation_column,
            format_mutations=True,
            mutation_sep=",",
            mutation_type=None,
            alphabet=None,
            exclude_patterns=None,
            cache_results=True,
            num_workers=config.num_workers,
            offset=0,
            include_ambiguous=False,
            include_sec_pyl=False,
            reject_redundant=True
        )
        .delayed_then(
            apply_mutations_to_sequences,
            sequence_column="wt_seq",
            name_column="name",
            mutation_column=mutation_column,
            position_columns=None,
            mutation_sep=",",
            sequence_type="protein",
            mutation_type=None,
            alphabet=None,
            num_workers=config.num_workers,
            offset=0,
            include_ambiguous=False,
            include_sec_pyl=False,
            reject_redundant=True,
            mutated_sequence_column="mut_seq"
        )
        .delayed_then(
            convert_to_mutation_dataset_format,
            name_column="name",
            mutation_column=mutation_column,
            sequence_column="wt_seq",
            mutated_sequence_column="mut_seq",
            sequence_type="protein",
            label_column=label_column,
            mutation_set_prefix="set",
            additional_metadata=None,
            offset=0,
            include_ambiguous=False,
            include_sec_pyl=False
        )
    )
    return pipeline


def clean_src_mochi_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the Src MoCHI cleaning steps and return the standardized dataset.

    Parameters
    ----------
    pipeline : Pipeline
        Pipeline constructed by ``create_src_mochi_cleaner``.

    Returns
    -------
    tuple[Pipeline, MutationDataset]
        Executed pipeline and standardized mutation dataset.

    Raises
    ------
    ValueError
        If the input table does not specify a single supported MoCHI trait
        (``"Activity"`` or ``"Folding"``).
    """
    pipeline.execute(steps=None)
    mutations, references = pipeline.data
    add_step = next(step for step in pipeline.steps if step.name == "add_columns")
    extract_step = next(step for step in pipeline.steps if step.name == "extract_and_rename_columns")
    trait_column = extract_step.kwargs["column_mapping"]["trait_name"]
    traits = extract_step.result[trait_column].dropna().unique()
    if len(traits) != 1 or traits[0] not in {"Activity", "Folding"}:
        raise ValueError(f"Expected a single MoCHI trait in ('Activity', 'Folding'), got {traits.tolist()!r}")
    trait = str(traits[0])
    construct = "FL" if len(add_step.kwargs["columns_to_add"]["wt_seq"]) == 536 else "KD"
    source_table = f"GSE247740_{construct}_weights_{trait}.txt.gz"
    reference_scope = (
        "Full-length c-Src, residues 1-536 (mutated positions 268-536)"
        if construct == "FL"
        else "Kinase domain c-Src, residues D261-L536 (mutated positions 268-536)"
    )
    dataset = MutationDataset.from_dataframe(mutations, references, name=pipeline.name, specific_mutation_type=None)
    dataset.metadata.update({
        "mutcleaner_version": __version__,
        "source_doi": "10.1126/sciadv.aea2726",
        "source_url": "https://doi.org/10.1126/sciadv.aea2726",
        "source_data_url": f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247740/suppl/{source_table}",
        "source_table": source_table,
        "source_column": "mean_kcal/mol",
        "reference_scope": reference_scope,
        "reference_accession": "UniProt P12931",
        "measured_property": "Stability" if trait == "Folding" else "Activity",
        "measurement_type": "MoCHI mean additive free-energy change relative to wild type (ΔΔG)",
        "label_unit": "kcal/mol",
        "label_direction": "lower_is_more",
        "assay": f"{construct} MoCHI {trait}"
    })
    return pipeline, dataset
