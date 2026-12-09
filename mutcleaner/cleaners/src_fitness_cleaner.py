"""Clean Beltran et al. Src scaled kinase toxicity and abundance fitness scores."""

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
    average_labels_by_name,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    read_dataset,
    remap_mutation_positions_by_name,
    validate_mutations
)

__all__ = ["SrcFitnessCleanerConfig", "create_src_fitness_cleaner", "clean_src_fitness_dataset"]


def __dir__() -> list[str]:
    return __all__


@dataclass
class SrcFitnessCleanerConfig(BaseCleanerConfig):
    """Settings for the Src scaled fitness cleaning pipeline.

    Attributes
    ----------
    construct : str
        Experimental c-Src construct (``"FL"`` for full-length residues 1-536
        or ``"KD"`` for kinase domain residues D261-L536).
    fitness_readout : str
        Scaled DiMSum fitness readout to extract (``"kinase"`` for the yeast
        toxicity assay or ``"abundance"`` for sPCA/aPCA).
    reference_ids : dict of str to str
        Reference sequence identifier for each construct.
    reference_sequences : dict of str to str
        Canonical human c-Src (UniProt ``P12931``) reference sequences for
        ``FL`` (residues 1-536, 536 aa) and ``KD`` (residues D261-L536,
        276 aa).
    type_conversions : dict of str to Any
        Data type conversion specifications for standardized columns.
    filters : dict of str to Callable
        Filter conditions retaining non-wild-type variants with finite numeric
        fitness scores.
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

    # Scaled fitness readout ("kinase" or "abundance")
    fitness_readout: str = "kinase"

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
    def source_label_column(self) -> str:
        """Return the published scaled fitness column name for this run."""
        return f"{self.construct}_{self.fitness_readout}_fitness_scaled"

    @property
    def column_mapping(self) -> dict[str, str]:
        """Return source-to-standardized column mappings for the selected assay."""
        return {
            "variant_name": "mut_info",
            self.source_label_column: "label"
        }

    @property
    def columns_to_add(self) -> dict[str, str]:
        """Return constant ``name`` and ``wt_seq`` columns for the selected construct."""
        return {
            "name": self.reference_ids[self.construct],
            "wt_seq": self.reference_sequences[self.construct]
        }

    def validate(self) -> None:
        """Validate the Src fitness cleaner configuration.

        Raises
        ------
        ValueError
            If ``construct``, ``fitness_readout``, or reference entries are invalid.
        """
        super().validate()
        if self.construct not in {"FL", "KD"}:
            raise ValueError(f"construct must be 'FL' or 'KD', got {self.construct!r}")
        if self.fitness_readout not in {"kinase", "abundance"}:
            raise ValueError(f"fitness_readout must be 'kinase' or 'abundance', got {self.fitness_readout!r}")
        if self.construct not in self.reference_ids or not isinstance(self.reference_ids[self.construct], str) or not self.reference_ids[self.construct].strip():
            raise ValueError(f"reference_ids must define a non-empty identifier for construct {self.construct!r}")
        if self.construct not in self.reference_sequences or not isinstance(self.reference_sequences[self.construct], str) or not self.reference_sequences[self.construct].strip():
            raise ValueError(f"reference_sequences must define a non-empty sequence for construct {self.construct!r}")


def create_src_fitness_cleaner(data_path: str | Path, config: SrcFitnessCleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Create a pipeline for Beltran et al. Src scaled fitness scores.

    Parameters
    ----------
    data_path : str or Path
        Path to ``GSE247740_Fitness_scores.txt.gz`` (or uncompressed TSV).
    config : SrcFitnessCleanerConfig or dict or str or Path or None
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
        config = SrcFitnessCleanerConfig()
    elif isinstance(config, dict):
        config = SrcFitnessCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = SrcFitnessCleanerConfig.from_json(config)
    elif not isinstance(config, SrcFitnessCleanerConfig):
        raise TypeError("config must be a SrcFitnessCleanerConfig, dict, JSON path or None")

    column_mapping = config.column_mapping
    columns_to_add = config.columns_to_add
    first_position = 1 if config.construct == "FL" else 261

    pipeline = create_pipeline(data_path, config.pipeline_name)
    pipeline = (
        pipeline.delayed_then(
            read_dataset,
            file_format="tsv",
            usecols=list(column_mapping)
        )
        .delayed_then(
            extract_and_rename_columns,
            column_mapping=column_mapping,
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
            position_offsets={columns_to_add["name"]: -first_position},
            position_maps=None,
            name_column="name",
            mutation_column="mut_info",
            mutation_separator=" ",
            strict=True
        )
        .delayed_then(
            validate_mutations,
            mutation_column="mut_info",
            format_mutations=True,
            mutation_sep=" ",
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
            average_labels_by_name,
            name_columns=["name", "wt_seq", "mut_info"],
            label_columns="label",
            remove_origin_columns=True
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
            mutation_column="mut_info",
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


def clean_src_fitness_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the Src fitness cleaning steps and return the standardized dataset.

    Parameters
    ----------
    pipeline : Pipeline
        Pipeline constructed by ``create_src_fitness_cleaner``.

    Returns
    -------
    tuple[Pipeline, MutationDataset]
        Executed pipeline and standardized mutation dataset.
    """
    pipeline.execute(steps=None)
    mutations, references = pipeline.data
    column_mapping = next(step.kwargs["column_mapping"] for step in pipeline.steps if step.name == "extract_and_rename_columns")
    source_column = next(source for source, target in column_mapping.items() if target == "label")
    construct = "FL" if source_column.startswith("FL_") else "KD"
    kinase = source_column.endswith("_kinase_fitness_scaled")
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
        "source_data_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247740/suppl/GSE247740_Fitness_scores.txt.gz",
        "source_table": "GSE247740_Fitness_scores.txt.gz",
        "source_column": source_column,
        "reference_scope": reference_scope,
        "reference_accession": "UniProt P12931",
        "measured_property": "Activity" if kinase else "Expression",
        "measurement_type": "Published block-scaled DiMSum fitness, averaged for repeated variants",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_less" if kinase else "higher_is_more",
        "assay": f"{construct} " + ("kinase toxicity" if kinase else "protein abundance")
    })
    return pipeline, dataset
