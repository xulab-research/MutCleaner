"""Prepare published Src fitness and MoCHI scores."""

from __future__ import annotations

import pandas as pd

from pathlib import Path

from .. import __version__
from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, multiout_step
from ..core.sequence import ProteinSequence, load_sequences_from_fasta

from .basic_cleaners import (
    apply_mutations_to_sequences,
    average_labels_by_name,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    remap_mutation_positions_by_name,
    validate_mutations,
)

__all__ = ["add_src_cleaning_steps", "clean_src_dataset"]

SRC_REFERENCE_IDS = {
    "FL": "c-Src_full_length_UNIPROT_P12931",
    "KD": "c-Src_KD_E261_L536_UNIPROT_P12931",
}


@multiout_step(main="prepared", trait_metadata="trait_metadata")
def prepare_src_scores(table: pd.DataFrame, reference_fasta: str | Path, construct: str, annotation_column: str) -> tuple[pd.DataFrame, dict[str, str]]:
    """Select the experimental construct and retain metadata from the source table."""
    (reference,) = load_sequences_from_fasta(reference_fasta, ProteinSequence).values()
    if len(reference) != 536:
        raise ValueError("Src requires the 536-residue P12931 reference")
    ref_seq = str(reference) if construct == "FL" else str(reference)[260:]
    prepared = table.assign(name=SRC_REFERENCE_IDS[construct], wt_seq=ref_seq, **{annotation_column: table[annotation_column].str.split().str.join(",")})
    metadata = {}
    if annotation_column == "id" and "trait_name" in table:
        traits = table["trait_name"].dropna().unique()
        if len(traits) == 1 and traits[0] in {"Activity", "Folding"}:
            trait = traits[0]
            metadata = {
                "source_table": f"GSE247740_{construct}_weights_{trait}.txt.gz",
                "measured_property": "Stability" if trait == "Folding" else "Activity",
                "assay": f"{construct} MoCHI {trait}",
                "label_direction": "lower_is_more",
            }
    return prepared, metadata


def add_src_cleaning_steps(
    pipeline: Pipeline,
    *,
    reference_fasta: str | Path,
    construct: str,
    annotation_column: str,
    label_column: str,
    position_offset: int,
    num_workers: int,
    average_repeats: bool,
) -> None:
    """Add shared annotation validation and export steps to a Src pipeline."""
    pipeline.delayed_then(
        prepare_src_scores,
        reference_fasta=reference_fasta,
        construct=construct,
        annotation_column=annotation_column,
    )
    pipeline.delayed_then(extract_and_rename_columns, column_mapping={annotation_column: "mut_info", label_column: "label", "name": "name", "wt_seq": "wt_seq"})
    pipeline.delayed_then(convert_data_types, type_conversions={"label": float}, optimize_memory=False)
    pipeline.delayed_then(
        filter_and_clean_data,
        filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither"), "mut_info": lambda annotations: annotations.str.upper().ne("WT")},
        exclude_patterns={"mut_info": r"\*"},
        drop_na_columns=["mut_info"],
    )
    pipeline.delayed_then(remap_mutation_positions_by_name, position_offsets={SRC_REFERENCE_IDS[construct]: position_offset})
    pipeline.delayed_then(
        validate_mutations,
        mutation_column="mut_info",
        offset=0,
        num_workers=num_workers,
    )
    if average_repeats:
        pipeline.delayed_then(average_labels_by_name, name_columns=["name", "wt_seq", "mut_info"], label_columns="label")
    pipeline.delayed_then(
        apply_mutations_to_sequences,
        sequence_column="wt_seq",
        mutation_column="mut_info",
        offset=0,
        num_workers=num_workers,
    )
    pipeline.delayed_then(
        convert_to_mutation_dataset_format,
        name_column="name",
        mutation_column="mut_info",
        sequence_column="wt_seq",
        mutated_sequence_column="mut_seq",
        sequence_type="protein",
        label_column="label",
        offset=0,
    )


def clean_src_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
    dataset = MutationDataset.from_dataframe(mutations, reference_sequences=references, name=pipeline.name)
    dataset.metadata.update(
        {
            "mutcleaner_version": __version__,
            "source_doi": "10.1126/sciadv.aea2726",
            "source_url": "https://doi.org/10.1126/sciadv.aea2726",
            "source_data_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247740",
        },
    )
    dataset.metadata.update(pipeline.artifacts.get("dataset_metadata", {}))
    dataset.metadata.update(pipeline.artifacts.get("prepare_src_scores.trait_metadata", {}))
    return pipeline, dataset
