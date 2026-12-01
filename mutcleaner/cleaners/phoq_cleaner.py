"""Clean the CLADE PhoQ fitness workbook."""

from __future__ import annotations

import pandas as pd

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline, pipeline_step
from .base_config import BaseCleanerConfig
from .basic_cleaners import convert_to_mutation_dataset_format, filter_and_clean_data, infer_mutations_from_sequences, read_dataset
from ..core.sequence import ProteinSequence, load_sequences_from_fasta

__all__ = ["PhoQCleanerConfig", "create_phoq_cleaner", "clean_phoq_dataset"]


@dataclass
class PhoQCleanerConfig(BaseCleanerConfig):
    """Settings for the PhoQ pipeline."""

    pipeline_name: str = "PhoQ"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


@pipeline_step
def _prepare_table(table: pd.DataFrame, reference_fasta: str | Path) -> pd.DataFrame:
    """Map source rows to the reference, sequence and label columns."""
    (reference,) = (str(sequence) for sequence in load_sequences_from_fasta(reference_fasta, ProteinSequence).values())
    positions = (283, 284, 287, 288)
    variants = table["Variants"].astype("string")
    if not variants.str.len().eq(len(positions)).fillna(False).all():
        raise ValueError("Unexpected length in Variants")
    sequences = variants.str[0].radd(reference[: positions[0]])
    for index, (left, right) in enumerate(zip(positions, positions[1:]), start=1):
        sequences = sequences + reference[left + 1 : right] + variants.str[index]
    sequences = sequences + reference[positions[-1] + 1 :]
    fitness = pd.to_numeric(table["Fitness"], errors="coerce")
    reference_rows = sequences.eq(reference)
    baseline = fitness.loc[reference_rows].item()
    if not 0 < baseline < float("inf"):
        raise ValueError("PhoQ requires a positive finite wild-type fitness")
    return pd.DataFrame({"name": "PhoQ", "wt_seq": reference, "mut_seq": sequences.loc[~reference_rows], "label": fitness.loc[~reference_rows] / baseline})


def create_phoq_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: PhoQCleanerConfig | dict[str, Any] | str | Path | None = None,
    *,
    reference_fasta: str | Path,
) -> Pipeline:
    """Create a pipeline for the CLADE PhoQ fitness workbook."""
    if config is None:
        config = PhoQCleanerConfig()
    elif isinstance(config, dict):
        config = PhoQCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = PhoQCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="xlsx")

    pipeline.delayed_then(_prepare_table, reference_fasta=reference_fasta)
    pipeline.delayed_then(filter_and_clean_data, filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")})
    pipeline.delayed_then(infer_mutations_from_sequences, sequence_type="protein", num_workers=config.num_workers)
    pipeline.delayed_then(convert_to_mutation_dataset_format, name_column="name", mutation_column="inferred_mutations", sequence_column="wt_seq", mutated_sequence_column="mut_seq", sequence_type="protein", label_column="label", offset=0)
    return pipeline


def clean_phoq_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the cleaning steps and return the standardized dataset."""
    pipeline.execute()
    mutations, references = pipeline.data
    return pipeline, MutationDataset.from_dataframe(mutations, references, name=pipeline.name)
