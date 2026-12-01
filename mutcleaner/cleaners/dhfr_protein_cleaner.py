"""Clean the DHFR fitness table at protein resolution."""

from __future__ import annotations

import pandas as pd

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline, pipeline_step
from .base_config import BaseCleanerConfig
from .basic_cleaners import convert_to_mutation_dataset_format, filter_and_clean_data, infer_mutations_from_sequences, read_dataset
from ..core.codon import CodonTable

__all__ = ["DHFRProteinCleanerConfig", "create_dhfr_protein_cleaner", "clean_dhfr_protein_dataset"]


@dataclass
class DHFRProteinCleanerConfig(BaseCleanerConfig):
    """Settings for the DHFR-protein pipeline."""

    pipeline_name: str = "DHFR-protein"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


_REFERENCE = "ADL"


@pipeline_step
def _prepare_table(table: pd.DataFrame) -> pd.DataFrame:
    """Map source rows to the reference, sequence and label columns."""
    sequences = table["SV"].astype("string")
    if not sequences.str.fullmatch("[ACGT]{9}", na=False).all():
        raise ValueError("DHFR SV must contain nine DNA bases")
    codon_map = CodonTable.get_standard_table().codon_map
    amino_acids = sequences.str[:3].map(codon_map) + sequences.str[3:6].map(codon_map) + sequences.str[6:].map(codon_map)
    valid = ~amino_acids.str.contains("*", regex=False)
    labels = pd.to_numeric(table["m"], errors="coerce")
    valid &= amino_acids.ne(_REFERENCE) & labels.between(-float("inf"), float("inf"), inclusive="neither")
    means = labels.loc[valid].groupby(amino_acids.loc[valid], sort=False).mean()
    return pd.DataFrame({"name": "folA", "wt_seq": _REFERENCE, "mut_seq": means.index, "label": means.to_numpy()})


def create_dhfr_protein_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: DHFRProteinCleanerConfig | dict[str, Any] | str | Path | None = None,
) -> Pipeline:
    """Create a pipeline for the DHFR fitness table at protein resolution."""
    if config is None:
        config = DHFRProteinCleanerConfig()
    elif isinstance(config, dict):
        config = DHFRProteinCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = DHFRProteinCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="csv", float_precision="round_trip")

    pipeline.delayed_then(_prepare_table)
    pipeline.delayed_then(filter_and_clean_data, filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")})
    pipeline.delayed_then(infer_mutations_from_sequences, sequence_type="protein", num_workers=config.num_workers)
    pipeline.delayed_then(convert_to_mutation_dataset_format, name_column="name", mutation_column="inferred_mutations", sequence_column="wt_seq", mutated_sequence_column="mut_seq", sequence_type="protein", label_column="label", offset=0)
    return pipeline


def clean_dhfr_protein_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the cleaning steps and return the standardized dataset."""
    pipeline.execute()
    mutations, references = pipeline.data
    return pipeline, MutationDataset.from_dataframe(mutations, references, name=pipeline.name)
