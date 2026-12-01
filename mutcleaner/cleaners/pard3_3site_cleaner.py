"""Clean the ParD3 three-site GEO fitness table from Lite et al.."""

from __future__ import annotations

import pandas as pd

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline, pipeline_step
from .base_config import BaseCleanerConfig
from .basic_cleaners import convert_to_mutation_dataset_format, filter_and_clean_data, infer_mutations_from_sequences, read_dataset, subtract_labels_by_wt

__all__ = ["ParD3ThreeSiteCleanerConfig", "create_pard3_3site_cleaner", "clean_pard3_3site_dataset"]


@dataclass
class ParD3ThreeSiteCleanerConfig(BaseCleanerConfig):
    """Settings for the ParD3-3site pipeline."""

    pipeline_name: str = "ParD3-3site"
    num_workers: int = 1
    label_column: str = "W_ParE3"

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()
        if self.label_column not in {"W_ParE3", "W_ParE2"}:
            raise ValueError("label_column must be W_ParE3 or W_ParE2")


_REFERENCE = "MANVEKMSVAVTPQQAAVMREAVEAGEYATASEIVREAVRDWLAKRELRHDDIRRLRQLWDEGKASGRPEPVDFDALRKEARQKLTEVPPNGR"


@pipeline_step
def _prepare_table(table: pd.DataFrame, label_column: str) -> pd.DataFrame:
    """Map source rows to the reference, sequence and label columns."""
    reference = _REFERENCE
    positions = (60, 63, 79)
    variants = table["Variant"].astype("string")
    if not variants.str.len().eq(len(positions)).fillna(False).all():
        raise ValueError("Unexpected length in Variant")
    sequences = variants.str[0].radd(reference[: positions[0]])
    for index, (left, right) in enumerate(zip(positions, positions[1:]), start=1):
        sequences = sequences + reference[left + 1 : right] + variants.str[index]
    sequences = sequences + reference[positions[-1] + 1 :]
    return pd.DataFrame({"name": "ParD3", "wt_seq": reference, "mut_seq": sequences, "label": pd.to_numeric(table[label_column], errors="coerce"), "wt_marker": sequences.eq(reference).map({True: "WT", False: "variant"})})


def create_pard3_3site_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: ParD3ThreeSiteCleanerConfig | dict[str, Any] | str | Path | None = None,
) -> Pipeline:
    """Create a pipeline for the ParD3 three-site GEO fitness table from Lite et al.."""
    if config is None:
        config = ParD3ThreeSiteCleanerConfig()
    elif isinstance(config, dict):
        config = ParD3ThreeSiteCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = ParD3ThreeSiteCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(read_dataset, file_format="csv", float_precision="round_trip")

    pipeline.delayed_then(_prepare_table, label_column=config.label_column)
    pipeline.delayed_then(filter_and_clean_data, filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")})
    pipeline.delayed_then(subtract_labels_by_wt, name_column="name", label_columns="label", mutation_column="wt_marker", wt_identifier="WT", in_place=True, drop_wt_row=True)
    pipeline.delayed_then(infer_mutations_from_sequences, sequence_type="protein", num_workers=config.num_workers)
    pipeline.delayed_then(convert_to_mutation_dataset_format, name_column="name", mutation_column="inferred_mutations", sequence_column="wt_seq", mutated_sequence_column="mut_seq", sequence_type="protein", label_column="label", offset=0)
    return pipeline


def clean_pard3_3site_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the cleaning steps and return the standardized dataset."""
    pipeline.execute()
    mutations, references = pipeline.data
    return pipeline, MutationDataset.from_dataframe(mutations, references, name=pipeline.name)
