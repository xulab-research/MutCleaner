"""Clean the TrpB three-site libraries from Johnston et al.."""

from __future__ import annotations

import pandas as pd

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline, pipeline_step
from .base_config import BaseCleanerConfig
from .basic_cleaners import convert_to_mutation_dataset_format, filter_and_clean_data, infer_mutations_from_sequences, read_dataset, subtract_labels_by_wt

__all__ = ["TrpB3SiteCleanerConfig", "create_trpb_3site_cleaner", "clean_trpb_3site_dataset"]


@dataclass
class TrpB3SiteCleanerConfig(BaseCleanerConfig):
    """Settings for the TrpB-3site pipeline."""

    pipeline_name: str = "TrpB-3site"
    num_workers: int = 1

    def validate(self) -> None:
        """Validate the pipeline settings."""
        super().validate()


_REFERENCE = "MKGYFGPYGGQYVPEILMGALEELEAAYEGIMKDESFWKEFNDLLRDYAGRPTPLYFARRLSEKYGARVYLKREDLLHTGAHKINNAIGQVLLAKLMGKTRIIAETGAGQHGVATATAAALFGMECVIYMGEEDTIRQKLNVERMKLLGAKVVPVKSGSRTLKDAIDEALRDWITNLQTTYYVFGSVVGPHPYPIIVRNFQKVIGEETKKQIPEKEGRLPDYIVACVSGGSNAAGIFYPFIDSGVKLIGVEAGGEGLETGKHAASLLKGKIGYLHGSKTFVLQDDWGQVQVSHSVSAGLDYSGVGPEHAYWRETGKVLYDAVTDEEALDAFIELSRLEGIIPALESSHALAYLKKINIKGKVVVVNLSGRGDKDLESVLNHPYVRERIR"
_LIBRARY_POSITIONS = {
    "LibA": (103, 104, 105),
    "LibB": (104, 105, 106),
    "LibC": (105, 106, 107),
    "LibD": (116, 117, 118),
    "LibE": (183, 184, 185),
    "LibF": (161, 165, 300),
    "LibG": (226, 227, 300),
    "LibH": (227, 229, 230),
    "LibI": (181, 182, 183),
}


@pipeline_step
def _read_source(dataset_path: str | Path) -> pd.DataFrame:
    """Read the combined table or the author's per-library directory."""
    dataset_path = Path(dataset_path)
    if not dataset_path.is_dir():
        return read_dataset(dataset_path, file_format="csv", float_precision="round_trip")
    tables = []
    for library in _LIBRARY_POSITIONS:
        (library_path,) = (dataset_path / library).glob(f"*/{library}_simplified_AA_data.csv")
        tables.append(read_dataset(library_path, file_format="csv", float_precision="round_trip").assign(lib=library))
    return pd.concat(tables, ignore_index=True)


@pipeline_step
def _prepare_table(table: pd.DataFrame) -> pd.DataFrame:
    """Map source rows to the reference, sequence and label columns."""
    datasets = []
    for library, rows in table.groupby("lib", sort=False, dropna=False):
        positions = _LIBRARY_POSITIONS[library]
        variants = rows["AAs"].astype("string")
        if not variants.str.len().eq(len(positions)).fillna(False).all():
            raise ValueError(f"Unexpected triplet length in {library}")
        sequences = variants.str[0].radd(_REFERENCE[: positions[0]])
        for index, (left, right) in enumerate(zip(positions, positions[1:]), start=1):
            sequences = sequences + _REFERENCE[left + 1 : right] + variants.str[index]
        sequences = sequences + _REFERENCE[positions[-1] + 1 :]
        datasets.append(pd.DataFrame({"name": library, "wt_seq": _REFERENCE, "mut_seq": sequences, "label": pd.to_numeric(rows["fitness"], errors="coerce"), "wt_marker": sequences.eq(_REFERENCE).map({True: "WT", False: "variant"})}))
    return pd.concat(datasets, ignore_index=True)


def create_trpb_3site_cleaner(
    dataset_or_path: pd.DataFrame | str | Path,
    config: TrpB3SiteCleanerConfig | dict[str, Any] | str | Path | None = None,
) -> Pipeline:
    """Create a pipeline for the TrpB three-site libraries from Johnston et al.."""
    if config is None:
        config = TrpB3SiteCleanerConfig()
    elif isinstance(config, dict):
        config = TrpB3SiteCleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = TrpB3SiteCleanerConfig.from_json(config)

    pipeline = create_pipeline(dataset_or_path, config.pipeline_name)
    if isinstance(dataset_or_path, (str, Path)):
        pipeline.delayed_then(_read_source)

    pipeline.delayed_then(_prepare_table)
    pipeline.delayed_then(filter_and_clean_data, filters={"label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")})
    pipeline.delayed_then(subtract_labels_by_wt, name_column="name", label_columns="label", mutation_column="wt_marker", wt_identifier="WT", in_place=True, drop_wt_row=True)
    pipeline.delayed_then(infer_mutations_from_sequences, sequence_type="protein", num_workers=config.num_workers)
    pipeline.delayed_then(convert_to_mutation_dataset_format, name_column="name", mutation_column="inferred_mutations", sequence_column="wt_seq", mutated_sequence_column="mut_seq", sequence_type="protein", label_column="label", offset=0)
    return pipeline


def clean_trpb_3site_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the cleaning steps and return the standardized dataset."""
    pipeline.execute()
    mutations, references = pipeline.data
    return pipeline, MutationDataset.from_dataframe(mutations, references, name=pipeline.name)
