# mutcleaner/cleaners/flip2_cleaner.py
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from .. import __version__
from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    infer_mutations_from_sequences,
    add_sequences_to_dataset,
    subtract_labels_by_wt,

)
from .flip2_custom_cleaners import read_flip2_data

__all__ = ["FLIP2CleanerConfig", "create_flip2_cleaner", "clean_flip2_dataset"]


@dataclass
class FLIP2CleanerConfig(BaseCleanerConfig):
    """Configure the FLIP2 measurement columns and optional cleaning steps.

    Attributes
    ----------
    column_mapping : dict of str to str
        Output names for the source columns ``name``, ``target`` and ``sequence``.
        The mapped target supplies the label. Other assay columns are retained.
    filters : dict
        Conditions on the standardized columns. By default labels must be numeric.
    type_conversions : dict of str to str
        Explicit conversions on the standardized columns. Labels use double precision.
    sequence_source : dict of str to str
        Experimental parent for each of the five substitution assays.
    num_workers : int
        Number of workers used to infer amino acid substitutions.
    pipeline_name : str
        Name of the pipeline in execution logs.
    primary_label_column : str
        Output name of the single measured score, as specified by ``column_mapping``.
    """

    # Column mapping configuration
    column_mapping: dict[str, str] = field(default_factory=lambda: {
        "name": "name",
        "target": "label",
        "sequence": "mut_sequence"
    })

    # Data filtering configuration
    filters: dict[str, Any] = field(default_factory=lambda: {"label": lambda s: pd.to_numeric(s, errors="coerce").notna()})

    # Type conversion configuration
    type_conversions: dict[str, str] = field(default_factory=lambda: {"label": "float"})

    # Experimental parents for the five single-background substitution datasets.
    sequence_source = {
        "trpb": "MKGYFGPYGGQYVPEILMGALEELEAAYEGIMKDESFWKEFNDLLRDYAGRPTPLYFARRLSEKYGARVYLKREDLLHTGAHKINNAIGQVLLAKLMGKTRIIAETGAGQHGVATATAAALFGMECVIYMGEEDTIRQKLNVERMKLLGAKVVPVKSGSRTLKDAIDEALRDWITNLQTTYYVFGSVVGPHPYPIIVRNFQKVIGEETKKQIPEKEGRLPDYIVACVSGGSNAAGIFYPFIDSGVKLIGVEAGGEGLETGKHAASLLKGKIGYLHGSKTFVLQDDWGQVQVSHSVSAGLDYSGVGPEHAYWRETGKVLYDAVTDEEALDAFIELSRLEGIIPALESSHALAYLKKINIKGKVVVVNLSGRGDKDLESVLNHPYVRERIR",
        "amylase": "LTAPSIKSGTILHAWNWSFNTLKHNMKDIHDAGYTAIQTSPINQVKEGNQGDKSMSNWYWLYQPTSYQIGNRYLGTEQEFKEMCAAAEEYGIKVIVDAVINHTTSDYAAISNEVKSIPNWTHGNTPIKNWSDRWDVTQNSLSGLYDWNTQNTQVQSYLKRFLDRALNDGADGFRFDAAKHIELPDDGSYGSQFWPNITNTSAEFQYGEILQDSVSRDAAYANYMDVTASNYGHSIRSALKNRNLGVSNISHYAVDVSADKLVTWVESHDTYANDDEESTWMSDDDIRLGWAVIASRSGSTPLFFSRPEGGGNGVRFPGKSQIGDRGSALFEDQAITAVNRFHNVMAGQPEELSNPNGNNQIFMNQRGSHGVVLANAGSSSVSINTATKLPDGRYDNKAGAGSFQVNDGKLTGTINARSVAVLYPD",
        "ired": "MRDTDVTVLGLGLMGQALAGAFLKDGHATTVWNRSEGKAGQLAEQGAVLASSARDAAEASPLVVVCVSDHAAVRAVLDPLGDVLAGRVLVNLTSGTSEQARATAEWAAERGITYLDGAIMAIPQVVGTADAFLLYSGPEAAYEAHEPTLRSLGAGTTYLGADHGLSSLYDVALLGIMWGTLNSFLHGAALLGTAKVEATTFAPFANRWIEAVTGFVSAYAGQVDQGAYPALDATIDTHVATVDHLIHESEAAGVNTELPRLVRTLADRALAGGQGGLGYAAMIEQFRSPS",
        "nucb": "MIKKWAVHLLFSALVLLGLSGGAAYSPQHAEGAARYDDVLYFPASRYPETGAHISDAIKAGHADVCTIERSGADKRRQESLKGIPTKPGFDRDEWPMAMCEEGGKGASVRYVSSSDNRGAGSWVGNRLNGYADGTRILFIVQ",
        "pdz3": "GEEDIPREPRRIVIHRGSTGLGFNIVGGEDGEGIFISFILAGGPADLSGELRKGDQILSVNGVDLRNASHEQAAIALKNAGQTVTIIAQYKPEEYSRFEA:KNYKQTSV"
    }

    # Override default pipeline name
    pipeline_name: str = "FLIP2 Pipeline"

    @property
    def primary_label_column(self) -> str:
        """Return the standardized name of the FLIP2 target."""
        return self.column_mapping["target"]

    def validate(self) -> None:
        """Check that the three measurement fields have distinct output names."""
        super().validate()
        if self.column_mapping.keys() != {"name", "target", "sequence"}:
            raise ValueError("FLIP2 column_mapping must define name, target and sequence")
        if not all(isinstance(value, str) and value.strip() for value in self.column_mapping.values()):
            raise ValueError("FLIP2 output column names must be non-empty strings")
        if len(set(self.column_mapping.values())) != len(self.column_mapping):
            raise ValueError("FLIP2 output column names must be distinct")
        if {"wt_sequence", "reference_id", "inferred_mutations", "error_message"}.intersection(self.column_mapping.values()):
            raise ValueError("FLIP2 output column names overlap with columns created during substitution inference")


def create_flip2_cleaner(data_path: str | Path, metadata_path: str | Path, config: FLIP2CleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Build the delayed FLIP2 cleaning pipeline.

    Parameters
    ----------
    data_path : str or Path
        ZIP archive containing one CSV per assay.
    metadata_path : str or Path
        Assay metadata CSV keyed by filename stem.
    config : FLIP2CleanerConfig, dict, str, Path or None
        Configuration object, partial settings or JSON path. Pass None to use the defaults.

    Returns
    -------
    Pipeline
        A pipeline whose final step produces a mutation table and its references.
    """
    if not isinstance(data_path, (str, Path)):
        raise TypeError("data_path must be a str or Path")

    # Handle configuration parameter
    if config is None:
        final_config = FLIP2CleanerConfig()
    elif isinstance(config, FLIP2CleanerConfig):
        final_config = config
    elif isinstance(config, dict):
        final_config = FLIP2CleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        final_config = FLIP2CleanerConfig.from_json(config)
    else:
        raise TypeError("config must be a FLIP2CleanerConfig, dict, JSON path or None")


    pipeline = create_pipeline(data_path, final_config.pipeline_name)
    pipeline = (
        pipeline.delayed_then(
            read_flip2_data,
            metadata_path=metadata_path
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
            handle_errors="raise",
            optimize_memory=False,
            use_batch_processing=False,
            chunk_size=10000
        )
        .delayed_then(
            add_sequences_to_dataset,
            sequence_source=final_config.sequence_source,
            name_column=final_config.column_mapping.get("name", "name"),
            sequence_column="wt_sequence",
            header_parser=None
        )
        .delayed_then(
            infer_mutations_from_sequences,
            wt_sequence_column="wt_sequence",
            mut_sequence_column=final_config.column_mapping.get("sequence", "sequence"),
            mutation_sep=",",
            sequence_type="protein",
            num_workers=4,
            alphabet=None,
            include_ambiguous=False,
            include_sec_pyl=False
        )
        .delayed_then(
            subtract_labels_by_wt,
            name_column=final_config.column_mapping.get("name", "name"),
            label_columns=final_config.primary_label_column,
            mutation_column="inferred_mutations",
            wt_identifier="WT",
            suffix="_minus_wt",
            in_place=True,
            drop_wt_row=True,
            keep_without_wt=False
        )
        .delayed_then(
            convert_to_mutation_dataset_format,
            name_column=final_config.column_mapping.get("name", "name"),
            mutation_column="inferred_mutations",
            sequence_column="wt_sequence",
            mutated_sequence_column=final_config.column_mapping["sequence"],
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


def clean_flip2_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the FLIP2 pipeline and build a dataset of measured substitution variants.

    Parameters
    ----------
    pipeline : Pipeline
        Pipeline returned by ``create_flip2_cleaner``.

    Returns
    -------
    tuple of Pipeline and MutationDataset
        Executed pipeline and dataset. Each substitution measurement is a separate
        mutation set. Experimental WT controls are stored with their references.
        The substitution cleaning step exposes ``wildtype_records`` and ``failed`` artifacts.
    """
    # Run pipeline
    pipeline.execute(steps=None)

    # Extract results
    mutations, references = pipeline.data
    dataset = MutationDataset.from_dataframe(mutations, references, name="FLIP2", specific_mutation_type=None)

    # Add metadata
    assay_metadata = pipeline.get_artifact("read_flip2_data.reference_metadata").set_index("name").to_dict(orient="index")
    for reference_id, sequence in dataset.reference_sequences.items():
        sequence.metadata["dataset_metadata"] = assay_metadata[reference_id]
    dataset.metadata["mutcleaner_version"] = __version__

    pipeline.logger.info("Cleaned FLIP2 with %d substitution measurements and %d references", len(dataset), len(dataset.reference_sequences))

    return pipeline, dataset
