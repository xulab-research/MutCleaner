"""Clean Starr et al. (2017) AncSR1 and AncSR1+11P DBD FACS-seq measurements."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .. import __version__
from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, create_pipeline
from .base_config import BaseCleanerConfig
from .basic_cleaners import (
    add_columns,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    infer_mutations_from_sequences,
    read_dataset
)
from .dbd_2017_custom_cleaners import (
    DBD_POSITIONS,
    DBD_WT_COMBINATION,
    expand_dbd_variants
)

__all__ = ["DBD2017CleanerConfig", "create_dbd_2017_cleaner", "clean_dbd_2017_dataset"]


def __dir__() -> list[str]:
    return __all__


@dataclass
class DBD2017CleanerConfig(BaseCleanerConfig):
    """Settings for the DBD-2017 AncSR1 and AncSR1+11P FACS-seq cleaning pipeline.

    Attributes
    ----------
    background : str
        Genetic background to clean (``"AncSR1+11P"`` for ``dt_output_11P.csv``
        or ``"AncSR1"`` for ``dt_output_SR1.csv``).
    response_element : str
        DNA response element reporter strain (``"ERE"`` or ``"SRE"``).
    min_cfu : float
        Minimum pooled cell coverage (CFU) required to retain a variant.
        Defaults to ``15.0`` following Starr et al. (2017) Methods and
        ``5_assess-replicates.R``.
    reference_ids : dict of str to str
        Reference sequence identifier for each genetic background.
    reference_sequences : dict of str to str
        Full 82-residue DNA-binding domain reference sequences for ``AncSR1``
        (GenBank ``AJC02122.1``, PDB ``4OLN``) and ``AncSR1+11P``
        (``AJC02122.1`` with the 11 permissive substitutions W22L, V39H, V42L,
        K74L, G76A, Q77R, R78K, K79S, E80K, R81K, and R82L from McKeown et al.,
        Cell 2014, Fig. S4A).
    type_conversions : dict of str to Any
        Data type conversion specifications for standardized numeric columns.
    exclude_patterns : dict of str to str
        Regex patterns excluded from standardized columns (stop codons by
        default).
    drop_na_columns : list of str
        Standardized columns required to be non-null after type conversion.
    pipeline_name : str
        Name of the cleaning pipeline in execution logs.
    num_workers : int
        Number of parallel workers for mutation inference.
    """

    # Genetic background ("AncSR1+11P" or "AncSR1")
    background: str = "AncSR1+11P"

    # DNA response element ("ERE" or "SRE")
    response_element: str = "ERE"

    # Minimum pooled cell coverage threshold from Starr et al. (2017)
    min_cfu: float = 15.0

    # Reference identifiers per genetic background
    reference_ids: dict[str, str] = field(default_factory=lambda: {
        "AncSR1+11P": "AncSR1_11P_DBD",
        "AncSR1": "AncSR1_DBD"
    })

    # Full 82-residue DBD reference sequences (GenBank AJC02122.1 and +11P)
    reference_sequences: dict[str, str] = field(default_factory=lambda: {
        "AncSR1+11P": "SKPKRLCQVCGDHASGFHYGVLSCEGCKAFFKRSIQGHHDYLCPATNNCTIDKHRRKSCQACRLRKCLEVGMTLGARKSKKL",
        "AncSR1": "SKPKRLCQVCGDHASGFHYGVWSCEGCKAFFKRSIQGHVDYVCPATNNCTIDKHRRKSCQACRLRKCLEVGMTKGGQRKERR"
    })

    # Type conversion configuration
    type_conversions: dict[str, Any] = field(default_factory=lambda: {"cfu": float, "label": float})

    # Pattern exclusion configuration
    exclude_patterns: dict[str, str] = field(default_factory=lambda: {"variant": r"\*"})

    # Columns required to be non-null
    drop_na_columns: list[str] = field(default_factory=lambda: ["variant", "cfu", "label"])

    # Pipeline name
    pipeline_name: str = "DBD-2017 Pipeline"

    # Worker count for mutation inference
    num_workers: int = 16

    def validate(self) -> None:
        """Validate the DBD-2017 cleaner configuration.

        Raises
        ------
        ValueError
            If ``background``, ``response_element``, ``min_cfu``, or the
            selected reference identifier/sequence is invalid.
        """
        super().validate()
        if self.background not in {"AncSR1+11P", "AncSR1"}:
            raise ValueError(f"DBD-2017 background must be 'AncSR1+11P' or 'AncSR1', got {self.background!r}")
        if self.response_element not in {"ERE", "SRE"}:
            raise ValueError(f"DBD-2017 response_element must be 'ERE' or 'SRE', got {self.response_element!r}")
        if not 0.0 <= self.min_cfu < float("inf"):
            raise ValueError(f"DBD-2017 min_cfu must be a non-negative finite number, got {self.min_cfu!r}")
        if self.background not in self.reference_ids or not str(self.reference_ids[self.background]).strip():
            raise ValueError(f"DBD-2017 reference_ids must define a non-empty identifier for {self.background!r}")
        if self.background not in self.reference_sequences:
            raise ValueError(f"DBD-2017 reference_sequences must define a sequence for {self.background!r}")
        reference = self.reference_sequences[self.background]
        if len(reference) <= DBD_POSITIONS[-1]:
            raise ValueError(f"DBD-2017 reference sequence for {self.background!r} is too short ({len(reference)} aa)")
        wt_combination = "".join(reference[position] for position in DBD_POSITIONS)
        if wt_combination != DBD_WT_COMBINATION:
            raise ValueError(f"DBD-2017 reference sequence for {self.background!r} has '{wt_combination}' at 0-based positions {DBD_POSITIONS}, expected '{DBD_WT_COMBINATION}'")


def create_dbd_2017_cleaner(data_path: str | Path, config: DBD2017CleanerConfig | dict[str, Any] | str | Path | None) -> Pipeline:
    """Create a pipeline for Starr et al. (2017) AncSR1 / AncSR1+11P FACS-seq tables.

    Parameters
    ----------
    data_path : str or Path
        Path to ``dt_output_11P.csv`` or ``dt_output_SR1.csv`` generated by
        ``1_calc-meanF_11P.R`` or ``2_calc-meanF_SR1.R`` from
        ``JoeThorntonLab/nature-2017_RH-scanning``.
    config : DBD2017CleanerConfig or dict or str or Path or None
        Configuration instance, overrides, path to a JSON configuration, or
        ``None`` for default settings (``AncSR1+11P`` on ``ERE``).

    Returns
    -------
    Pipeline
        Configured pipeline with delayed cleaning steps.

    Raises
    ------
    TypeError
        If ``data_path`` is not a ``str`` or ``Path``, or ``config`` has an
        unsupported type.
    ValueError
        If the filename clearly conflicts with ``config.background``.
    """
    if not isinstance(data_path, (str, Path)):
        raise TypeError("data_path must be a str or Path")

    if config is None:
        config = DBD2017CleanerConfig()
    elif isinstance(config, dict):
        config = DBD2017CleanerConfig().merge(config)
    elif isinstance(config, (str, Path)):
        config = DBD2017CleanerConfig.from_json(config)
    elif not isinstance(config, DBD2017CleanerConfig):
        raise TypeError("config must be a DBD2017CleanerConfig, dict, JSON path or None")

    filename_upper = Path(data_path).name.upper()
    if "11P" in filename_upper and config.background == "AncSR1":
        raise ValueError(f"Filename {Path(data_path).name!r} indicates AncSR1+11P but conflicts with config.background='AncSR1'")
    if "SR1" in filename_upper and "11P" not in filename_upper and config.background == "AncSR1+11P":
        raise ValueError(f"Filename {Path(data_path).name!r} indicates AncSR1 (without 11P) but conflicts with config.background='AncSR1+11P'")

    cfu_column = f"{config.response_element}.pooled.cfu"
    label_column = f"{config.response_element}.pooled.meanF"
    column_mapping = {"AAseq": "variant", cfu_column: "cfu", label_column: "label"}
    reference_sequence = config.reference_sequences[config.background]
    columns_to_add = {"name": config.reference_ids[config.background], "wt_seq": reference_sequence}
    min_cfu = config.min_cfu
    filters = {
        "variant": lambda variants: variants.astype("string").str.strip().str.upper().ne(DBD_WT_COMBINATION),
        "cfu": lambda counts: counts.ge(min_cfu),
        "label": lambda labels: labels.between(-float("inf"), float("inf"), inclusive="neither")
    }

    pipeline = create_pipeline(data_path, config.pipeline_name)
    pipeline = (
        pipeline.delayed_then(
            read_dataset,
            file_format="csv",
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
            filters=filters,
            exclude_patterns=config.exclude_patterns,
            drop_na_columns=config.drop_na_columns
        )
        .delayed_then(
            expand_dbd_variants,
            reference_sequence=reference_sequence,
            variant_column="variant"
        )
        .delayed_then(
            infer_mutations_from_sequences,
            wt_sequence_column="wt_seq",
            mut_sequence_column="mut_seq",
            mutation_sep=",",
            sequence_type="protein",
            num_workers=config.num_workers,
            alphabet=None,
            include_ambiguous=False,
            include_sec_pyl=False
        )
        .delayed_then(
            convert_to_mutation_dataset_format,
            name_column="name",
            mutation_column="inferred_mutations",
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


def clean_dbd_2017_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
    """Run the DBD-2017 cleaning steps and return the standardized dataset.

    Parameters
    ----------
    pipeline : Pipeline
        Pipeline constructed by ``create_dbd_2017_cleaner``.

    Returns
    -------
    tuple[Pipeline, MutationDataset]
        Executed pipeline and standardized mutation dataset.
    """
    pipeline.execute(steps=None)
    mutations, references = pipeline.data
    column_mapping = next(step.kwargs["column_mapping"] for step in pipeline.steps if step.name == "extract_and_rename_columns")
    source_label_column = next(source for source, target in column_mapping.items() if target == "label")
    response_element = "ERE" if source_label_column.startswith("ERE.") else "SRE"
    reference_name = next(step.kwargs["columns_to_add"]["name"] for step in pipeline.steps if step.name == "add_columns")
    has_11p = "11P" in reference_name.upper()
    background = "AncSR1+11P" if has_11p else "AncSR1"
    reference_scope = (
        "Full 82-residue AncSR1+11P steroid receptor DNA-binding domain (AncSR1 DBD with 11 permissive substitutions W22L, V39H, V42L, K74L, G76A, Q77R, R78K, K79S, E80K, R81K, R82L; combinatorial mutations at recognition-helix positions 25, 26, 28, and 29; yeast assay expresses an N-terminal SV40 NLS-Gal4 AD-IQQGGSGGS fusion)"
        if has_11p
        else "Full 82-residue AncSR1 steroid receptor DNA-binding domain (combinatorial mutations at recognition-helix positions 25, 26, 28, and 29; yeast assay expresses an N-terminal SV40 NLS-Gal4 AD-IQQGGSGGS fusion)"
    )
    reference_accession = (
        "GenBank AJC02122.1 (AncSR1 DBD; 11P substitutions from McKeown et al., Cell 2014, Fig. S4A)"
        if has_11p
        else "GenBank AJC02122.1; PDB 4OLN"
    )
    dataset = MutationDataset.from_dataframe(mutations, references, name=pipeline.name, specific_mutation_type=None)
    dataset.metadata.update({
        "mutcleaner_version": __version__,
        "source_doi": "10.1038/nature23902",
        "source_url": "https://doi.org/10.1038/nature23902",
        "source_data_url": "https://github.com/JoeThorntonLab/nature-2017_RH-scanning",
        "reference_scope": reference_scope,
        "reference_accession": reference_accession,
        "measured_property": "Activity",
        "measurement_type": "Calibrated pooled maximum-likelihood mean natural-log GFP fluorescence (pooled CFU >= 15)",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
        "assay": f"Yeast {response_element}2-yeGFP transcriptional reporter FACS-seq assay ({background} background)"
    })
    return pipeline, dataset
