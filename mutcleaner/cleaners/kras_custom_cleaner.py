"""Dataset-specific and shared steps for the published KRAS scores."""

from __future__ import annotations

import re

import pandas as pd

from pathlib import Path

from .. import __version__
from ..core.dataset import MutationDataset
from ..core.pipeline import Pipeline, pipeline_step
from ..core.sequence import ProteinSequence, load_sequences_from_fasta

__all__ = ["clean_kras_dataset", "prepare_kras_fitness", "read_k27_scores", "read_reference"]

_FITNESS_ASSAYS = {
    "BindingPCA RAF1RBD",
    "BindingPCA PIK3CGRBD",
    "BindingPCA RALGDSRBD",
    "BindingPCA SOS1",
    "BindingPCA full length RAF1",
    "BindingPCA RAF1RBD coexpression GAP",
}
_K27_BLOCKS = ("a-12_K27_block1.csv", "a-11_K27_block2.csv", "a-10_K27_block3.csv")
_AMINO_ACIDS = dict(zip("Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr Val Trp Tyr Ter".split(), "ACDEFGHIKLMNPQRSTVWY*", strict=True))
_SUBSTITUTION = re.compile(r"([A-Z][a-z]{2})([0-9]+)([A-Z][a-z]{2}|=)")


def read_reference(reference_fasta: str | Path) -> str:
    """Read full-length KRAS4B, restoring Met1 for a residues 2-188 FASTA."""
    (reference,) = load_sequences_from_fasta(reference_fasta, ProteinSequence).values()
    sequence = str(reference)
    if len(sequence) == 187:
        sequence = "M" + sequence
    if len(sequence) != 188 or not sequence.startswith("M"):
        raise ValueError("KRAS requires full-length KRAS4B or its 2-188 fragment")
    return sequence


def sequence_from_hgvs(annotation: str, reference: str) -> str:
    """Resolve one MAVEdb protein annotation against KRAS4B."""
    if annotation in {"p.=", "="}:
        return reference
    body = annotation.removeprefix("p.")
    tokens = body[1:-1].split(";") if body.startswith("[") and body.endswith("]") else [body]
    sequence = list(reference)
    for token in tokens:
        match = _SUBSTITUTION.fullmatch(token)
        if match is None:
            raise ValueError(f"Invalid KRAS protein annotation: {annotation!r}")
        old, position, new = match.groups()
        index = int(position) - 1
        if not 0 <= index < len(reference) or reference[index] != _AMINO_ACIDS[old]:
            raise ValueError(f"KRAS annotation disagrees with the reference: {annotation!r}")
        if new != "=":
            sequence[index] = _AMINO_ACIDS[new]
    return "".join(sequence)


@pipeline_step
def prepare_kras_fitness(table: pd.DataFrame, reference: str, assay: str) -> pd.DataFrame:
    """Select one Table S4 assay and normalize the source sequence scope."""
    if assay not in _FITNESS_ASSAYS:
        raise ValueError(f"Unsupported KRAS fitness assay: {assay!r}")
    rows = table.loc[table["assay"].eq(assay), ["aa_seq", "nor_fitness"]].copy()
    if assay == "BindingPCA full length RAF1":
        short = rows["aa_seq"].str.len().eq(63)
        rows.loc[short, "aa_seq"] += reference[64:]
    missing_met = rows["aa_seq"].str.len().eq(len(reference) - 1)
    rows.loc[missing_met, "aa_seq"] = reference[0] + rows.loc[missing_met, "aa_seq"]
    return rows


@pipeline_step
def read_k27_scores(directory: str | Path, reference: str) -> pd.DataFrame:
    """Read the three published MaveDB K27 block exports."""
    k27 = pd.concat([pd.read_csv(Path(directory) / filename, usecols=["hgvs_pro", "score"]) for filename in _K27_BLOCKS], ignore_index=True)
    return pd.DataFrame(
        {
            "aa_seq": k27["hgvs_pro"].map(lambda annotation: sequence_from_hgvs(annotation, reference)),
            "nor_fitness": k27["score"],
        },
    )


def clean_kras_dataset(pipeline: Pipeline) -> tuple[Pipeline, MutationDataset]:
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
            "source_doi": "10.1038/s41586-023-06954-0",
            "source_url": "https://doi.org/10.1038/s41586-023-06954-0",
        },
    )
    dataset.metadata.update(pipeline.artifacts.get("dataset_metadata", {}))
    return pipeline, dataset
