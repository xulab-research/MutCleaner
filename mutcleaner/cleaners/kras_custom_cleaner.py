"""Prepare published KRAS fitness and free-energy scores."""

from __future__ import annotations

import re

import pandas as pd

from pathlib import Path

from ..core.pipeline import pipeline_step
from ..core.sequence import ProteinSequence, load_sequences_from_fasta

__all__ = ["prepare_kras_fitness", "prepare_kras_ddg"]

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
def prepare_kras_fitness(
    table: pd.DataFrame,
    reference_fasta: str | Path,
    assay: str,
    k27_directory: str | Path | None,
) -> pd.DataFrame:
    """Prepare one published Table S4 binding assay or the three MAVEdb K27 blocks."""
    reference = read_reference(reference_fasta)
    if assay == "BindingPCA DARPin K27":
        k27 = pd.concat([pd.read_csv(Path(k27_directory) / filename, usecols=["hgvs_pro", "score"]) for filename in _K27_BLOCKS], ignore_index=True)
        rows = pd.DataFrame(
            {
                "aa_seq": k27["hgvs_pro"].map(lambda annotation: sequence_from_hgvs(annotation, reference)),
                "nor_fitness": k27["score"],
            },
        )
    else:
        if assay not in _FITNESS_ASSAYS:
            raise ValueError(f"Unsupported KRAS fitness assay: {assay!r}")
        rows = table.loc[table["assay"].eq(assay), ["aa_seq", "nor_fitness"]].copy()
        if assay == "BindingPCA full length RAF1":
            short = rows["aa_seq"].str.len().eq(63)
            rows.loc[short, "aa_seq"] += reference[64:]
        missing_met = rows["aa_seq"].str.len().eq(len(reference) - 1)
        rows.loc[missing_met, "aa_seq"] = reference[0] + rows.loc[missing_met, "aa_seq"]

    labels = pd.to_numeric(rows["nor_fitness"], errors="coerce")
    valid = rows["aa_seq"].notna() & rows["aa_seq"].ne(reference) & ~rows["aa_seq"].str.contains("*", regex=False, na=False)
    valid &= labels.between(-float("inf"), float("inf"), inclusive="neither")
    means = labels.loc[valid].groupby(rows.loc[valid, "aa_seq"], sort=False).mean()
    return pd.DataFrame({"name": "KRAS4B", "wt_seq": reference, "mut_seq": means.index, "label": means.to_numpy()})


@pipeline_step
def prepare_kras_ddg(table: pd.DataFrame, reference_fasta: str | Path, assay: str) -> pd.DataFrame:
    """Build substitutions for all finite single-variant Table S5 scores."""
    reference = read_reference(reference_fasta)
    table = table.loc[table["assay"].eq(assay)]
    if table.empty:
        raise ValueError(f"Unsupported KRAS free-energy assay: {assay!r}")
    labels = pd.to_numeric(table["mean_kcal/mol"], errors="coerce")
    valid = table["Pos_real"].notna() & table["wt_codon"].ne(table["mt_codon"])
    valid &= labels.between(-float("inf"), float("inf"), inclusive="neither")
    rows = table.loc[valid]
    return pd.DataFrame(
        {
            "name": "KRAS4B",
            "wt_seq": reference,
            "mut_info": rows["wt_codon"] + rows["Pos_real"].astype(int).astype(str) + rows["mt_codon"],
            "label": labels.loc[valid],
        },
    )
