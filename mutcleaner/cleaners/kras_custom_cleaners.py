"""Dataset-specific helpers for the published KRAS cleaners."""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

from ..core.pipeline import pipeline_step
from ..core.sequence import ProteinSequence, load_sequences_from_fasta

__all__ = [
    "KRAS4B_SEQUENCE",
    "KRAS_DDG_ASSAYS",
    "KRAS_FITNESS_ASSAYS",
    "KRAS_K27_BLOCKS",
    "add_kras_reference",
    "prepare_kras_fitness",
    "read_k27_scores",
    "read_reference"
]

KRAS4B_SEQUENCE = (
    "MTEYKLVVVGAGGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCLLDILDTAG"
    "QEEYSAMRDQYMRTGEGFLCVFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKCDL"
    "PSRTVDTKQAQDLARSYGIPFIETSAKTRQGVDDAFYTLVREIRKHKEKMSKDGKKKKKK"
    "SKTKCVIM"
)

KRAS_FITNESS_ASSAYS = (
    "BindingPCA RAF1RBD",
    "BindingPCA PIK3CGRBD",
    "BindingPCA RALGDSRBD",
    "BindingPCA SOS1",
    "BindingPCA full length RAF1",
    "BindingPCA RAF1RBD coexpression GAP"
)

KRAS_DDG_ASSAYS = (
    "folding",
    "RAF1",
    "PIK3CG",
    "RALGDS",
    "SOS1",
    "DARPin K27",
    "DARPin K55",
    "full length RAF1"
)

KRAS_K27_BLOCKS = (
    "a-12_K27_block1.csv",
    "a-11_K27_block2.csv",
    "a-10_K27_block3.csv"
)

_AMINO_ACIDS = dict(zip("Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr Val Trp Tyr Ter".split(), "ACDEFGHIKLMNPQRSTVWY*", strict=True))
_SUBSTITUTION = re.compile(r"([A-Z][a-z]{2})([0-9]+)([A-Z][a-z]{2}|=)")


def read_reference(reference_fasta: str | Path) -> str:
    """Read and validate the full-length 188-aa KRAS4B reference sequence.

    Accepts a FASTA file containing either full-length KRAS4B (UniProt
    ``P01116-2``, residues 1-188) or its residues 2-188 fragment, restoring the
    leading initiator methionine when residues 2-188 are provided.

    Parameters
    ----------
    reference_fasta : str or Path
        Path to a FASTA file containing a single KRAS4B sequence.

    Returns
    -------
    str
        Validated 188-residue KRAS4B reference sequence.

    Raises
    ------
    ValueError
        If the FASTA file does not contain exactly one sequence matching
        KRAS4B (``P01116-2``) residues 1-188 or 2-188.
    """
    reference_sequences = tuple(str(sequence) for sequence in load_sequences_from_fasta(reference_fasta, ProteinSequence, alphabet=None, header_func=None, allow_duplicates=False).values())
    if len(reference_sequences) != 1:
        raise ValueError(f"KRAS reference_fasta must contain exactly one sequence, got {len(reference_sequences)}")
    sequence = reference_sequences[0]
    if len(sequence) == len(KRAS4B_SEQUENCE) - 1:
        sequence = KRAS4B_SEQUENCE[0] + sequence
    if sequence != KRAS4B_SEQUENCE:
        raise ValueError("KRAS reference_fasta must contain full-length KRAS4B (UniProt P01116-2, 188 aa) or its residues 2-188 fragment")
    return sequence


def sequence_from_hgvs(annotation: str, reference: str) -> str:
    """Resolve one MaveDB HGVS protein annotation against full-length KRAS4B.

    Parameters
    ----------
    annotation : str
        MaveDB ``hgvs_pro`` annotation (e.g., ``p.Thr2Lys`` or
        ``p.[Thr2Lys;Glu3Asp]``).
    reference : str
        Full-length 188-residue KRAS4B reference sequence.

    Returns
    -------
    str
        Mutated 188-residue protein sequence.

    Raises
    ------
    ValueError
        If the annotation syntax is unsupported or disagrees with ``reference``.
    """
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
def prepare_kras_fitness(table: pd.DataFrame, reference_fasta: str | Path, assay: str, assay_column: str, sequence_column: str) -> pd.DataFrame:
    """Filter one Table S4 binding assay and restore full-length 188-aa sequences.

    Parameters
    ----------
    table : pd.DataFrame
        Table S4 DataFrame containing standardized ``assay_column`` and
        ``sequence_column`` columns.
    reference_fasta : str or Path
        Path to a FASTA file containing the KRAS4B reference sequence.
    assay : str
        Published Table S4 assay name to retain.
    assay_column : str
        Column name containing assay identifiers.
    sequence_column : str
        Column name containing variant amino acid sequences.

    Returns
    -------
    pd.DataFrame
        Filtered rows with restored 188-aa sequences plus ``name`` and
        ``wt_seq`` columns.

    Raises
    ------
    ValueError
        If ``assay`` is unsupported or no rows match ``assay``.
    """
    if assay not in KRAS_FITNESS_ASSAYS:
        raise ValueError(f"Unsupported KRAS fitness assay: {assay!r}")
    reference = read_reference(reference_fasta)
    rows = table.loc[table[assay_column].eq(assay)].copy()
    if rows.empty:
        raise ValueError(f"No rows found for KRAS fitness assay: {assay!r}")
    if assay == "BindingPCA full length RAF1":
        short = rows[sequence_column].str.len().eq(63).fillna(False)
        rows.loc[short, sequence_column] = rows.loc[short, sequence_column] + reference[64:]
    missing_met = rows[sequence_column].str.len().eq(len(reference) - 1).fillna(False)
    rows.loc[missing_met, sequence_column] = reference[0] + rows.loc[missing_met, sequence_column]
    return rows.assign(name="KRAS4B", wt_seq=reference)


@pipeline_step
def read_k27_scores(directory: str | Path, reference_fasta: str | Path) -> pd.DataFrame:
    """Read the three MaveDB DARPin K27 block score CSVs and rebuild sequences.

    Parameters
    ----------
    directory : str or Path
        Directory containing ``a-12_K27_block1.csv``, ``a-11_K27_block2.csv``,
        and ``a-10_K27_block3.csv``.
    reference_fasta : str or Path
        Path to a FASTA file containing the KRAS4B reference sequence.

    Returns
    -------
    pd.DataFrame
        Concatenated table with ``aa_seq``, ``score``, ``name``, and ``wt_seq``
        columns.
    """
    reference = read_reference(reference_fasta)
    k27 = pd.concat([pd.read_csv(Path(directory) / filename, usecols=["hgvs_pro", "score"]) for filename in KRAS_K27_BLOCKS], ignore_index=True)
    return pd.DataFrame({
        "name": "KRAS4B",
        "wt_seq": reference,
        "aa_seq": k27["hgvs_pro"].map(lambda annotation: sequence_from_hgvs(annotation, reference)),
        "score": k27["score"]
    })


@pipeline_step
def add_kras_reference(table: pd.DataFrame, reference_fasta: str | Path) -> pd.DataFrame:
    """Validate the KRAS4B reference FASTA and attach ``name`` and ``wt_seq``.

    Parameters
    ----------
    table : pd.DataFrame
        Input KRAS Table S5 DataFrame.
    reference_fasta : str or Path
        Path to a FASTA file containing the KRAS4B reference sequence.

    Returns
    -------
    pd.DataFrame
        Copy of ``table`` with ``name`` set to ``"KRAS4B"`` and ``wt_seq`` set
        to the validated 188-residue KRAS4B sequence.
    """
    reference = read_reference(reference_fasta)
    return table.assign(name="KRAS4B", wt_seq=reference)
