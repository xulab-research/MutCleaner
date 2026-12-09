"""Dataset-specific helpers for the published Beltran et al. Src cleaners."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from ..core.pipeline import pipeline_step
from ..core.sequence import ProteinSequence, load_sequences_from_fasta

__all__ = [
    "SRC_CONSTRUCTS",
    "SRC_FITNESS_READOUTS",
    "SRC_MOCHI_TRAITS",
    "SRC_REFERENCE_FIRST_POSITIONS",
    "SRC_REFERENCE_IDS",
    "SRC_REFERENCE_SCOPES",
    "SRC_SEQUENCE",
    "prepare_src_fitness",
    "prepare_src_mochi",
    "read_src_reference"
]


def __dir__() -> list[str]:
    return __all__


SRC_SEQUENCE = (
    "MGSNKSKPKDASQRRRSLEPAENVHGAGGGAFPASQTPSKPASADGHRGPSAAFAPAAAE"
    "PKLFGGFNSSDTVTSPQRAGPLAGGVTTFVALYDYESRTETDLSFKKGERLQIVNNTEGD"
    "WWLAHSLSTGQTGYIPSNYVAPSDSIQAEEWYFGKITRRESERLLLNAENPRGTFLVRES"
    "ETTKGAYCLSVSDFDNAKGLNVKHYKIRKLDSGGFYITSRTQFNSLQQLVAYYSKHADGL"
    "CHRLTTVCPTSKPQTQGLAKDAWEIPRESLRLEVKLGQGCFGEVWMGTWNGTTRVAIKTL"
    "KPGTMSPEAFLQEAQVMKKLRHEKLVQLYAVVSEEPIYIVTEYMSKGSLLDFLKGETGKY"
    "LRLPQLVDMAAQIASGMAYVERMNYVHRDLRAANILVGENLVCKVADFGLARLIEDNEYT"
    "ARQGAKFPIKWTAPEAALYGRFTIKSDVWSFGILLTELTTKGRVPYPGMVNREVLDQVER"
    "GYRMPCPPECPESLHDLMCQCWRKEPEERPTFEYLQAFLEDYFTSTEPQYQPGENL"
)

SRC_CONSTRUCTS = ("FL", "KD")

SRC_FITNESS_READOUTS = ("kinase", "abundance")

SRC_MOCHI_TRAITS = ("Activity", "Folding")

SRC_REFERENCE_IDS = {
    "FL": "c-Src_full_length_UNIPROT_P12931",
    "KD": "c-Src_KD_D261_L536_UNIPROT_P12931"
}

SRC_REFERENCE_FIRST_POSITIONS = {
    "FL": 1,
    "KD": 261
}

SRC_REFERENCE_SCOPES = {
    "FL": "Full-length c-Src, residues 1-536 (mutated positions 268-536)",
    "KD": "Kinase domain c-Src, residues D261-L536 (mutated positions 268-536)"
}


def read_src_reference(reference_fasta: str | Path, construct: str) -> str:
    """Read and validate the canonical 536-aa human c-Src reference sequence.

    Parameters
    ----------
    reference_fasta : str or Path
        Path to a FASTA file containing canonical human c-Src (UniProt
        ``P12931``, 536 aa).
    construct : str
        Experimental construct identifier (``"FL"`` for residues 1-536 or
        ``"KD"`` for residues D261-L536).

    Returns
    -------
    str
        Validated reference sequence for ``construct``.

    Raises
    ------
    ValueError
        If ``construct`` is unsupported or ``reference_fasta`` does not contain
        exactly one sequence matching canonical human c-Src (``P12931``).
    """
    if construct not in SRC_CONSTRUCTS:
        raise ValueError(f"Unsupported Src construct: {construct!r}. Expected one of {SRC_CONSTRUCTS}")
    reference_sequences = tuple(str(sequence) for sequence in load_sequences_from_fasta(reference_fasta, ProteinSequence, alphabet=None, header_func=None, allow_duplicates=False).values())
    if len(reference_sequences) != 1:
        raise ValueError(f"Src reference_fasta must contain exactly one sequence, got {len(reference_sequences)}")
    sequence = reference_sequences[0]
    if sequence != SRC_SEQUENCE:
        raise ValueError("Src reference_fasta must contain the canonical 536-residue human c-Src sequence (UniProt P12931)")
    return sequence if construct == "FL" else sequence[260:]


@pipeline_step
def prepare_src_fitness(table: pd.DataFrame, reference_fasta: str | Path, construct: str, mutation_column: str) -> pd.DataFrame:
    """Attach the validated Src construct reference and comma-join variant tokens.

    Parameters
    ----------
    table : pd.DataFrame
        Extracted Src fitness DataFrame.
    reference_fasta : str or Path
        Path to a FASTA file containing canonical human c-Src (``P12931``).
    construct : str
        Experimental construct identifier (``"FL"`` or ``"KD"``).
    mutation_column : str
        Column containing whitespace-separated Src mutation annotations.

    Returns
    -------
    pd.DataFrame
        Copy of ``table`` with ``name``, ``wt_seq``, and comma-delimited
        ``mutation_column``.
    """
    ref_seq = read_src_reference(reference_fasta, construct)
    return table.assign(
        name=SRC_REFERENCE_IDS[construct],
        wt_seq=ref_seq,
        **{mutation_column: table[mutation_column].str.split().str.join(",")}
    )


@pipeline_step
def prepare_src_mochi(table: pd.DataFrame, reference_fasta: str | Path, construct: str, mutation_column: str, trait_column: str) -> pd.DataFrame:
    """Validate the MoCHI trait column, attach the Src reference, and format IDs.

    Parameters
    ----------
    table : pd.DataFrame
        Extracted Src MoCHI weights DataFrame.
    reference_fasta : str or Path
        Path to a FASTA file containing canonical human c-Src (``P12931``).
    construct : str
        Experimental construct identifier (``"FL"`` or ``"KD"``).
    mutation_column : str
        Column containing MoCHI mutation identifiers relative to E268.
    trait_column : str
        Column containing the MoCHI trait name (``"Activity"`` or ``"Folding"``).

    Returns
    -------
    pd.DataFrame
        Copy of ``table`` with ``name``, ``wt_seq``, and comma-delimited
        ``mutation_column``.

    Raises
    ------
    ValueError
        If ``trait_column`` is missing or does not specify a single supported
        MoCHI trait (``"Activity"`` or ``"Folding"``).
    """
    if trait_column not in table.columns:
        raise ValueError(f"Missing required MoCHI trait column: {trait_column!r}")
    traits = table[trait_column].dropna().unique()
    if len(traits) != 1 or traits[0] not in SRC_MOCHI_TRAITS:
        raise ValueError(f"Expected a single MoCHI trait in {SRC_MOCHI_TRAITS}, got {traits.tolist()!r}")
    ref_seq = read_src_reference(reference_fasta, construct)
    return table.assign(
        name=SRC_REFERENCE_IDS[construct],
        wt_seq=ref_seq,
        **{mutation_column: table[mutation_column].str.split().str.join(",")}
    )
