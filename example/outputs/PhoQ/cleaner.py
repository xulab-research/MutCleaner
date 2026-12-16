"""MutCleaner generated cleaner (mutcleaner).

Reproduce the complete original cleaning task, including all its outputs.
Usage: python cleaner.py INPUT_PATH NEW_OUTPUT_PATH
Use the same MutCleaner build on PATH. Source builds can differ from PyPI
releases with the same version. Edit any dependency paths below as needed.
"""

import argparse
import subprocess
import tempfile

from pathlib import Path

# MutCleaner version: 0.9.0
# Git commit: unavailable
# Original input: '/data1011/yangendi/project_Mutcleaner/example/inputs/PhoQ.xlsx'
# Original output: '/data1011/yangendi/project_Mutcleaner/example/outputs'
# Result path: 'PhoQ'
# Reference ID: 'PhoQ'
# Label column: 'fitness_wt_ratio'
# Conditions: {}
# Steps: read, custom, resolve_references_and_variants, select_labels, save_and_verify_standard
# Rows: 140517 input, 0 invalid, 0 filtered, 1 WT or unchanged, 0 invalid label, 0 merged, 0 unselected, 140516 exported, 0 export failures
# Verification: reference=passed, variant_sequences=passed, labels=passed, readback=passed, export=passed
# Custom cleaner SHA-256: 48a2f7cb2168ebf5f97b7e23714f1d78cf7cc14b68515a042dd66e3de86e7b89
# Custom cleaner: 140517 to 140517 rows, 2 to 4 columns

reference_fasta_path = str(Path(__file__).resolve().parents[2] / "inputs" / "phoq_P23837.fasta")

custom_source = b'import pandas as pd\n\n\ndef custom_cleaner(df):\n    variants = df["Variants"].astype("string")\n    fitness = pd.to_numeric(df["Fitness"])\n    baseline = fitness.loc[variants.eq("AVST")].item()\n    mutation = pd.Series("", index=df.index, dtype="string")\n    for index, (residue, position) in enumerate(zip("AVST", (284, 285, 288, 289))):\n        replacement = variants.str[index]\n        token = (residue + str(position) + replacement + ",").where(replacement.ne(residue), "")\n        mutation = mutation + token\n    mutation = mutation.str.rstrip(",").replace("", "WT")\n    return df.assign(mutation=mutation, fitness_wt_ratio=fitness / baseline)\n'

cleaning_options = [
    '--format', 'xlsx',
    '--sheet', 'Sheet1',
    '--reference-id', 'PhoQ',
    '--reference-fasta', reference_fasta_path,
    '--mutation-column', 'mutation',
    '--offset', '1',
    '--mutation-separator', ',',
    '--sequence-type', 'protein',
    '--workers', '1',
    '--label-column', 'fitness_wt_ratio',
    '--wild-type-marker', 'WT',
    '--save-format', 'mutcleaner',
]

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Reproduce the complete MutCleaner cleaning task.")
    parser.add_argument("input_path")
    parser.add_argument("output_path", help="New output directory")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temporary_directory:
        custom_path = Path(temporary_directory) / "custom.py"
        custom_path.write_bytes(custom_source)
        subprocess.run(["mutcleaner", "clean", *cleaning_options, "--custom-cleaner", str(custom_path), "--", args.input_path, args.output_path], check=True)
