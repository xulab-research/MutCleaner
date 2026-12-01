import pandas as pd

from mutcleaner.cleaners import clean_phoq_dataset, create_phoq_cleaner


def test_phoq_cleaner_exports_expected_variants(tmp_path):
    fasta_path = tmp_path / "reference.fasta"
    fasta_path.write_text(">test\n" + "A" * 289 + "\n")
    table = pd.DataFrame({"Variants": ["AAAA", "AAAV", "AAVA"], "Fitness": [4.0, 1.0, 0.0]})
    pipeline, dataset = clean_phoq_dataset(create_phoq_cleaner(table, reference_fasta=fasta_path))
    dataset.save(tmp_path / "out", save_type="mutcleaner")
    result = pd.read_csv(tmp_path / "out/PhoQ/data.csv").set_index("mutation_name")
    assert result["label"].to_dict() == {"A288V": 0.25, "A287V": 0.0}
