import pandas as pd

from mutcleaner.cleaners import clean_tev_protease_dataset, create_tev_protease_cleaner


def test_tev_protease_cleaner_exports_expected_variants(tmp_path):
    fasta_path = tmp_path / "reference.fasta"
    fasta_path.write_text(">test\nACD\n")
    table = pd.DataFrame({"Complete Sequence": ["ACD", "ADD"], "Fitness Mean": [0.5, 0.75]})
    pipeline, dataset = clean_tev_protease_dataset(create_tev_protease_cleaner(table, reference_fasta=fasta_path))
    dataset.save(tmp_path / "out", save_type="mutcleaner")
    assert pd.read_csv(tmp_path / "out/TEV_wt_sequence/data.csv")[["mutation_name", "label"]].values.tolist() == [["C1D", 0.25]]
