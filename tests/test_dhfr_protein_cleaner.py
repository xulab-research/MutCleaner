import pandas as pd

from mutcleaner.cleaners import clean_dhfr_protein_dataset, create_dhfr_protein_cleaner


def test_dhfr_protein_cleaner_exports_expected_variants(tmp_path):
    table = pd.DataFrame({"SV": ["GCCGATCTC", "GCTGATCTC", "GTCGATCTC", "GTTGATCTC", "TAAGATCTC"], "m": [0.0, 100.0, 2.0, 4.0, 100.0]})
    pipeline, dataset = clean_dhfr_protein_dataset(create_dhfr_protein_cleaner(table))
    dataset.save(tmp_path, save_type="mutcleaner")
    assert pd.read_csv(tmp_path / "folA/data.csv")[["mutation_name", "label"]].values.tolist() == [["A0V", 3.0]]
