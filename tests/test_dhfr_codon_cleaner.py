import pandas as pd

from mutcleaner.cleaners import clean_dhfr_codon_dataset, create_dhfr_codon_cleaner


def test_dhfr_codon_cleaner_exports_expected_variants(tmp_path):
    table = pd.DataFrame({"SV": ["GCCGATCTC", "GCTGATCTC", "TAAGATCTC"], "m": [0.0, 2.0, 10.0]})
    pipeline, dataset = clean_dhfr_codon_dataset(create_dhfr_codon_cleaner(table))
    dataset.save(tmp_path, save_type="mutcleaner")
    assert pd.read_csv(tmp_path / "folA/data.csv")[["mutation_name", "label"]].values.tolist() == [["GCC0GCT", 2.0]]
