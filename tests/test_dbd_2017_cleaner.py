import pandas as pd

from mutcleaner.cleaners import clean_dbd_2017_dataset, create_dbd_2017_cleaner


def test_dbd_2017_cleaner_exports_expected_variants(tmp_path):
    table = pd.DataFrame({"reference_id": ["AncSR1+11P", "AncSR1+11P", "AncSR1+11P"], "variant5": ["EGCKA", "EACKA", "AGCKA"], "meanF_pooled": [8.0, 6.0, 3.0], "mutations": ["WT", "G26A", "E25V"]})
    pipeline, dataset = clean_dbd_2017_dataset(create_dbd_2017_cleaner(table))
    dataset.save(tmp_path, save_type="mutcleaner")
    assert pd.read_csv(tmp_path / "AncSR1+11P/data.csv")[["mutation_name", "label"]].values.tolist() == [["G1A", -2.0]]
