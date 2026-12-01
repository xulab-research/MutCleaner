import pandas as pd

from mutcleaner.cleaners import clean_trpb_3site_dataset, create_trpb_3site_cleaner


def test_trpb_3site_cleaner_exports_expected_variants(tmp_path):
    table = pd.DataFrame({"lib": ["LibA", "LibA", "LibB", "LibB"], "AAs": ["AET", "VET", "ETG", "VTG"], "fitness": [2.0, 3.0, 8.0, 5.0]})
    pipeline, dataset = clean_trpb_3site_dataset(create_trpb_3site_cleaner(table))
    dataset.save(tmp_path, save_type="mutcleaner")
    assert pd.read_csv(tmp_path / "LibA/data.csv")[["mutation_name", "label"]].values.tolist() == [["A103V", 1.0]]
    assert pd.read_csv(tmp_path / "LibB/data.csv")[["mutation_name", "label"]].values.tolist() == [["E104V", -3.0]]
