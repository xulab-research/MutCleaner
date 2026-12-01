import pandas as pd

from mutcleaner.cleaners import clean_pard3_3site_dataset, create_pard3_3site_cleaner


def test_pard3_3site_cleaner_exports_expected_variants(tmp_path):
    table = pd.DataFrame({"Variant": ["DKE", "AKE"], "W_ParE3": [1.0, 1.25], "W_ParE2": [0.25, 0.125]})
    for column, expected in (("W_ParE3", 0.25), ("W_ParE2", -0.125)):
        pipeline, dataset = clean_pard3_3site_dataset(create_pard3_3site_cleaner(table, config={"label_column": column}))
        output_path = tmp_path / column
        dataset.save(output_path, save_type="mutcleaner")
        assert pd.read_csv(output_path / "ParD3/data.csv")[["mutation_name", "label"]].values.tolist() == [["D60A", expected]]
