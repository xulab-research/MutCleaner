import json

import pandas as pd
import pytest

from mutcleaner import MutationDataset
from mutcleaner.cleaners import ParD3ThreeSiteCleanerConfig, clean_pard3_3site_dataset, create_pard3_3site_cleaner


def test_pard3_3site_cleaner_csv_gz_and_wt_subtraction(tmp_path):
    source = tmp_path / "GSE153897_Variant_fitness.csv.gz"
    table = pd.DataFrame({
        "Variant": ["DKE", "ILK", "DLE", "AAA"],
        "W_ParE3": [1.0, 0.05, 0.9, 0.6],
        "W_ParE2": [0.220930382, 1.0, 0.75, float("nan")]
    })
    table.to_csv(source, index=False, compression="gzip")

    pipeline = create_pard3_3site_cleaner(source, config=None)
    pipeline, dataset = clean_pard3_3site_dataset(pipeline)

    assert isinstance(dataset, MutationDataset)
    assert list(dataset.reference_sequences) == ["ParD3"]
    assert len(str(dataset.reference_sequences["ParD3"])) == 93
    assert [str(mutation_set) for mutation_set in dataset.mutation_sets] == ["D60I,K63L,E79K", "K63L"]
    assert list(dataset.mutation_set_labels.values()) == pytest.approx([1.0 - 0.220930382, 0.75 - 0.220930382])
    assert len(pipeline.get_artifact("filter_and_clean_data.failed")) == 1
    assert dataset.metadata["source_doi"] == "10.7554/eLife.60924"
    assert dataset.metadata["measured_property"] == "Organismal Fitness"


@pytest.mark.parametrize("use_json", [False, True])
def test_pard3_3site_cleaner_accepts_dataframe_and_config(tmp_path, use_json):
    table = pd.DataFrame({
        "Variant": ["DKE", "DKK"],
        "W_ParE2": [0.2, 0.8]
    })
    config = {"num_workers": 1, "pipeline_name": "ParD3 Custom"}
    if use_json:
        config_path = tmp_path / "pard3_config.json"
        config_path.write_text(json.dumps(config), encoding="utf-8")
        config = config_path

    pipeline, dataset = clean_pard3_3site_dataset(create_pard3_3site_cleaner(table, config=config))
    assert pipeline.name == "ParD3 Custom"
    assert [str(mutation_set) for mutation_set in dataset.mutation_sets] == ["E79K"]
    assert list(dataset.mutation_set_labels.values()) == pytest.approx([0.6])
    assert ParD3ThreeSiteCleanerConfig().pipeline_name == "ParD3-3site"
