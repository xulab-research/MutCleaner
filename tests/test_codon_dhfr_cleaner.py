import json

import pandas as pd
import pytest

import mutcleaner
from mutcleaner import MutationDataset
from mutcleaner.cleaners import CodonDHFRCleanerConfig, clean_codon_dhfr_dataset, create_codon_dhfr_cleaner


def test_codon_dhfr_cleaner_csv_filtering_and_coordinates(tmp_path):
    source = tmp_path / "fitness_data_wt.csv"
    table = pd.DataFrame({
        "SV": ["GCCGATCTC", "AAAAAAAAA", "GCAGACCTG", "TAAGATCTC", "GCCGATTAG", "GCCGATCTT", "GCCGATCTA"],
        "m": [0.0, -0.733843, -0.075535, -0.72, 0.22, float("nan"), float("inf")]
    })
    table.to_csv(source, index=False)

    pipeline = create_codon_dhfr_cleaner(source, config=None)
    pipeline, dataset = clean_codon_dhfr_dataset(pipeline)

    assert isinstance(dataset, MutationDataset)
    assert list(dataset.reference_sequences) == ["folA"]
    assert len(str(dataset.reference_sequences["folA"])) == 477
    assert [str(mutation_set) for mutation_set in dataset.mutation_sets] == [
        "GCC25AAA,GAT26AAA,CTC27AAA",
        "GCC25GCA,GAT26GAC,CTC27CTG"
    ]
    assert list(dataset.mutation_set_labels.values()) == pytest.approx([-0.733843, -0.075535])
    assert len(pipeline.get_artifact("filter_and_clean_data.failed")) == 5
    assert dataset.metadata["source_doi"] == "10.1126/science.adh3860"
    assert dataset.metadata["measured_property"] == "Organismal Fitness"
    assert dataset.metadata["label_unit"] == "per generation"


@pytest.mark.parametrize("use_json", [False, True])
def test_codon_dhfr_cleaner_accepts_dataframe_and_config(tmp_path, use_json):
    table = pd.DataFrame({
        "SV": ["GCCGATCTC", "ACCGATCTC"],
        "m": [0.0, 0.42]
    })
    config = {"num_workers": 1, "pipeline_name": "Codon DHFR Custom"}
    if use_json:
        config_path = tmp_path / "codon_dhfr_config.json"
        config_path.write_text(json.dumps(config), encoding="utf-8")
        config = config_path

    pipeline, dataset = clean_codon_dhfr_dataset(create_codon_dhfr_cleaner(table, config=config))
    assert pipeline.name == "Codon DHFR Custom"
    assert [str(mutation_set) for mutation_set in dataset.mutation_sets] == ["GCC25ACC"]
    assert list(dataset.mutation_set_labels.values()) == pytest.approx([0.42])
    assert CodonDHFRCleanerConfig().pipeline_name == "Codon-DHFR"
    assert hasattr(mutcleaner, "codon_dhfr_cleaner")


def test_codon_dhfr_cleaner_invalid_inputs():
    with pytest.raises(TypeError):
        create_codon_dhfr_cleaner(pd.DataFrame({"SV": [], "m": []}), config=123)
    with pytest.raises(TypeError):
        create_codon_dhfr_cleaner(123, config=None)
