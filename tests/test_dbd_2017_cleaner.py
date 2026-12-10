import json

import pandas as pd
import pytest

from mutcleaner import MutationDataset
from mutcleaner.cleaners import (
    DBD2017CleanerConfig,
    clean_dbd_2017_dataset,
    create_dbd_2017_cleaner
)
from mutcleaner.cleaners.basic_cleaners import (
    add_columns,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    infer_mutations_from_sequences,
    read_dataset
)
from mutcleaner.cleaners.dbd_2017_custom_cleaners import expand_dbd_variants


def test_dbd_2017_cleaner_backgrounds_assays_qc_and_artifacts(tmp_path):
    table_11p = tmp_path / "dt_output_11P.csv"
    pd.DataFrame({
        "AAseq": ["EGKA", "GSKV", "EAKA", "KAAI", "A*KA", "AAAA", "CCCC"],
        "ERE.pooled.cfu": [520.9, 294.8, 120.0, 14.9, 50.0, 80.0, 60.0],
        "ERE.pooled.meanF": [8.44, 5.01, 6.25, 7.10, 4.95, float("nan"), float("inf")],
        "SRE.pooled.cfu": [2.55, 228.7, 15.0, 40.0, 50.0, 10.0, 90.0],
        "SRE.pooled.meanF": [4.95, 6.98, 5.12, 8.15, 4.90, 5.00, 5.20]
    }).to_csv(table_11p, index=False)

    ere_pipeline = create_dbd_2017_cleaner(table_11p, config={"background": "AncSR1+11P", "response_element": "ERE", "num_workers": 1})
    assert [step.function for step in ere_pipeline.delayed_steps] == [
        read_dataset,
        extract_and_rename_columns,
        add_columns,
        convert_data_types,
        filter_and_clean_data,
        expand_dbd_variants,
        infer_mutations_from_sequences,
        convert_to_mutation_dataset_format
    ]

    ere_pipeline, ere_dataset = clean_dbd_2017_dataset(ere_pipeline)
    assert isinstance(ere_dataset, MutationDataset)
    assert list(ere_dataset.reference_sequences) == ["AncSR1_11P_DBD"]
    ref_11p = str(ere_dataset.reference_sequences["AncSR1_11P_DBD"])
    assert len(ref_11p) == 82
    assert ref_11p[21] == "L"
    assert ref_11p[24:29] == "EGCKA"
    assert [str(mutation_set) for mutation_set in ere_dataset.mutation_sets] == ["E24G,G25S,A28V", "G25A"]
    assert list(ere_dataset.mutation_set_labels.values()) == pytest.approx([5.01, 6.25])
    assert ere_dataset.metadata["measured_property"] == "Activity"
    assert ere_dataset.metadata["label_direction"] == "higher_is_more"
    assert "ERE2-yeGFP" in ere_dataset.metadata["assay"]
    assert all(isinstance(artifact, pd.DataFrame) for artifact in ere_pipeline.artifacts.values())
    assert len(ere_pipeline.get_artifact("filter_and_clean_data.failed")) == 5

    sre_config_path = tmp_path / "dbd_sre_config.json"
    sre_config_path.write_text(json.dumps({"background": "AncSR1+11P", "response_element": "SRE", "num_workers": 1}), encoding="utf-8")
    sre_pipeline, sre_dataset = clean_dbd_2017_dataset(create_dbd_2017_cleaner(table_11p, config=sre_config_path))
    assert [str(mutation_set) for mutation_set in sre_dataset.mutation_sets] == ["E24G,G25S,A28V", "G25A", "E24K,G25A,K27A,A28I", "E24C,G25C,K27C,A28C"]
    assert list(sre_dataset.mutation_set_labels.values()) == pytest.approx([6.98, 5.12, 8.15, 5.20])
    assert "SRE2-yeGFP" in sre_dataset.metadata["assay"]
    assert all(isinstance(artifact, pd.DataFrame) for artifact in sre_pipeline.artifacts.values())

    table_sr1 = tmp_path / "dt_output_SR1.csv"
    pd.DataFrame({
        "AAseq": ["EGKA", "GSKV"],
        "ERE.pooled.cfu": [28.1, 768.3],
        "ERE.pooled.meanF": [6.10, 5.02],
        "SRE.pooled.cfu": [6.86, 393.8],
        "SRE.pooled.meanF": [5.97, 5.16]
    }).to_csv(table_sr1, index=False)

    sr1_pipeline, sr1_dataset = clean_dbd_2017_dataset(create_dbd_2017_cleaner(table_sr1, config={"background": "AncSR1", "response_element": "SRE", "num_workers": 1}))
    assert list(sr1_dataset.reference_sequences) == ["AncSR1_DBD"]
    ref_sr1 = str(sr1_dataset.reference_sequences["AncSR1_DBD"])
    assert len(ref_sr1) == 82
    assert ref_sr1[21] == "W"
    assert ref_sr1[24:29] == "EGCKA"
    assert [str(mutation_set) for mutation_set in sr1_dataset.mutation_sets] == ["E24G,G25S,A28V"]
    assert list(sr1_dataset.mutation_set_labels.values()) == pytest.approx([5.16])
    assert sr1_dataset.metadata["reference_accession"] == "GenBank AJC02122.1; PDB 4OLN"
    assert all(isinstance(artifact, pd.DataFrame) for artifact in sr1_pipeline.artifacts.values())


def test_dbd_2017_cleaner_rejects_invalid_inputs_and_mismatches(tmp_path):
    with pytest.raises(TypeError, match="data_path"):
        create_dbd_2017_cleaner(pd.DataFrame(), config=None)
    with pytest.raises(TypeError, match="config"):
        create_dbd_2017_cleaner(tmp_path / "dt_output_11P.csv", config=123)
    with pytest.raises(ValueError, match="conflicts with config.background"):
        create_dbd_2017_cleaner(tmp_path / "dt_output_11P.csv", config=DBD2017CleanerConfig(background="AncSR1"))
    with pytest.raises(ValueError, match="conflicts with config.background"):
        create_dbd_2017_cleaner(tmp_path / "dt_output_SR1.csv", config=DBD2017CleanerConfig(background="AncSR1+11P"))
    with pytest.raises(ValueError, match="background"):
        DBD2017CleanerConfig(background="AncSR2")
    with pytest.raises(ValueError, match="response_element"):
        DBD2017CleanerConfig(response_element="GRE")
    with pytest.raises(ValueError, match="min_cfu"):
        DBD2017CleanerConfig(min_cfu=-1.0)
    assert DBD2017CleanerConfig().background == "AncSR1+11P"
    assert DBD2017CleanerConfig().response_element == "ERE"
    assert DBD2017CleanerConfig().min_cfu == 15.0
