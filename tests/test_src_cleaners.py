import json

import pandas as pd
import pytest

from mutcleaner import MutationDataset
from mutcleaner.cleaners import (
    SrcFitnessCleanerConfig,
    SrcMoCHICleanerConfig,
    clean_src_fitness_dataset,
    clean_src_mochi_dataset,
    create_src_fitness_cleaner,
    create_src_mochi_cleaner
)
from mutcleaner.cleaners.basic_cleaners import (
    add_columns,
    apply_mutations_to_sequences,
    average_labels_by_name,
    convert_data_types,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    filter_and_clean_data,
    read_dataset,
    remap_mutation_positions_by_name,
    validate_mutations
)


def test_src_fitness_cleaner_fl_and_kd_coordinates_and_artifacts(tmp_path):
    table_path = tmp_path / "GSE247740_Fitness_scores.txt"
    pd.DataFrame({
        "variant_name": ["WT", "E268A", "E268A", "L536Y E268A", "R321*", "E268C"],
        "FL_kinase_fitness_scaled": [-0.0004, 0.2, 0.4, -0.5, 0.3, float("nan")],
        "FL_abundance_fitness_scaled": [0.003, -0.1, -0.3, 0.25, -0.4, -0.2],
        "KD_kinase_fitness_scaled": [0.0008, 0.5, 0.7, -0.2, 0.4, float("inf")],
        "KD_abundance_fitness_scaled": [0.0012, -0.2, -0.4, 0.1, -0.8, 0.05]
    }).to_csv(table_path, sep="\t", index=False)

    fl_pipeline = create_src_fitness_cleaner(table_path, config={"construct": "FL", "fitness_readout": "kinase"})
    assert [step.function for step in fl_pipeline.delayed_steps] == [
        read_dataset,
        extract_and_rename_columns,
        add_columns,
        convert_data_types,
        filter_and_clean_data,
        remap_mutation_positions_by_name,
        validate_mutations,
        average_labels_by_name,
        apply_mutations_to_sequences,
        convert_to_mutation_dataset_format
    ]

    fl_pipeline, fl_dataset = clean_src_fitness_dataset(fl_pipeline)
    assert isinstance(fl_dataset, MutationDataset)
    assert list(fl_dataset.reference_sequences) == ["c-Src_full_length_UNIPROT_P12931"]
    assert len(fl_dataset.reference_sequences["c-Src_full_length_UNIPROT_P12931"]) == 536
    assert [str(mutation_set) for mutation_set in fl_dataset.mutation_sets] == ["E267A", "E267A,L535Y"]
    assert list(fl_dataset.mutation_set_labels.values()) == pytest.approx([0.3, -0.5])
    assert fl_dataset.metadata["measured_property"] == "Activity"
    assert fl_dataset.metadata["label_direction"] == "higher_is_less"
    assert all(isinstance(artifact, pd.DataFrame) for artifact in fl_pipeline.artifacts.values())
    assert len(fl_pipeline.get_artifact("filter_and_clean_data.failed")) == 3

    kd_pipeline = create_src_fitness_cleaner(table_path, config={"construct": "KD", "fitness_readout": "abundance"})
    kd_pipeline, kd_dataset = clean_src_fitness_dataset(kd_pipeline)
    assert list(kd_dataset.reference_sequences) == ["c-Src_KD_D261_L536_UNIPROT_P12931"]
    assert str(kd_dataset.reference_sequences["c-Src_KD_D261_L536_UNIPROT_P12931"]).startswith("DAWEIPRESL")
    assert len(kd_dataset.reference_sequences["c-Src_KD_D261_L536_UNIPROT_P12931"]) == 276
    assert [str(mutation_set) for mutation_set in kd_dataset.mutation_sets] == ["E7A", "E7A,L275Y", "E7C"]
    assert list(kd_dataset.mutation_set_labels.values()) == pytest.approx([-0.3, 0.1, 0.05])
    assert kd_dataset.metadata["measured_property"] == "Expression"
    assert kd_dataset.metadata["label_direction"] == "higher_is_more"
    assert all(isinstance(artifact, pd.DataFrame) for artifact in kd_pipeline.artifacts.values())


@pytest.mark.parametrize("construct,trait,expected_ref_id,expected_property,expected_positions", [
    ("FL", "Folding", "c-Src_full_length_UNIPROT_P12931", "Stability", ["E267A", "L535Y"]),
    ("KD", "Activity", "c-Src_KD_D261_L536_UNIPROT_P12931", "Activity", ["E7A", "L275Y"])
])
def test_src_mochi_cleaner_coordinates_metadata_and_artifacts(tmp_path, construct, trait, expected_ref_id, expected_property, expected_positions):
    weights_path = tmp_path / f"GSE247740_{construct}_weights_{trait}.txt"
    pd.DataFrame({
        "id": ["WT", "E1A", "L269Y"],
        "mean_kcal/mol": [-1.5, 0.85, -0.42],
        "trait_name": [trait, trait, trait]
    }).to_csv(weights_path, sep="\t", index=False)

    config_path = tmp_path / "mochi_config.json"
    config_path.write_text(json.dumps({"construct": construct}), encoding="utf-8")

    pipeline = create_src_mochi_cleaner(weights_path, config=config_path)
    assert [step.function for step in pipeline.delayed_steps] == [
        read_dataset,
        extract_and_rename_columns,
        add_columns,
        convert_data_types,
        filter_and_clean_data,
        remap_mutation_positions_by_name,
        validate_mutations,
        apply_mutations_to_sequences,
        convert_to_mutation_dataset_format
    ]

    pipeline, dataset = clean_src_mochi_dataset(pipeline)
    assert list(dataset.reference_sequences) == [expected_ref_id]
    assert [str(mutation_set) for mutation_set in dataset.mutation_sets] == expected_positions
    assert list(dataset.mutation_set_labels.values()) == pytest.approx([0.85, -0.42])
    assert dataset.metadata["measured_property"] == expected_property
    assert dataset.metadata["label_direction"] == "lower_is_more"
    assert dataset.metadata["source_data_url"] == f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247740/suppl/GSE247740_{construct}_weights_{trait}.txt.gz"
    assert all(isinstance(artifact, pd.DataFrame) for artifact in pipeline.artifacts.values())


def test_src_cleaners_reject_invalid_inputs_and_mismatches(tmp_path):
    with pytest.raises(TypeError, match="data_path"):
        create_src_fitness_cleaner(pd.DataFrame(), config=None)
    with pytest.raises(TypeError, match="config"):
        create_src_fitness_cleaner(tmp_path / "scores.tsv", config=123)
    with pytest.raises(TypeError, match="data_path"):
        create_src_mochi_cleaner(pd.DataFrame(), config=None)
    with pytest.raises(ValueError, match="conflicts with config.construct"):
        create_src_mochi_cleaner(tmp_path / "GSE247740_KD_weights_Activity.txt.gz", config=SrcMoCHICleanerConfig(construct="FL"))

    bad_trait_path = tmp_path / "bad_trait.tsv"
    pd.DataFrame({"id": ["E1A"], "mean_kcal/mol": [0.5], "trait_name": ["Unknown"]}).to_csv(bad_trait_path, sep="\t", index=False)
    with pytest.raises(ValueError, match="MoCHI trait"):
        clean_src_mochi_dataset(create_src_mochi_cleaner(bad_trait_path, config=SrcMoCHICleanerConfig(construct="FL")))
    assert SrcFitnessCleanerConfig().construct == "FL"
    assert SrcFitnessCleanerConfig().fitness_readout == "kinase"
