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
from mutcleaner.cleaners.src_custom_cleaners import SRC_REFERENCE_IDS, SRC_SEQUENCE


@pytest.fixture
def src_reference_fasta(tmp_path):
    fasta_path = tmp_path / "P12931.fasta"
    fasta_path.write_text(f">sp|P12931|SRC_HUMAN\n{SRC_SEQUENCE}\n", encoding="utf-8")
    return fasta_path


def test_src_fitness_cleaner_fl_and_kd_coordinates_and_artifacts(tmp_path, src_reference_fasta):
    table_path = tmp_path / "GSE247740_Fitness_scores.txt"
    pd.DataFrame({
        "variant_name": ["WT", "E268A", "E268A", "L536Y E268A", "R321*", "E268C"],
        "FL_kinase_fitness_scaled": [-0.0004, 0.2, 0.4, -0.5, 0.3, float("nan")],
        "FL_abundance_fitness_scaled": [0.003, -0.1, -0.3, 0.25, -0.4, -0.2],
        "KD_kinase_fitness_scaled": [0.0008, 0.5, 0.7, -0.2, 0.4, float("inf")],
        "KD_abundance_fitness_scaled": [0.0012, -0.2, -0.4, 0.1, -0.8, 0.05]
    }).to_csv(table_path, sep="\t", index=False)

    fl_pipeline = create_src_fitness_cleaner(table_path, config={"construct": "FL", "fitness_readout": "kinase"}, reference_fasta=src_reference_fasta)
    fl_pipeline, fl_dataset = clean_src_fitness_dataset(fl_pipeline)
    assert isinstance(fl_dataset, MutationDataset)
    assert list(fl_dataset.reference_sequences) == [SRC_REFERENCE_IDS["FL"]]
    assert len(fl_dataset.reference_sequences[SRC_REFERENCE_IDS["FL"]]) == 536
    assert [str(mutation_set) for mutation_set in fl_dataset.mutation_sets] == ["E267A", "E267A,L535Y"]
    assert list(fl_dataset.mutation_set_labels.values()) == pytest.approx([0.3, -0.5])
    assert fl_dataset.metadata["measured_property"] == "Activity"
    assert fl_dataset.metadata["label_direction"] == "higher_is_less"
    assert all(isinstance(artifact, pd.DataFrame) for artifact in fl_pipeline.artifacts.values())
    assert len(fl_pipeline.get_artifact("filter_and_clean_data.failed")) == 3

    kd_pipeline = create_src_fitness_cleaner(table_path, config={"construct": "KD", "fitness_readout": "abundance"}, reference_fasta=src_reference_fasta)
    kd_pipeline, kd_dataset = clean_src_fitness_dataset(kd_pipeline)
    assert list(kd_dataset.reference_sequences) == ["c-Src_KD_D261_L536_UNIPROT_P12931"]
    assert str(kd_dataset.reference_sequences["c-Src_KD_D261_L536_UNIPROT_P12931"]).startswith("DAWEIPRESL")
    assert len(kd_dataset.reference_sequences["c-Src_KD_D261_L536_UNIPROT_P12931"]) == 276
    assert [str(mutation_set) for mutation_set in kd_dataset.mutation_sets] == ["E7A", "E7A,L275Y", "E7C"]
    assert list(kd_dataset.mutation_set_labels.values()) == pytest.approx([-0.3, 0.1, 0.05])
    assert kd_dataset.metadata["measured_property"] == "Expression"
    assert kd_dataset.metadata["label_direction"] == "higher_is_more"
    assert all(isinstance(artifact, pd.DataFrame) for artifact in kd_pipeline.artifacts.values())


@pytest.mark.parametrize("construct,trait,expected_property,expected_positions", [
    ("FL", "Folding", "Stability", ["E267A", "L535Y"]),
    ("KD", "Activity", "Activity", ["E7A", "L275Y"])
])
def test_src_mochi_cleaner_coordinates_metadata_and_artifacts(tmp_path, src_reference_fasta, construct, trait, expected_property, expected_positions):
    weights_path = tmp_path / f"GSE247740_{construct}_weights_{trait}.txt"
    pd.DataFrame({
        "id": ["WT", "E1A", "L269Y"],
        "mean_kcal/mol": [-1.5, 0.85, -0.42],
        "trait_name": [trait, trait, trait]
    }).to_csv(weights_path, sep="\t", index=False)

    config_path = tmp_path / "mochi_config.json"
    config_path.write_text(json.dumps({"construct": construct}), encoding="utf-8")

    pipeline = create_src_mochi_cleaner(weights_path, config=config_path, reference_fasta=src_reference_fasta)
    pipeline, dataset = clean_src_mochi_dataset(pipeline)
    assert list(dataset.reference_sequences) == [SRC_REFERENCE_IDS[construct]]
    assert [str(mutation_set) for mutation_set in dataset.mutation_sets] == expected_positions
    assert list(dataset.mutation_set_labels.values()) == pytest.approx([0.85, -0.42])
    assert dataset.metadata["measured_property"] == expected_property
    assert dataset.metadata["label_direction"] == "lower_is_more"
    assert dataset.metadata["source_table"] == f"GSE247740_{construct}_weights_{trait}.txt.gz"
    assert all(isinstance(artifact, pd.DataFrame) for artifact in pipeline.artifacts.values())


def test_src_cleaners_reject_invalid_inputs_and_mismatches(tmp_path, src_reference_fasta):
    with pytest.raises(TypeError, match="data_path"):
        create_src_fitness_cleaner(pd.DataFrame(), config=None, reference_fasta=src_reference_fasta)
    with pytest.raises(TypeError, match="config"):
        create_src_fitness_cleaner(tmp_path / "scores.tsv", config=123, reference_fasta=src_reference_fasta)
    with pytest.raises(TypeError, match="data_path"):
        create_src_mochi_cleaner(pd.DataFrame(), config=None, reference_fasta=src_reference_fasta)
    with pytest.raises(ValueError, match="conflicts with config.construct"):
        create_src_mochi_cleaner(tmp_path / "GSE247740_KD_weights_Activity.txt.gz", config=SrcMoCHICleanerConfig(construct="FL"), reference_fasta=src_reference_fasta)

    bad_fasta = tmp_path / "bad.fasta"
    bad_fasta.write_text(">bad\n" + "A" * 536 + "\n", encoding="utf-8")
    weights_path = tmp_path / "weights.tsv"
    pd.DataFrame({"id": ["E1A"], "mean_kcal/mol": [0.5], "trait_name": ["Folding"]}).to_csv(weights_path, sep="\t", index=False)
    with pytest.raises(RuntimeError, match="UniProt P12931") as fasta_error:
        clean_src_mochi_dataset(create_src_mochi_cleaner(weights_path, config=SrcMoCHICleanerConfig(construct="FL"), reference_fasta=bad_fasta))
    assert isinstance(fasta_error.value.__cause__, ValueError)

    bad_trait_path = tmp_path / "bad_trait.tsv"
    pd.DataFrame({"id": ["E1A"], "mean_kcal/mol": [0.5], "trait_name": ["Unknown"]}).to_csv(bad_trait_path, sep="\t", index=False)
    with pytest.raises(RuntimeError, match="MoCHI trait") as trait_error:
        clean_src_mochi_dataset(create_src_mochi_cleaner(bad_trait_path, config=SrcMoCHICleanerConfig(construct="FL"), reference_fasta=src_reference_fasta))
    assert isinstance(trait_error.value.__cause__, ValueError)
    assert SrcFitnessCleanerConfig().source_label_column == "FL_kinase_fitness_scaled"
