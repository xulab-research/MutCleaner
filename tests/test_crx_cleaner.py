import json

import pandas as pd
import pytest

from mutcleaner import MutationDataset
from mutcleaner.cleaners import CRXCleanerConfig, clean_crx_dataset, create_crx_cleaner
from mutcleaner.cleaners.basic_cleaners import (
    add_columns,
    apply_mutations_to_sequences,
    convert_to_mutation_dataset_format,
    extract_and_rename_columns,
    merge_columns,
    read_dataset,
    validate_mutations
)


def test_crx_cleaner_pipeline_and_coordinates(tmp_path):
    workbook = tmp_path / "Supplemental_Table_S3.xlsx"
    rows = pd.DataFrame(
        [
            ["Supplemental Table S3: Per-variant DMS activity scores", None, None, None],
            ["var_ref", "var_pos", "var_alt", "normalized_activity_score_mean"],
            ["M", 2, "A", 1.633055],
            ["L", 299, "W", 0.993020],
            ["A", 2, "C", 0.5],
            ["M", 2, "*", 0.1]
        ]
    )
    rows.to_excel(workbook, index=False, header=False)

    pipeline = create_crx_cleaner(workbook, config={"num_workers": 1})
    assert [step.function for step in pipeline.delayed_steps] == [
        read_dataset,
        merge_columns,
        add_columns,
        extract_and_rename_columns,
        validate_mutations,
        apply_mutations_to_sequences,
        convert_to_mutation_dataset_format
    ]

    pipeline, dataset = clean_crx_dataset(pipeline)
    assert isinstance(dataset, MutationDataset)
    assert list(dataset.reference_sequences) == ["CRX"]
    wt_sequence = str(dataset.reference_sequences["CRX"])
    assert len(wt_sequence) == 299
    assert [str(mutation_set) for mutation_set in dataset.mutation_sets] == ["M1A", "L298W"]
    assert list(dataset.mutation_set_labels.values()) == pytest.approx([1.633055, 0.993020])

    rebuilt = pipeline.get_step_result("apply_mutations_to_sequences")["mut_seq"].tolist()
    assert rebuilt == ["M" + "A" + wt_sequence[2:], wt_sequence[:-1] + "W"]
    assert len(pipeline.get_artifact("validate_mutations.failed")) == 1
    assert len(pipeline.get_artifact("apply_mutations_to_sequences.failed")) == 1


@pytest.mark.parametrize("use_json", [False, True])
def test_crx_cleaner_accepts_dataframe_and_config(tmp_path, use_json):
    table = pd.DataFrame({
        "var_ref": ["M"],
        "var_pos": [2],
        "var_alt": ["C"],
        "normalized_activity_score_mean": [1.378047]
    })
    config = {"num_workers": 1, "pipeline_name": "CRX Custom"}
    if use_json:
        config_path = tmp_path / "crx_config.json"
        config_path.write_text(json.dumps(config), encoding="utf-8")
        config = config_path

    pipeline, dataset = clean_crx_dataset(create_crx_cleaner(table, config=config))
    assert pipeline.name == "CRX Custom"
    assert [str(mutation_set) for mutation_set in dataset.mutation_sets] == ["M1C"]
    assert CRXCleanerConfig().columns_to_add["name"] == "CRX"
