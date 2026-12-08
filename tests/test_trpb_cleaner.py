import pandas as pd
import pytest

from mutcleaner import MutationDataset
from mutcleaner.cleaners import TrpBCleanerConfig, clean_trpb_dataset, create_trpb_cleaner


def test_trpb_cleaner_default_four_site():
    raw = pd.DataFrame({
        "AAs": ["VFVS", "AIKG", "V*VS"],
        "AA1": ["V", "A", "V"],
        "AA2": ["F", "I", "*"],
        "AA3": ["V", "K", "V"],
        "AA4": ["S", "G", "S"],
        "fitness": [0.408, 1.0, 0.0]
    })

    pipeline = create_trpb_cleaner(raw, config={"num_workers": 1})
    pipeline, dataset = clean_trpb_dataset(pipeline)

    assert isinstance(dataset, MutationDataset)
    assert list(dataset.reference_sequences) == ["TrpB"]
    assert len(str(dataset.reference_sequences["TrpB"])) == 397
    assert [str(mutation_set) for mutation_set in dataset.mutation_sets] == ["V182A,F183I,V226K,S227G"]
    assert list(dataset.mutation_set_labels.values()) == pytest.approx([0.592])
    assert len(pipeline.get_artifact("validate_mutations.failed")) == 1


def test_trpb_cleaner_three_site_config():
    raw = pd.DataFrame({
        "AAs": ["YVF", "YSL", "YV*"],
        "AA1": ["Y", "Y", "Y"],
        "AA2": ["V", "S", "V"],
        "AA3": ["F", "L", "*"],
        "fitness": [0.525, 0.999, 0.0]
    })
    lib_i_positions = {"AA1": ("Y", 181), "AA2": ("V", 182), "AA3": ("F", 183)}

    pipeline = create_trpb_cleaner(raw, config={"positions": lib_i_positions, "num_workers": 1})
    pipeline, dataset = clean_trpb_dataset(pipeline)

    assert isinstance(dataset, MutationDataset)
    assert list(dataset.reference_sequences) == ["TrpB"]
    assert len(str(dataset.reference_sequences["TrpB"])) == 397
    assert [str(mutation_set) for mutation_set in dataset.mutation_sets] == ["V182S,F183L"]
    assert list(dataset.mutation_set_labels.values()) == pytest.approx([0.474])
    assert len(pipeline.get_artifact("validate_mutations.failed")) == 1


def test_trpb_config_rejects_mismatched_positions():
    with pytest.raises(ValueError, match="Wild-type amino acid mismatch"):
        TrpBCleanerConfig(positions={"AA1": ("A", 181)})

    with pytest.raises(ValueError, match="out of range"):
        TrpBCleanerConfig(positions={"AA1": ("V", 400)})
