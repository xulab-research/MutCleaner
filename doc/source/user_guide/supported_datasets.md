# Supported Datasets

## Human Domainome Dataset

### Human Domainome Sup2 Dataset
The following example shows the complete workflow for downloading, cleaning,
saving the cleaned Human Domainome sup2 dataset, and exporting the
cleaning artifacts: 
```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare data
mutcleaner.download_human_domainome_source_file("raw_dataset/Human_Domainome_Dataset", overwrite=True, sub_dataset="Human Domainome Sup2 Dataset")
# File settings
dataset_filepath = Path("raw_dataset/Human_Domainome_Dataset/SupplementaryTable2.txt")
artifact_path = Path("logs/Human_Domainome_Dataset/Human_Domainome_Sup2_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/Human_Domainome_Dataset/Human_Domainome_Sup2_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
hd_cleaning_pipeline = mutcleaner.cleaners.create_human_domainome_sup2_cleaner(dataset_filepath, config=None)
hd_cleaning_pipeline, hd_dataset = mutcleaner.cleaners.clean_human_domainome_sup2_dataset(hd_cleaning_pipeline)

# Save data
hd_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1038/s41586-024-08370-4",
    "source_url": "https://www.nature.com/articles/s41586-024-08370-4",
    "source_data_url": "https://doi.org/10.5281/zenodo.11043642",
    "measured_property": "Expression",
    "measurement_type": "Normalized aPCA fitness",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "Abundance protein fragment complementation assay (aPCA)"
})
hd_dataset.save("cleaned_dataset/cleaned_Human_Domainome_Dataset/Human_Domainome_Sup2_Dataset", save_type="mutcleaner")
hd_cleaning_pipeline.save_artifacts(artifact_path, format="pickle")

# open the pickle file and read the object
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.HumanDomainomeSup2CleanerConfig` for details.

### Human Domainome Sup4 Dataset
The following example shows the complete workflow for downloading, cleaning,
saving the cleaned Human Domainome sup4 dataset, and exporting the cleaning artifacts: 
```python
import pickle
from pathlib import Path

import mutcleaner

# File settings
mutcleaner.download_human_domainome_source_file("raw_dataset/Human_Domainome_Dataset", overwrite=True, sub_dataset="Human Domainome Sup4 Dataset")
artifact_path = Path("logs/Human_Domainome_Dataset/Human_Domainome_Sup4_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/Human_Domainome_Dataset/Human_Domainome_Sup4_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
hd_cleaning_pipeline = mutcleaner.cleaners.create_human_domainome_sup4_cleaner(data_path="raw_dataset/Human_Domainome_Dataset/SupplementaryTable4.txt", sequence_source="raw_dataset/Human_Domainome_Dataset/wild_type.fasta", config=None)
hd_cleaning_pipeline, hd_dataset = mutcleaner.cleaners.clean_human_domainome_sup4_dataset(hd_cleaning_pipeline)

# Save data
hd_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1038/s41586-024-08370-4",
    "source_url": "https://www.nature.com/articles/s41586-024-08370-4",
    "source_data_url": "https://doi.org/10.5281/zenodo.11043642",
    "measured_property": "Stability",
    "measurement_type": "Sign-reversed scaled homologue-averaged folding ΔΔG",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "Abundance protein fragment complementation assay (aPCA) with MoCHI thermodynamic modelling"
})
hd_dataset.save("cleaned_dataset/cleaned_Human_Domainome_Dataset/Human_Domainome_Sup4_Dataset", save_type="mutcleaner")
hd_cleaning_pipeline.save_artifacts(artifact_path, format="pickle")

# open the pickle file and read the object
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.HumanDomainomeSup4CleanerConfig` for details.

## ProteinGym DMS Substitutions Dataset

### Basic Usage
Place `ProteinGym_metadata.csv` in `raw_dataset/ProteinGym_DMS_Substitutions_Dataset/`.
The cleaner matches each assay CSV in the ZIP to its metadata row by the complete
`DMS_filename`, including the `.csv` extension. Each assay's output folder contains
its own `metadata.json`, alongside `data.csv` and `wt.fasta`. A blank metadata
value is saved as JSON `null`.

```python
import pickle
from pathlib import Path

import mutcleaner

source_dir = Path("raw_dataset/ProteinGym_DMS_Substitutions_Dataset")
dataset_filepath = source_dir / "ProteinGym_DMS_substitutions.zip"
metadata_filepath = source_dir / "ProteinGym_metadata.csv"
if not dataset_filepath.exists():
    mutcleaner.download_proteingym_source_file(str(source_dir))

artifact_path = Path("logs/ProteinGym_DMS_Substitutions_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/ProteinGym_DMS_Substitutions_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
pg_cleaning_pipeline = mutcleaner.cleaners.create_proteingym_dms_substitutions_cleaner(dataset_filepath, config={"metadata_path": metadata_filepath})
pg_cleaning_pipeline, pg_dataset = mutcleaner.cleaners.clean_proteingym_dms_substitutions_dataset(pg_cleaning_pipeline)

# Save data
pg_dataset.save("cleaned_dataset/cleaned_ProteinGym_DMS_Substitutions_Dataset")
pg_cleaning_pipeline.save_artifacts(artifact_path)

# open the pickle file and read the object
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

To clean one assay or a subset, pass the assay CSV or a directory of assay CSVs
as the first argument. The same metadata table can cover a larger collection.
Omit `metadata_path` to use the original DMS-only workflow.
The `reference_metadata` artifact is then an empty table with the metadata headers.
See {py:class}`mutcleaner.cleaners.ProteinGymCleanerConfig` for details.

## Protein DHFR Dataset

### Basic Usage

Place `fitness_data_wt.csv` from [Zenodo](https://doi.org/10.5281/zenodo.13837982), published with [Papkou et al.](https://doi.org/10.1126/science.adh3860), in `raw_dataset/DHFR_Dataset/` and run the example from the directory containing `raw_dataset/`. The cleaner translates the 9-nucleotide saturation window and validates the amino-acid annotations of changed codons before averaging `m`. As in the hMb protein cleaner, any record containing a synonymous codon change is excluded, including mixed synonymous and nonsynonymous records. Stop codons and wild-type protein variants are also excluded. Retained records translating to the same amino-acid triple are averaged. Each exported sequence is the full-length 159-aa chromosomal DHFR protein (UniProt `P0ABQ4` / RefSeq `NP_414590.1`) with the translated amino-acid triple placed at residues 26–28 (zero-based residue indices 25–27).

```python
from pathlib import Path

import mutcleaner

# File settings
dataset_filepath = Path("raw_dataset/DHFR_Dataset/fitness_data_wt.csv")
artifact_dir = Path("logs/Protein_DHFR_Dataset")
artifact_dir.mkdir(parents=True, exist_ok=True)

# Clean data
protein_dhfr_cleaning_pipeline = mutcleaner.cleaners.create_protein_dhfr_cleaner(dataset_filepath, config=None)
protein_dhfr_cleaning_pipeline, protein_dhfr_dataset = mutcleaner.cleaners.clean_protein_dhfr_dataset(protein_dhfr_cleaning_pipeline)

# Save data
protein_dhfr_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1126/science.adh3860",
    "source_url": "https://doi.org/10.1126/science.adh3860",
    "source_data_url": "https://doi.org/10.5281/zenodo.13837982",
    "reference_scope": "Full 159-aa chromosomal DHFR protein",
    "reference_accession": "UniProt P0ABQ4 (RefSeq NP_414590.1)",
    "measured_property": "Organismal Fitness",
    "measurement_type": "Mean relative growth rate difference (selection coefficient m, per generation) from grouped-binomial logit regression across synonymous genotypes",
    "label_unit": "per generation",
    "label_direction": "higher_is_more",
    "assay": "Pooled competitive growth selection under trimethoprim (0.4 µg/mL)"
})
protein_dhfr_dataset.save("cleaned_dataset/cleaned_Protein_DHFR_Dataset", save_type="mutcleaner")
protein_dhfr_cleaning_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

# Export artifacts as CSV
for artifact_name, artifact_df in protein_dhfr_cleaning_pipeline.artifacts.items():
    artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.ProteinDHFRCleanerConfig` for details.

## Protein cDNA Proteolysis Dataset


### ΔΔG as Label (Default Pipeline)

The following example shows the complete workflow for downloading, cleaning,
saving the cleaned cDNA Proteolysis dataset, and exporting the
cleaning artifacts, using ΔΔG as the label:
```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare dataset
mutcleaner.download_protein_cdna_proteolysis_source_file("raw_dataset/Protein_cDNA_Proteolysis_Dataset", overwrite=True)

# File settings
dataset_filepath = Path("raw_dataset/Protein_cDNA_Proteolysis_Dataset/Tsuboyama2023_Dataset2_Dataset3_20230416.csv")
artifact_path = Path("logs/Protein_cDNA_Proteolysis_ddG_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/Protein_cDNA_Proteolysis_ddG_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
cdna_cleaning_pipeline = mutcleaner.cleaners.create_cdna_proteolysis_cleaner(dataset_filepath)
cdna_cleaning_pipeline, cdna_dataset = mutcleaner.cleaners.clean_cdna_proteolysis_dataset(cdna_cleaning_pipeline)

# Save data
cdna_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1038/s41586-023-06328-6",
    "source_url": "https://www.nature.com/articles/s41586-023-06328-6",
    "source_data_url": "https://doi.org/10.5281/zenodo.7992926",
    "measured_property": "Stability",
    "measurement_type": "ΔΔG",
    "label_unit": "kcal/mol",
    "label_direction": "higher_is_more",
    "assay": "cDNA display proteolysis"
})
cdna_dataset.save("cleaned_dataset/cleaned_Protein_cDNA_Proteolysis_ddG_Dataset")
cdna_cleaning_pipeline.save_artifacts(artifact_path)

# open the pickle file
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### ΔG as Label

The following example shows the complete workflow for downloading, cleaning,
saving the cleaned cDNA Proteolysis dataset, and exporting the
cleaning artifacts, using ΔG as the label:
```python
import pickle
from pathlib import Path

import mutcleaner

# Set cleaning configs
cdna_cleaning_config = mutcleaner.cleaners.CDNAProteolysisCleanerConfig()
cdna_cleaning_config.column_mapping = {
    "WT_name": "name",
    "aa_seq": "mut_seq",
    "mut_type": "mut_info",
    "dG_ML": "label_cDNAProteolysis",
}

# File settings
dataset_filepath = Path("raw_dataset/Protein_cDNA_Proteolysis_Dataset/Tsuboyama2023_Dataset2_Dataset3_20230416.csv")
artifact_path = Path("logs/Protein_cDNA_Proteolysis_dG_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/Protein_cDNA_Proteolysis_dG_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
cdna_cleaning_pipeline = mutcleaner.cleaners.create_cdna_proteolysis_cleaner(dataset_filepath, cdna_cleaning_config)
cdna_cleaning_pipeline, cdna_dataset = mutcleaner.cleaners.clean_cdna_proteolysis_dataset(cdna_cleaning_pipeline)

# Save data
cdna_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1038/s41586-023-06328-6",
    "source_url": "https://www.nature.com/articles/s41586-023-06328-6",
    "source_data_url": "https://doi.org/10.5281/zenodo.7992926",
    "measured_property": "Stability",
    "measurement_type": "ΔG",
    "label_unit": "kcal/mol",
    "label_direction": "higher_is_more",
    "assay": "cDNA display proteolysis"
})
cdna_dataset.save("cleaned_dataset/cleaned_Protein_cDNA_Proteolysis_dG_Dataset")
cdna_cleaning_pipeline.save_artifacts(artifact_path)

# open the pickle file
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings
See {py:class}`mutcleaner.cleaners.CDNAProteolysisCleanerConfig` for details.

## KRAS4B Fitness Dataset (Table S4)

### Basic Usage

Place Supplementary Table 4 (`41586_2023_6954_MOESM5_ESM.xlsx`, worksheet `TableS4`) from [Weng et al.](https://www.nature.com/articles/s41586-023-06954-0) in `raw_dataset/KRAS4B_Dataset/`, then run the example from the directory containing `raw_dataset/`. The full-length 188-aa human KRAS4B wild-type sequence (UniProt `P01116-2`) is configured directly in `KRASFitnessCleanerConfig.columns_to_add` and attached via `add_columns`.

The cleaner supports the six valid Table S4 binding assays not already covered by ProteinGym (`BindingPCA RAF1RBD`, `BindingPCA PIK3CGRBD`, `BindingPCA RALGDSRBD`, `BindingPCA SOS1`, `BindingPCA full length RAF1`, and `BindingPCA RAF1RBD coexpression GAP`). `AbundancePCA` and `BindingPCA DARPin K55` are already included in ProteinGym (`RASK_HUMAN_Weng_2022_abundance` and `RASK_HUMAN_Weng_2022_binding-DARPin_K55`), and the published Table S4 entries for `BindingPCA DARPin K27` and `BindingPCA DARPin K55` accidentally duplicate `BindingPCA SOS1`; use the dedicated MaveDB cleaner below for `BindingPCA DARPin K27`. Note that `BindingPCA full length RAF1` and `BindingPCA RAF1RBD coexpression GAP` only mutagenize block 1 (residues 2–64). The cleaner uses `nor_fitness`, restores the full 188-residue KRAS4B sequence (including initiator `Met1` and the wild-type suffix for truncated 63-aa `full length RAF1` rows), removes wild-type and nonsense variants, averages repeated cross-block measurements, and exports zero-based indices under reference ID `KRAS4B`.

```python
from pathlib import Path

import mutcleaner

ASSAYS = (
    "BindingPCA RAF1RBD",
    "BindingPCA PIK3CGRBD",
    "BindingPCA RALGDSRBD",
    "BindingPCA SOS1",
    "BindingPCA full length RAF1",
    "BindingPCA RAF1RBD coexpression GAP"
)

# File settings
dataset_filepath = Path("raw_dataset/KRAS4B_Dataset/41586_2023_6954_MOESM5_ESM.xlsx")

for assay in ASSAYS:
    assay_slug = assay.replace(" ", "_")
    artifact_dir = Path("logs/KRAS4B_Fitness_Dataset") / assay_slug
    artifact_dir.mkdir(parents=True, exist_ok=True)

    # Clean data
    kras_cleaning_pipeline = mutcleaner.cleaners.create_kras_fitness_cleaner(dataset_filepath, config={"assay": assay})
    kras_cleaning_pipeline, kras_dataset = mutcleaner.cleaners.clean_kras_fitness_dataset(kras_cleaning_pipeline)

    # Save data
    block1_only = assay in {"BindingPCA full length RAF1", "BindingPCA RAF1RBD coexpression GAP"}
    reference_scope = "Full-length KRAS4B, residues 1-188 (mutated positions 2-64, block 1 only)" if block1_only else "Full-length KRAS4B, residues 1-188 (mutated positions 2-188)"
    kras_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": "10.1038/s41586-023-06954-0",
        "source_url": "https://www.nature.com/articles/s41586-023-06954-0",
        "source_data_url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06954-0/MediaObjects/41586_2023_6954_MOESM5_ESM.xlsx",
        "reference_scope": reference_scope,
        "reference_accession": "UniProt P01116-2",
        "measured_property": "Binding",
        "measurement_type": "Published block-normalized binding fitness, averaged for repeated variants",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
        "assay": assay
    })
    kras_dataset.save(f"cleaned_dataset/cleaned_KRAS4B_Fitness_Dataset/{assay_slug}", save_type="mutcleaner")
    kras_cleaning_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

    # Export artifacts as CSV
    for artifact_name, artifact_df in kras_cleaning_pipeline.artifacts.items():
        artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.KRASFitnessCleanerConfig` for details.

## KRAS4B DARPin K27 Fitness Dataset (MaveDB)

### Basic Usage

Because the published Table S4 rows for `BindingPCA DARPin K27` duplicate `BindingPCA SOS1`, download the three block-normalized score CSVs from [MaveDB `urn:mavedb:00000115`](https://www.mavedb.org/experiment-sets/urn:mavedb:00000115) directly into `raw_dataset/KRAS4B_Dataset/` keeping their original MaveDB download filenames:

| Score set | Original MaveDB CSV filename |
| --- | --- |
| `urn:mavedb:00000115-a-12` | `urn_mavedb_00000115-a-12_scores.csv` |
| `urn:mavedb:00000115-a-11` | `urn_mavedb_00000115-a-11_scores.csv` |
| `urn:mavedb:00000115-a-10` | `urn_mavedb_00000115-a-10_scores.csv` |

```python
from pathlib import Path

import mutcleaner

# File settings
mavedb_dir = Path("raw_dataset/KRAS4B_Dataset")
artifact_dir = Path("logs/KRAS4B_MaveDB_Dataset")
artifact_dir.mkdir(parents=True, exist_ok=True)

# Clean data
kras_mavedb_pipeline = mutcleaner.cleaners.create_kras_mavedb_cleaner(mavedb_dir, config=None)
kras_mavedb_pipeline, kras_mavedb_dataset = mutcleaner.cleaners.clean_kras_mavedb_dataset(kras_mavedb_pipeline)

# Save data
kras_mavedb_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1038/s41586-023-06954-0",
    "source_url": "https://www.nature.com/articles/s41586-023-06954-0",
    "source_data_url": "https://www.mavedb.org/experiment-sets/urn:mavedb:00000115",
    "reference_scope": "Full-length KRAS4B, residues 1-188 (mutated positions 2-188)",
    "reference_accession": "UniProt P01116-2",
    "measured_property": "Binding",
    "measurement_type": "Published block-normalized binding fitness, averaged for repeated variants",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "BindingPCA DARPin K27"
})
kras_mavedb_dataset.save("cleaned_dataset/cleaned_KRAS4B_MaveDB_Dataset/BindingPCA_DARPin_K27", save_type="mutcleaner")
kras_mavedb_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

# Export artifacts as CSV
for artifact_name, artifact_df in kras_mavedb_pipeline.artifacts.items():
    artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.KRASMaveDBCleanerConfig` for details.

## KRAS4B Free-Energy Changes Dataset (Table S5)

### Basic Usage

Place Supplementary Table 5 (`41586_2023_6954_MOESM6_ESM.xlsx`, worksheet `TableS5`) from [Weng et al.](https://www.nature.com/articles/s41586-023-06954-0) in `raw_dataset/KRAS4B_Dataset/`. The full-length 188-aa human KRAS4B wild-type sequence (UniProt `P01116-2`) is configured directly in `KRASDDGCleanerConfig.columns_to_add` and attached via `add_columns`. The cleaner extracts `mean_kcal/mol` (MoCHI-inferred ΔΔG, where lower values indicate greater stability or stronger binding) for each of the eight published assays (`folding`, `RAF1`, `PIK3CG`, `RALGDS`, `SOS1`, `DARPin K27`, `DARPin K55`, and block-1-only `full length RAF1`), validates every substitution against full-length 188-residue KRAS4B, and exports zero-based indices under reference ID `KRAS4B`.

```python
from pathlib import Path

import mutcleaner

ASSAYS = (
    "folding",
    "RAF1",
    "PIK3CG",
    "RALGDS",
    "SOS1",
    "DARPin K27",
    "DARPin K55",
    "full length RAF1"
)

# File settings
dataset_filepath = Path("raw_dataset/KRAS4B_Dataset/41586_2023_6954_MOESM6_ESM.xlsx")

for assay in ASSAYS:
    assay_slug = assay.replace(" ", "_")
    artifact_dir = Path("logs/KRAS4B_ddG_Dataset") / assay_slug
    artifact_dir.mkdir(parents=True, exist_ok=True)

    # Clean data
    kras_ddg_pipeline = mutcleaner.cleaners.create_kras_ddg_cleaner(dataset_filepath, config={"assay": assay})
    kras_ddg_pipeline, kras_ddg_dataset = mutcleaner.cleaners.clean_kras_ddg_dataset(kras_ddg_pipeline)

    # Save data
    reference_scope = "Full-length KRAS4B, residues 1-188 (mutated positions 2-64, block 1 only)" if assay == "full length RAF1" else "Full-length KRAS4B, residues 1-188 (mutated positions 2-188)"
    kras_ddg_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": "10.1038/s41586-023-06954-0",
        "source_url": "https://www.nature.com/articles/s41586-023-06954-0",
        "source_data_url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06954-0/MediaObjects/41586_2023_6954_MOESM6_ESM.xlsx",
        "reference_scope": reference_scope,
        "reference_accession": "UniProt P01116-2",
        "measured_property": "Stability" if assay == "folding" else "Binding",
        "measurement_type": "MoCHI-inferred free-energy change (ΔΔG)",
        "label_unit": "kcal/mol",
        "label_direction": "lower_is_more",
        "assay": assay
    })
    kras_ddg_dataset.save(f"cleaned_dataset/cleaned_KRAS4B_ddG_Dataset/{assay_slug}", save_type="mutcleaner")
    kras_ddg_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

    # Export artifacts as CSV
    for artifact_name, artifact_df in kras_ddg_pipeline.artifacts.items():
        artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.KRASDDGCleanerConfig` for details.

## ddG Dataset

### Basic Usage

The following example shows the complete workflow for downloading, cleaning,
saving the cleaned ΔΔG dataset, and exporting the cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare data
downloaded_files = mutcleaner.download_ddg_dtm_source_file("raw_dataset/ddG_Dataset", dataset_type="ddg", overwrite=True, sub_dataset=None)

# File settings
for dataset_filepath in sorted(downloaded_files.values()):
    data_file = Path(dataset_filepath).stem
    artifact_path = Path(f"logs/ddG_Dataset/{data_file}/artifacts.pkl")
    artifact_csv_dir = Path(f"logs/ddG_Dataset/{data_file}")

    artifact_csv_dir.mkdir(parents=True, exist_ok=True)

    # Clean data
    ddgdtm_cleaning_pipeline = mutcleaner.cleaners.create_ddg_dtm_cleaner(dataset_filepath, config=None)
    ddgdtm_cleaning_pipeline, ddgdtm_dataset = mutcleaner.cleaners.clean_ddg_dtm_dataset(ddgdtm_cleaning_pipeline)

    # Save data
    ddgdtm_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": "10.1038/s43588-024-00716-2",
        "source_url": "https://www.nature.com/articles/s43588-024-00716-2",
        "source_data_url": "https://github.com/Gonglab-THU/GeoStab",
        "measured_property": "Stability",
        "measurement_type": "ΔΔG",
        "label_unit": "kcal/mol",
        "label_direction": "higher_is_more",
        "assay": "Protein unfolding measurements (multiple methods)"
    })
    ddgdtm_dataset.save(f"cleaned_dataset/cleaned_ddG_Dataset/{data_file}", save_type="mutcleaner")
    ddgdtm_cleaning_pipeline.save_artifacts(artifact_path, format="pickle")

    # open the pickle file
    with open(artifact_path, "rb") as file:
        artifacts = pickle.load(file)

    for artifact_name, artifact_df in artifacts.items():
        artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.DdgDtmCleanerConfig` for details.

## dTm Dataset

### Basic Usage

The following example shows the complete workflow for downloading, cleaning,
saving the cleaned ΔTm dataset, and exporting the cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare data
downloaded_files = mutcleaner.download_ddg_dtm_source_file("raw_dataset/dTm_Dataset", dataset_type="dtm", overwrite=True, sub_dataset=None)

# File settings
for dataset_filepath in sorted(downloaded_files.values()):
    data_file = Path(dataset_filepath).stem
    artifact_path = Path(f"logs/dTm_Dataset/{data_file}/artifacts.pkl")
    artifact_csv_dir = Path(f"logs/dTm_Dataset/{data_file}")

    artifact_csv_dir.mkdir(parents=True, exist_ok=True)

    # Clean data
    ddgdtm_cleaning_pipeline = mutcleaner.cleaners.create_ddg_dtm_cleaner(dataset_filepath, config=None)
    ddgdtm_cleaning_pipeline, ddgdtm_dataset = mutcleaner.cleaners.clean_ddg_dtm_dataset(ddgdtm_cleaning_pipeline)

    # Save data
    ddgdtm_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": "10.1038/s43588-024-00716-2",
        "source_url": "https://www.nature.com/articles/s43588-024-00716-2",
        "source_data_url": "https://github.com/Gonglab-THU/GeoStab",
        "measured_property": "Stability",
        "measurement_type": "ΔTm",
        "label_unit": "°C",
        "label_direction": "higher_is_more",
        "assay": "Thermal denaturation measurements (multiple methods)"
    })
    ddgdtm_dataset.save(f"cleaned_dataset/cleaned_dTm_Dataset/{data_file}", save_type="mutcleaner")
    ddgdtm_cleaning_pipeline.save_artifacts(artifact_path, format="pickle")

    # open the pickle file
    with open(artifact_path, "rb") as file:
        artifacts = pickle.load(file)

    for artifact_name, artifact_df in artifacts.items():
        artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.DdgDtmCleanerConfig` for details.

## ArchStabMS1E10 Epistasis Dataset

### ArchStabMS1E10 Epistasis Sup4 Dataset

Supplementary Table 4 reports DiMSum fitness scores for intracellular protein
abundance (AbundancePCA) and ligand binding (BindingPCA). Higher scores
indicate greater abundance or binding in the corresponding assay.
[Faure et al., Supplementary Table 4](https://www.nature.com/articles/s41586-024-07966-0#Sec33)

The following example shows the complete workflow for downloading, cleaning,
saving the cleaned ArchStabMS1E10 Epistasis Sup4 dataset, and exporting the
cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare dataset
mutcleaner.download_archstabms1e10_source_file("raw_dataset/ArchStabMS1E10_Epistasis_Dataset", overwrite=True, sub_dataset="ArchStabMS1E10_Epistasis_Sup4_Dataset")

# File settings
dataset_filepath = Path("raw_dataset/ArchStabMS1E10_Epistasis_Dataset/ArchStabMS1E10_Epistasis_Sup4_Dataset.csv")
artifact_path = Path("logs/ArchStabMS1E10_Epistasis_Dataset/ArchStabMS1E10_Epistasis_Sup4_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/ArchStabMS1E10_Epistasis_Dataset/ArchStabMS1E10_Epistasis_Sup4_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
archstabms1e10_sup4_cleaning_pipeline = mutcleaner.cleaners.create_archstabms_1e10_sup4_cleaner(dataset_filepath, config=None)
archstabms1e10_sup4_cleaning_pipeline, archstabms1e10_sup4_dataset = mutcleaner.cleaners.clean_archstabms_1e10_sup4_dataset(archstabms1e10_sup4_cleaning_pipeline)

# Save data
assay_metadata = {
    "Abundance": ("Expression", "Abundance fitness", "AbundancePCA"),
    "Binding": ("Binding", "Binding fitness", "BindingPCA")
}
for reference_id in archstabms1e10_sup4_dataset.list_reference_sequences():
    library = reference_id.split("_", 1)[0]
    phenotype = reference_id.rsplit("_", 1)[1]
    measured_property, measurement_type, assay = assay_metadata[phenotype]
    reference_scope = "Full-length human c-Src, residues 1-536 (mutated positions 332-352)" if library == "4" else "Human GRB2 C-terminal SH3 domain, residues 159-214 (56 aa)"
    reference_accession = "UniProt P12931" if library == "4" else "UniProt P62993 (residues 159-214)"
    reference_dataset = archstabms1e10_sup4_dataset.filter_by_reference(reference_id)
    reference_dataset.name = archstabms1e10_sup4_dataset.name
    reference_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": "10.1038/s41586-024-07966-0",
        "source_url": "https://www.nature.com/articles/s41586-024-07966-0",
        "source_data_url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-07966-0/MediaObjects/41586_2024_7966_MOESM6_ESM.xlsx",
        "reference_scope": reference_scope,
        "reference_accession": reference_accession,
        "measured_property": measured_property,
        "measurement_type": measurement_type,
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
        "assay": assay
    })
    reference_dataset.save("cleaned_dataset/cleaned_ArchStabMS1E10_Epistasis_Dataset/ArchStabMS1E10_Epistasis_Sup4_Dataset", save_type="mutcleaner")
archstabms1e10_sup4_cleaning_pipeline.save_artifacts(artifact_path, format="pickle")

# open the pickle file
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.ArchStabMS1E10CleanerSup4Config` for details.

### ArchStabMS1E10 Epistasis Sup5 Dataset

Supplementary Table 5 contains MoCHI estimates of folding and binding free
energy changes. For double mutants, MutCleaner adds the coupling term to the
two single-mutant effects to obtain the total ΔΔG relative to wild type.
Lower ΔΔG indicates greater stability or stronger binding. Library 3 uses
AbundancePCA and BindingPCA jointly to infer both traits.
[Faure et al., Fig. 4](https://www.nature.com/articles/s41586-024-07966-0#Fig4)

The following example shows the complete workflow for downloading, cleaning,
saving the cleaned ArchStabMS1E10 Epistasis Sup5 dataset, and exporting the
cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare dataset
mutcleaner.download_archstabms1e10_source_file("raw_dataset/ArchStabMS1E10_Epistasis_Dataset", overwrite=True, sub_dataset="ArchStabMS1E10_Epistasis_Sup5_Dataset")

# File settings
dataset_filepath = Path("raw_dataset/ArchStabMS1E10_Epistasis_Dataset/ArchStabMS1E10_Epistasis_Sup5_Dataset.csv")
artifact_path = Path("logs/ArchStabMS1E10_Epistasis_Dataset/ArchStabMS1E10_Epistasis_Sup5_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/ArchStabMS1E10_Epistasis_Dataset/ArchStabMS1E10_Epistasis_Sup5_Dataset/")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
archstabms1e10_sup5_cleaning_pipeline = mutcleaner.cleaners.create_archstabms_1e10_sup5_cleaner(dataset_filepath, config=None)
archstabms1e10_sup5_cleaning_pipeline, archstabms1e10_sup5_dataset = mutcleaner.cleaners.clean_archstabms_1e10_sup5_dataset(archstabms1e10_sup5_cleaning_pipeline)

# Save data
trait_metadata = {
    "Folding": ("Stability", "Folding free energy change (ΔΔG_f)"),
    "Binding": ("Binding", "Binding free energy change (ΔΔG_b)")
}
for reference_id in archstabms1e10_sup5_dataset.list_reference_sequences():
    library, trait = reference_id.split("_")
    measured_property, measurement_type = trait_metadata[trait]
    reference_scope = "Full-length human c-Src, residues 1-536 (mutated positions 332-352)" if library == "4" else "Human GRB2 C-terminal SH3 domain, residues 159-214 (56 aa)"
    reference_accession = "UniProt P12931" if library == "4" else "UniProt P62993 (residues 159-214)"
    reference_dataset = archstabms1e10_sup5_dataset.filter_by_reference(reference_id)
    reference_dataset.name = archstabms1e10_sup5_dataset.name
    reference_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": "10.1038/s41586-024-07966-0",
        "source_url": "https://www.nature.com/articles/s41586-024-07966-0",
        "source_data_url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-07966-0/MediaObjects/41586_2024_7966_MOESM7_ESM.xlsx",
        "reference_scope": reference_scope,
        "reference_accession": reference_accession,
        "measured_property": measured_property,
        "measurement_type": measurement_type,
        "label_unit": "kcal/mol",
        "label_direction": "lower_is_more",
        "assay": "AbundancePCA and BindingPCA" if library == "3" else "AbundancePCA"
    })
    reference_dataset.save("cleaned_dataset/cleaned_ArchStabMS1E10_Epistasis_Dataset/ArchStabMS1E10_Epistasis_Sup5_Dataset", save_type="mutcleaner")
archstabms1e10_sup5_cleaning_pipeline.save_artifacts(artifact_path, format="pickle")

# open the pickle file
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.ArchStabMS1E10CleanerSup5Config` for details.

## Antitoxin ParD3 Epistasis Dataset

Lite et al. constructed the three-site ParD3 library. Ding et al. (2022)
measured how well its variants neutralized wild-type ParE3 in a pooled
competitive growth assay. [Library paper](https://doi.org/10.7554/eLife.60924) · [Measurement paper, Fig. 6](https://www.nature.com/articles/s41559-022-01688-0#Fig6)

Because the assay measures cell growth, we use `Organismal Fitness` for
`measured_property`, following the ProteinGym benchmark website.
[ProteinGym benchmarks](https://proteingym.org/benchmarks)

The input `label` comes from the `E3` column of the three-site table
distributed with CoVES. MutCleaner subtracts the wild-type ParD3 score from
each variant's normalized fitness. The difference is dimensionless.
A value of zero matches wild-type fitness,
and higher values indicate stronger toxin neutralization in this assay.
[CoVES data table](https://github.com/ddingding/CoVES/blob/main/data/DMS_data/df_mut_all_norm.csv)

### Basic Usage

The following example shows the complete workflow for downloading, cleaning,
saving the cleaned Antitoxin ParD3 Epistasis dataset, and exporting the
cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare dataset
mutcleaner.download_antitoxin_pard3_source_file("raw_dataset/Antitoxin_ParD3_Epistasis_Dataset", overwrite=True)

# File settings
dataset_file_path = Path("raw_dataset/Antitoxin_ParD3_Epistasis_Dataset/Antitoxin_ParD3_Epistasis_Dataset.csv")
artifact_path = Path("logs/Antitoxin_ParD3_Epistasis_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/Antitoxin_ParD3_Epistasis_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
antitoxin_pard3_cleaning_pipeline = mutcleaner.cleaners.create_antitoxin_pard3_cleaner(dataset_file_path, config=None)
antitoxin_pard3_cleaning_pipeline, antitoxin_pard3_dataset = mutcleaner.cleaners.clean_antitoxin_pard3_dataset(antitoxin_pard3_cleaning_pipeline)

# Save data
antitoxin_pard3_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1038/s41559-022-01688-0",
    "source_url": "https://www.nature.com/articles/s41559-022-01688-0",
    "source_data_url": "https://github.com/ddingding/coevolution_mechanism",
    "reference_scope": "Full-length Mesorhizobium opportunistum ParD3 antitoxin, residues 1-93 (combinatorial mutations at positions 61, 64, and 80)",
    "reference_accession": "UniProt F7YBW8",
    "measured_property": "Organismal Fitness",
    "measurement_type": "Normalized fitness difference (variant minus wild type)",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "Pooled competitive growth assay"
})
antitoxin_pard3_dataset.save("cleaned_dataset/cleaned_Antitoxin_ParD3_Epistasis_Dataset", save_type="mutcleaner")
antitoxin_pard3_cleaning_pipeline.save_artifacts(artifact_path, format="pickle")

# open the pickle file
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.AntitoxinParD3CleanerConfig` for details.

## ParD3-ParE2 Dataset

### Basic Usage

Place `GSE153897_Variant_fitness.csv.gz` from [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153897), published with [Lite et al.](https://doi.org/10.7554/eLife.60924), in `raw_dataset/ParD3_ParE2_Dataset/` and run the example from the directory containing `raw_dataset/`. The cleaner exports `W_ParE2` minus the wild-type ParE2 measurement. ParE3 measurements are omitted from this cleaner; see the Antitoxin ParD3 Epistasis Dataset above for the existing CoVES ParE3 assay.

```python
from pathlib import Path

import mutcleaner

# File settings
dataset_filepath = Path("raw_dataset/ParD3_ParE2_Dataset/GSE153897_Variant_fitness.csv.gz")
artifact_dir = Path("logs/ParD3_ParE2_Dataset")
artifact_dir.mkdir(parents=True, exist_ok=True)

# Clean data
pard3_pare2_cleaning_pipeline = mutcleaner.cleaners.create_pard3_pare2_cleaner(dataset_filepath, config=None)
pard3_pare2_cleaning_pipeline, pard3_pare2_dataset = mutcleaner.cleaners.clean_pard3_pare2_dataset(pard3_pare2_cleaning_pipeline)

# Save data
pard3_pare2_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.7554/eLife.60924",
    "source_url": "https://doi.org/10.7554/eLife.60924",
    "source_data_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153897",
    "reference_scope": "Full-length Mesorhizobium opportunistum ParD3 antitoxin, residues 1-93 (combinatorial mutations at positions 61, 64, and 80)",
    "reference_accession": "UniProt F7YBW8",
    "measured_property": "Organismal Fitness",
    "measurement_type": "ParE2 fitness minus the measured wild-type score",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "ParE2 neutralization by pooled growth selection"
})
pard3_pare2_dataset.save("cleaned_dataset/cleaned_ParD3_ParE2_Dataset", save_type="mutcleaner")
pard3_pare2_cleaning_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

# Export artifacts as CSV
for artifact_name, artifact_df in pard3_pare2_cleaning_pipeline.artifacts.items():
    artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.ParD3ParE2CleanerConfig` for details.

## TrpB Epistasis Dataset

### Basic Usage

[Johnston et al.](https://doi.org/10.1073/pnas.2400439121) measured one 4-site combinatorial library (`four-site`, positions 183/184/227/228; 159,129 experimentally quantified non-stop variants) and nine 3-site combinatorial libraries (`LibA`–`LibI`) on the 397-residue `pBAD24-Tm9D8*` growth-assay construct (including its C-terminal `LEHHHHHH` tag; SI Appendix, Table S3). Raw `*_simplified_AA_data.csv` tables are published in [CaltechDATA](https://doi.org/10.22002/h5rah-5z170) (`data/figure_data/4-site_merged_replicates/20230827/four-site_simplified_AA_data.csv` and `data/figure_data/3-site_merged_replicates/Lib*/20230926/Lib*_simplified_AA_data.csv`).

Place the ten `*_simplified_AA_data.csv` files in `raw_dataset/TrpB_Epistasis_Dataset/`. Each library is cleaned independently with its corresponding zero-based residue `positions` passed through `config`: stop-codon variants are excluded, and each variant's label is its normalized growth fitness minus the library-specific measured parent (`Tm9D8*`) fitness (positive values indicate higher growth fitness than the parent).

The following example shows the complete workflow for cleaning all ten TrpB libraries, saving each cleaned dataset, and exporting the cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

TRPB_LIBRARIES = {
    "four-site": {
        "filename": "four-site_simplified_AA_data.csv",
        "positions": {"AA1": ("V", 182), "AA2": ("F", 183), "AA3": ("V", 226), "AA4": ("S", 227)}
    },
    "LibA": {
        "filename": "LibA_simplified_AA_data.csv",
        "positions": {"AA1": ("A", 103), "AA2": ("E", 104), "AA3": ("T", 105)}
    },
    "LibB": {
        "filename": "LibB_simplified_AA_data.csv",
        "positions": {"AA1": ("E", 104), "AA2": ("T", 105), "AA3": ("G", 106)}
    },
    "LibC": {
        "filename": "LibC_simplified_AA_data.csv",
        "positions": {"AA1": ("T", 105), "AA2": ("G", 106), "AA3": ("A", 107)}
    },
    "LibD": {
        "filename": "LibD_simplified_AA_data.csv",
        "positions": {"AA1": ("T", 116), "AA2": ("A", 117), "AA3": ("A", 118)}
    },
    "LibE": {
        "filename": "LibE_simplified_AA_data.csv",
        "positions": {"AA1": ("F", 183), "AA2": ("G", 184), "AA3": ("S", 185)}
    },
    "LibF": {
        "filename": "LibF_simplified_AA_data.csv",
        "positions": {"AA1": ("L", 161), "AA2": ("I", 165), "AA3": ("Y", 300)}
    },
    "LibG": {
        "filename": "LibG_simplified_AA_data.csv",
        "positions": {"AA1": ("V", 226), "AA2": ("S", 227), "AA3": ("Y", 300)}
    },
    "LibH": {
        "filename": "LibH_simplified_AA_data.csv",
        "positions": {"AA1": ("S", 227), "AA2": ("G", 229), "AA3": ("S", 230)}
    },
    "LibI": {
        "filename": "LibI_simplified_AA_data.csv",
        "positions": {"AA1": ("Y", 181), "AA2": ("V", 182), "AA3": ("F", 183)}
    }
}

raw_dir = Path("raw_dataset/TrpB_Epistasis_Dataset")

for sub_name, spec in TRPB_LIBRARIES.items():
    # File settings
    dataset_filepath = raw_dir / spec["filename"]
    artifact_csv_dir = Path("logs/TrpB_Epistasis_Dataset") / sub_name
    artifact_path = artifact_csv_dir / "artifacts.pkl"
    output_dir = Path("cleaned_dataset/cleaned_TrpB_Epistasis_Dataset") / sub_name

    artifact_csv_dir.mkdir(parents=True, exist_ok=True)

    # Clean data
    config = {"positions": spec["positions"], "pipeline_name": f"TrpB {sub_name} Cleaning Pipeline"}
    trpb_cleaning_pipeline = mutcleaner.cleaners.create_trpb_cleaner(dataset_filepath, config=config)
    trpb_cleaning_pipeline, trpb_dataset = mutcleaner.cleaners.clean_trpb_dataset(trpb_cleaning_pipeline)

    # Save data
    trpb_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": "10.1073/pnas.2400439121",
        "source_url": "https://www.pnas.org/doi/10.1073/pnas.2400439121",
        "source_data_url": "https://doi.org/10.22002/h5rah-5z170",
        "reference_scope": "Engineered Thermotoga maritima TrpB variant Tm9D8* (389 aa with 10 background substitutions: P19G, E30G, I69V, K96L, P140L, N167D, I184F, L213P, G228S, T292S) plus C-terminal LEHHHHHH His6 tag (397 aa)",
        "reference_accession": "UniProt P50909 (Tm9D8* background with C-terminal LEHHHHHH tag)",
        "measured_property": "Organismal Fitness",
        "measurement_type": "Normalized growth fitness difference (variant minus library-specific parent)",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
        "assay": "Pooled-culture enrichment assay"
    })
    trpb_dataset.save(output_dir, save_type="mutcleaner")
    trpb_cleaning_pipeline.save_artifacts(artifact_path, format="pickle")

    # Export artifacts as CSV
    with open(artifact_path, "rb") as file:
        artifacts = pickle.load(file)

    for artifact_name, artifact_df in artifacts.items():
        artifact_df.to_csv(artifact_csv_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.TrpBCleanerConfig` for details.

## Protein Human Myoglobin Epistasis Dataset

### Basic Usage

The following example shows the complete workflow for downloading, cleaning,
saving the cleaned Protein Human Myoglobin Epistasis dataset, and exporting the
cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare data
mutcleaner.download_protein_human_myoglobin_source_file("raw_dataset/Protein_Human_Myoglobin_Epistasis_Dataset", overwrite=True)
# File settings
dataset_filepath = Path("raw_dataset/Protein_Human_Myoglobin_Epistasis_Dataset/Protein_Human_Myoglobin_Epistasis_Dataset.csv")
artifact_path = Path("logs/Protein_Human_Myoglobin_Epistasis_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/Protein_Human_Myoglobin_Epistasis_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
pipeline = mutcleaner.cleaners.create_protein_human_myoglobin_cleaner(dataset_filepath, config=None)
pipeline, dataset = mutcleaner.cleaners.clean_protein_human_myoglobin_dataset(pipeline)

# Save data
dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1002/pro.70112",
    "source_url": "https://onlinelibrary.wiley.com/doi/full/10.1002/pro.70112",
    "source_data_url": "https://doi.org/10.5281/zenodo.10658344",
    "reference_scope": "Full-length human myoglobin, residues 1-154",
    "reference_accession": "UniProt P02144",
    "measured_property": "Expression",
    "measurement_type": "Expression fitness score",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "Yeast surface display, fluorescence-activated cell sorting (FACS) and deep sequencing"
})
dataset.save("cleaned_dataset/cleaned_Protein_Human_Myoglobin_Epistasis_Dataset", save_type="mutcleaner")
pipeline.save_artifacts(artifact_path, format="pickle")

# open the pickle file and read the object
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.ProteinHumanMyoglobinCleanerConfig` for details.

## PhoQ Dataset

### Basic Usage

Place `PhoQ.xlsx` from [CLADE](https://github.com/WeilabMSU/CLADE/blob/main/Input/PhoQ.xlsx) (originally measured by [Podgornaia and Laub](https://www.science.org/doi/10.1126/science.1257360)) and the matching full-length 486-aa *E. coli* K-12 PhoQ reference FASTA ([UniProt P23837](https://www.uniprot.org/uniprotkb/P23837/entry)) in `raw_dataset/PhoQ_Dataset/`, and run the example from the directory containing `raw_dataset/`. The cleaner expands the four mutated interface positions (`A284`, `V285`, `S288`, `T289`; zero-based indices `283`, `284`, `287`, `288`), removes the wild-type `AVST` row, and divides the workbook's high-Mg²⁺ FACS enrichment `Fitness` by the measured wild-type value (`WT = 1`).

```python
from pathlib import Path

import mutcleaner

# File settings
dataset_filepath = Path("raw_dataset/PhoQ_Dataset/PhoQ.xlsx")
reference_fasta = Path("raw_dataset/PhoQ_Dataset/P23837.fasta")
artifact_dir = Path("logs/PhoQ_Dataset")
artifact_dir.mkdir(parents=True, exist_ok=True)

# Clean data
phoq_cleaning_pipeline = mutcleaner.cleaners.create_phoq_cleaner(dataset_filepath, config=None, reference_fasta=reference_fasta)
phoq_cleaning_pipeline, phoq_dataset = mutcleaner.cleaners.clean_phoq_dataset(phoq_cleaning_pipeline)

# Save data
phoq_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1126/science.1257360",
    "source_url": "https://www.science.org/doi/10.1126/science.1257360",
    "source_data_url": "https://github.com/WeilabMSU/CLADE/blob/main/Input/PhoQ.xlsx",
    "reference_scope": "Full 486-aa E. coli K-12 PhoQ sensor histidine kinase",
    "reference_accession": "UniProt P23837",
    "measured_property": "Activity",
    "measurement_type": "High-Mg2+ FACS enrichment ratio divided by the measured wild-type value (WT = 1)",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "High-Mg2+ FACS enrichment of PmgrB-yfp reporter cells in the wild-type activity gate"
})
phoq_dataset.save("cleaned_dataset/cleaned_PhoQ_Dataset", save_type="mutcleaner")
phoq_cleaning_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

# Export artifacts as CSV
for artifact_name, artifact_df in phoq_cleaning_pipeline.artifacts.items():
    artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.PhoQCleanerConfig` for details.

## CTXM Epistasis Dataset


### CTXM Ampicillin Epistasis Dataset

The following example shows the complete workflow for downloading, cleaning,
saving the cleaned CTXM Ampicillin Epistasis Dataset, and exporting the
cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare data
mutcleaner.download_ctxm_source_file("raw_dataset/CTXM_Epistasis_Dataset", overwrite=True, sub_dataset="CTXM_Ampicillin_Epistasis_Dataset")

# File settings
dataset_filepath = Path("raw_dataset/CTXM_Epistasis_Dataset/Doubles_A3_processed.txt")
artifact_path = Path("logs/CTXM_Ampicillin_Epistasis_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/CTXM_Ampicillin_Epistasis_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
ctxm_cleaning_pipeline = mutcleaner.cleaners.create_ctxm_cleaner(dataset_filepath)
ctxm_cleaning_pipeline, ctxm_dataset = mutcleaner.cleaners.clean_ctxm_dataset(ctxm_cleaning_pipeline)

# Save data
ctxm_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1073/pnas.2313513121",
    "source_url": "https://www.pnas.org/doi/10.1073/pnas.2313513121",
    "source_data_url": "https://github.com/Palzkill-Lab/CTXM_epistasis",
    "reference_scope": "E. coli CTX-M-14 beta-lactamase, residues 8-291 (284 aa; N-terminal 7 signal-peptide residues omitted; combinatorial active-site mutations across 17 positions)",
    "reference_accession": "UniProt Q9L5C7 (residues 8-291)",
    "measured_property": "Organismal Fitness",
    "measurement_type": "Relative fitness (log10 enrichment relative to wild type)",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "Ampicillin selection and deep sequencing"
})
ctxm_dataset.save("cleaned_dataset/cleaned_CTXM_Epistasis_Dataset")
ctxm_cleaning_pipeline.save_artifacts(artifact_path)

# open the pickle file
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### CTXM Cefotaxime Epistasis Dataset

The following example shows the complete workflow for downloading, cleaning,
saving the cleaned CTXM Cefotaxime Epistasis Dataset, and exporting the
cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare data
mutcleaner.download_ctxm_source_file("raw_dataset/CTXM_Epistasis_Dataset", overwrite=True, sub_dataset="CTXM_Cefotaxime_Epistasis_Dataset")

# Set cleaning configs
ctxm_cleaning_config = mutcleaner.cleaners.CTXMCleanerConfig()
ctxm_cleaning_config.wt_name = "CTXM_cefotaxime"

# File settings
dataset_filepath = Path("raw_dataset/CTXM_Epistasis_Dataset/Doubles_C2_processed.txt")
artifact_path = Path("logs/CTXM_Cefotaxime_Epistasis_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/CTXM_Cefotaxime_Epistasis_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
ctxm_cleaning_pipeline = mutcleaner.cleaners.create_ctxm_cleaner(dataset_filepath, ctxm_cleaning_config)
ctxm_cleaning_pipeline, ctxm_dataset = mutcleaner.cleaners.clean_ctxm_dataset(ctxm_cleaning_pipeline)

# Save data
ctxm_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1073/pnas.2313513121",
    "source_url": "https://www.pnas.org/doi/10.1073/pnas.2313513121",
    "source_data_url": "https://github.com/Palzkill-Lab/CTXM_epistasis",
    "reference_scope": "E. coli CTX-M-14 beta-lactamase, residues 8-291 (284 aa; N-terminal 7 signal-peptide residues omitted; combinatorial active-site mutations across 17 positions)",
    "reference_accession": "UniProt Q9L5C7 (residues 8-291)",
    "measured_property": "Organismal Fitness",
    "measurement_type": "Relative fitness (log10 enrichment relative to wild type)",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "Cefotaxime selection and deep sequencing"
})
ctxm_dataset.save("cleaned_dataset/cleaned_CTXM_Epistasis_Dataset")
ctxm_cleaning_pipeline.save_artifacts(artifact_path)

# open the pickle file
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.CTXMCleanerConfig` for details.


## Src Fitness Dataset

### Basic Usage

Download `GSE247740_Fitness_scores.txt.gz` from the [GEO `GSE247740` supplementary directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247740/suppl/) ([Beltran et al.](https://doi.org/10.1126/sciadv.aea2726)) into `raw_dataset/Src_Dataset/`, then run the example from the directory containing `raw_dataset/`. The canonical human c-Src (`UniProt P12931`) reference sequences for `FL` (residues 1–536) and `KD` (residues D261–L536) are built into `SrcFitnessCleanerConfig` and attached via `add_columns`.

Run the cleaner for each experimental construct (`FL` for full-length residues 1–536, or `KD` for the truncated kinase domain residues D261–L536) and scaled DiMSum readout (`kinase` for yeast activity-dependent toxicity, or `abundance` for sPCA/aPCA). Higher `kinase` fitness reflects lower kinase activity (`higher_is_less`), whereas higher `abundance` fitness reflects higher soluble abundance (`higher_is_more`). Note that the `KD` toxicity plasmid (`pTB112`) adds an N-terminal initiator `Met` before `D261`, sPCA/aPCA constructs include DHFR fusions, mutations in all blocks cover `E268–L536` (exported as zero-based indices under `c-Src_full_length_UNIPROT_P12931` or `c-Src_KD_D261_L536_UNIPROT_P12931`), repeated observations across blocks or genetic backgrounds are combined via unweighted arithmetic mean (whereas the paper's validation script applies inverse-variance weighting by `*_sigma_scaled`), and all non-WT non-stop finite variants (including the unstable `L494P` background excluded prior to MoCHI fitting) are retained.

```python
from pathlib import Path

import mutcleaner

ASSAYS = (
    ("FL", "kinase"),
    ("FL", "abundance"),
    ("KD", "kinase"),
    ("KD", "abundance")
)

REFERENCE_SCOPES = {
    "FL": "Full-length c-Src, residues 1-536 (mutated positions 268-536)",
    "KD": "Kinase domain c-Src, residues D261-L536 (mutated positions 268-536)"
}

# File settings
dataset_filepath = Path("raw_dataset/Src_Dataset/GSE247740_Fitness_scores.txt.gz")

for construct, readout in ASSAYS:
    assay_slug = f"{construct}_{readout}"
    kinase = readout == "kinase"
    artifact_dir = Path("logs/Src_Fitness_Dataset") / assay_slug
    artifact_dir.mkdir(parents=True, exist_ok=True)

    # Clean data
    src_fitness_pipeline = mutcleaner.cleaners.create_src_fitness_cleaner(dataset_filepath, config={"construct": construct, "fitness_readout": readout})
    src_fitness_pipeline, src_fitness_dataset = mutcleaner.cleaners.clean_src_fitness_dataset(src_fitness_pipeline)

    # Save data
    src_fitness_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": "10.1126/sciadv.aea2726",
        "source_url": "https://doi.org/10.1126/sciadv.aea2726",
        "source_data_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247740/suppl/GSE247740_Fitness_scores.txt.gz",
        "reference_scope": REFERENCE_SCOPES[construct],
        "reference_accession": "UniProt P12931",
        "measured_property": "Activity" if kinase else "Expression",
        "measurement_type": "Published block-scaled DiMSum fitness, averaged for repeated variants",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_less" if kinase else "higher_is_more",
        "assay": f"{construct} " + ("kinase toxicity" if kinase else "protein abundance")
    })
    src_fitness_dataset.save(f"cleaned_dataset/cleaned_Src_Fitness_Dataset/{assay_slug}", save_type="mutcleaner")
    src_fitness_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

    # Export artifacts as CSV
    for artifact_name, artifact_df in src_fitness_pipeline.artifacts.items():
        artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.SrcFitnessCleanerConfig` for details.

## Src MoCHI Dataset

### Basic Usage

Download the four MoCHI weight files (`GSE247740_FL_weights_Activity.txt.gz`, `GSE247740_FL_weights_Folding.txt.gz`, `GSE247740_KD_weights_Activity.txt.gz`, and `GSE247740_KD_weights_Folding.txt.gz`) from the [GEO `GSE247740` supplementary directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247740/suppl/) into `raw_dataset/Src_Dataset/`. The canonical `FL` (`1–536`) and `KD` (`D261–L536`) reference sequences (`UniProt P12931`) are built into `SrcMoCHICleanerConfig` and attached via `add_columns`.

The cleaner validates `trait_name` (`Activity` or `Folding`) and construct consistency, extracts `mean_kcal/mol` (MoCHI-inferred additive free-energy changes ΔΔG, where lower values indicate higher activity or greater stability, `lower_is_more`), maps positions relative to `E268` onto zero-based indices within the selected `FL` (`1–536`) or `KD` (`D261–L536`) reference, and exports all 5,111 single substitutions per file.

```python
from pathlib import Path

import mutcleaner

ASSAYS = (
    ("FL", "Activity"),
    ("FL", "Folding"),
    ("KD", "Activity"),
    ("KD", "Folding")
)

REFERENCE_SCOPES = {
    "FL": "Full-length c-Src, residues 1-536 (mutated positions 268-536)",
    "KD": "Kinase domain c-Src, residues D261-L536 (mutated positions 268-536)"
}

# File settings
source_dir = Path("raw_dataset/Src_Dataset")

for construct, trait in ASSAYS:
    assay_slug = f"{construct}_{trait}"
    source_filename = f"GSE247740_{construct}_weights_{trait}.txt.gz"
    dataset_filepath = source_dir / source_filename
    artifact_dir = Path("logs/Src_MoCHI_Dataset") / assay_slug
    artifact_dir.mkdir(parents=True, exist_ok=True)

    # Clean data
    src_mochi_pipeline = mutcleaner.cleaners.create_src_mochi_cleaner(dataset_filepath, config={"construct": construct})
    src_mochi_pipeline, src_mochi_dataset = mutcleaner.cleaners.clean_src_mochi_dataset(src_mochi_pipeline)

    # Save data
    src_mochi_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": "10.1126/sciadv.aea2726",
        "source_url": "https://doi.org/10.1126/sciadv.aea2726",
        "source_data_url": f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247740/suppl/{source_filename}",
        "reference_scope": REFERENCE_SCOPES[construct],
        "reference_accession": "UniProt P12931",
        "measured_property": "Stability" if trait == "Folding" else "Activity",
        "measurement_type": "MoCHI mean additive free-energy change relative to wild type (ΔΔG)",
        "label_unit": "kcal/mol",
        "label_direction": "lower_is_more",
        "assay": f"{construct} MoCHI {trait}"
    })
    src_mochi_dataset.save(f"cleaned_dataset/cleaned_Src_MoCHI_Dataset/{assay_slug}", save_type="mutcleaner")
    src_mochi_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

    # Export artifacts as CSV
    for artifact_name, artifact_df in src_mochi_pipeline.artifacts.items():
        artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.SrcMoCHICleanerConfig` for details.

## RBD-ACE2 Dataset

### Basic Usage

The following example shows the complete workflow for downloading,
cleaning, saving the cleaned RBD-ACE2 dataset, and exporting the
cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

SOURCE_DOI_BY_FILENAME = {
    "SARS-CoV-2-RBD_DMS_variants_bc_binding.csv": "10.1126/science.abo7896",
    "SARS-CoV-2-RBD_Delta_bc_binding.csv": "10.1371/journal.ppat.1010592",
    "SARS-CoV-2-RBD_DMS_Omicron_bc_binding.csv": "10.1371/journal.ppat.1010951",
    "SARS-CoV-2-RBD_DMS_Omicron-XBB-BQ_bc_binding.csv": "10.1371/journal.ppat.1011901",
    "SARS-CoV-2-RBD_DMS_Omicron-EG5-FLip-BA286_bc_binding.csv": "10.1093/ve/veae067"
}
SOURCE_DATA_URL_BY_FILENAME = {
    "SARS-CoV-2-RBD_DMS_variants_bc_binding.csv": "https://github.com/jbloomlab/SARS-CoV-2-RBD_DMS_variants",
    "SARS-CoV-2-RBD_Delta_bc_binding.csv": "https://github.com/jbloomlab/SARS-CoV-2-RBD_Delta",
    "SARS-CoV-2-RBD_DMS_Omicron_bc_binding.csv": "https://github.com/jbloomlab/SARS-CoV-2-RBD_DMS_Omicron",
    "SARS-CoV-2-RBD_DMS_Omicron-XBB-BQ_bc_binding.csv": "https://github.com/tstarrlab/SARS-CoV-2-RBD_DMS_Omicron-XBB-BQ",
    "SARS-CoV-2-RBD_DMS_Omicron-EG5-FLip-BA286_bc_binding.csv": "https://github.com/tstarrlab/SARS-CoV-2-RBD_DMS_Omicron-EG5-FLip-BA286"
}
REFERENCE_METADATA_BY_TARGET = {
    "Wuhan-Hu-1": ("SARS-CoV-2 Wuhan-Hu-1 Spike receptor-binding domain (RBD), residues 331-531 (201 aa)", "UniProt P0DTC2 (residues 331-531)"),
    "Alpha": ("SARS-CoV-2 Alpha Spike RBD, residues 331-531 (201 aa; Wuhan-Hu-1 with N501Y)", "UniProt P0DTC2 (residues 331-531, Alpha background)"),
    "Beta": ("SARS-CoV-2 Beta Spike RBD, residues 331-531 (201 aa; Wuhan-Hu-1 with K417N, E484K, N501Y)", "UniProt P0DTC2 (residues 331-531, Beta background)"),
    "Eta": ("SARS-CoV-2 Eta Spike RBD, residues 331-531 (201 aa; Wuhan-Hu-1 with E484K)", "UniProt P0DTC2 (residues 331-531, Eta background)"),
    "Delta": ("SARS-CoV-2 Delta Spike RBD, residues 331-531 (201 aa; Wuhan-Hu-1 with L452R, T478K)", "UniProt P0DTC2 (residues 331-531, Delta background)"),
    "Omicron_BA1": ("SARS-CoV-2 Omicron BA.1 Spike RBD, residues 331-531 (201 aa; 15 substitutions relative to Wuhan-Hu-1)", "UniProt P0DTC2 (residues 331-531, Omicron BA.1 background)"),
    "Omicron_BA2": ("SARS-CoV-2 Omicron BA.2 Spike RBD, residues 331-531 (201 aa; 16 substitutions relative to Wuhan-Hu-1)", "UniProt P0DTC2 (residues 331-531, Omicron BA.2 background)"),
    "Omicron_BQ11": ("SARS-CoV-2 Omicron BQ.1.1 Spike RBD, residues 331-531 (201 aa; 20 substitutions relative to Wuhan-Hu-1)", "UniProt P0DTC2 (residues 331-531, Omicron BQ.1.1 background)"),
    "Omicron_XBB15": ("SARS-CoV-2 Omicron XBB.1.5 Spike RBD, residues 331-531 (201 aa; 22 substitutions relative to Wuhan-Hu-1)", "UniProt P0DTC2 (residues 331-531, Omicron XBB.1.5 background)"),
    "Omicron_EG5": ("SARS-CoV-2 Omicron EG.5 Spike RBD, residues 331-531 (201 aa; 23 substitutions relative to Wuhan-Hu-1)", "UniProt P0DTC2 (residues 331-531, Omicron EG.5 background)"),
    "Omicron_FLip": ("SARS-CoV-2 Omicron FLip (XBB.1.5+L455F+F456L) Spike RBD, residues 331-531 (201 aa; 24 substitutions relative to Wuhan-Hu-1)", "UniProt P0DTC2 (residues 331-531, Omicron FLip background)"),
    "Omicron_BA286": ("SARS-CoV-2 Omicron BA.2.86 Spike RBD, residues 331-531 (200 aa; 25 substitutions and V483del relative to Wuhan-Hu-1)", "UniProt P0DTC2 (residues 331-531, Omicron BA.2.86 background)")
}

# Prepare data
mutcleaner.download_rbd_ace2_source_file("raw_dataset/RBD_ACE2_Dataset", overwrite=True)

# File settings
raw_data_dir = Path("raw_dataset/RBD_ACE2_Dataset")
dataset_file_paths = sorted(raw_data_dir.glob("*.csv"))

for dataset_file_path in dataset_file_paths:
    dataset_name = dataset_file_path.stem
    source_doi = SOURCE_DOI_BY_FILENAME[dataset_file_path.name]
    source_data_url = SOURCE_DATA_URL_BY_FILENAME[dataset_file_path.name]

    artifact_csv_dir = Path("logs/RBD_ACE2_Dataset") / dataset_name
    artifact_path = artifact_csv_dir / "artifacts.pkl"
    cleaned_dataset_dir = Path("cleaned_dataset/cleaned_RBD_ACE2_Dataset") / dataset_name
    artifact_csv_dir.mkdir(parents=True, exist_ok=True)

    rbd_ace2_cleaning_pipeline = mutcleaner.cleaners.create_rbd_ace2_cleaner(dataset_file_path, config=None)
    rbd_ace2_cleaning_pipeline, rbd_ace2_dataset = mutcleaner.cleaners.clean_rbd_ace2_dataset(rbd_ace2_cleaning_pipeline)

    rbd_ace2_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": source_doi,
        "source_url": f"https://doi.org/{source_doi}",
        "source_data_url": source_data_url,
        "measured_property": "Binding",
        "measurement_type": "Δlog10Ka",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
        "assay": "Yeast display ACE2 titration (FACS)"
    })
    for target_name, sequence in rbd_ace2_dataset.reference_sequences.items():
        reference_scope, reference_accession = REFERENCE_METADATA_BY_TARGET[target_name]
        sequence.metadata["dataset_metadata"] = {
            "reference_scope": reference_scope,
            "reference_accession": reference_accession
        }
    rbd_ace2_dataset.save(str(cleaned_dataset_dir), save_type="mutcleaner")
    rbd_ace2_cleaning_pipeline.save_artifacts(artifact_path, format="pickle")

    with artifact_path.open("rb") as file:
        artifacts = pickle.load(file)

    for artifact_name, artifact_df in artifacts.items():
        artifact_df.to_csv(artifact_csv_dir / f"{artifact_name}.csv", index=False)
```

You can also download a specific sub-dataset directly (see
{py:func}`mutcleaner.utils.download_rbd_ace2_source_file` for details):

```python
import mutcleaner

mutcleaner.download_rbd_ace2_source_file(
    "path/to/target/folder",
    sub_dataset="Omicron_EG5_FLip_BA286",
)
```

Supported sub-datasets:
- `Omicron_EG5_FLip_BA286`
- `Omicron_XBB_BQ`
- `Omicron`
- `DMS_variants`
- `Delta`

Alternatively, you can download it from
[Hugging Face](https://huggingface.co/datasets/xulab-research/MutCleaner/tree/main/RBD_ACE2_Dataset).


### Advanced Settings

See {py:class}`mutcleaner.cleaners.RBDACE2CleanerConfig` for details.

## RBD-Antibody Dataset

### Basic Usage

The following example shows the complete workflow for downloading,
cleaning, saving the cleaned RBD-antibody dataset, and exporting the
cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

SOURCE_DOI_BY_FILENAME = {
    "SARS-CoV-2-RBD_MAP_Moderna.csv": "10.1126/scitranslmed.abi9915",
    "SARS-CoV-2-RBD_MAP_Rockefeller.csv": "10.1038/s41467-021-24435-8",
    "SARS-CoV-2-RBD_MAP_Vir_mAbs.csv": "10.1038/s41586-021-03807-6"
}
SOURCE_DATA_URL_BY_FILENAME = {
    "SARS-CoV-2-RBD_MAP_Moderna.csv": "https://github.com/jbloomlab/SARS-CoV-2-RBD_MAP_Moderna",
    "SARS-CoV-2-RBD_MAP_Rockefeller.csv": "https://github.com/jbloomlab/SARS-CoV-2-RBD_MAP_Rockefeller",
    "SARS-CoV-2-RBD_MAP_Vir_mAbs.csv": "https://github.com/jbloomlab/SARS-CoV-2-RBD_MAP_Vir_mAbs"
}

# Prepare data
mutcleaner.download_rbd_antibody_source_file("raw_dataset/RBD_Antibody_Dataset", overwrite=True, sub_dataset=None)

# File settings
raw_data_dir = Path("raw_dataset/RBD_Antibody_Dataset")
dataset_file_paths = sorted(raw_data_dir.glob("*.csv"))

for dataset_file_path in dataset_file_paths:
    dataset_name = dataset_file_path.stem
    artifact_csv_dir = Path("logs/RBD_Antibody_Dataset") / dataset_name
    artifact_path = artifact_csv_dir / "artifacts.pkl"
    cleaned_dataset_dir = Path("cleaned_dataset/cleaned_RBD_Antibody_Dataset") / dataset_name

    artifact_csv_dir.mkdir(parents=True, exist_ok=True)

    # Clean data
    rbd_antibody_cleaning_pipeline = mutcleaner.cleaners.create_rbd_antibody_cleaner(dataset_file_path, config=None)
    rbd_antibody_cleaning_pipeline, rbd_antibody_dataset = mutcleaner.cleaners.clean_rbd_antibody_dataset(rbd_antibody_cleaning_pipeline)

    # Save data
    source_doi = SOURCE_DOI_BY_FILENAME[dataset_file_path.name]
    source_data_url = SOURCE_DATA_URL_BY_FILENAME[dataset_file_path.name]
    rbd_antibody_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": source_doi,
        "source_url": f"https://doi.org/{source_doi}",
        "source_data_url": source_data_url,
        "reference_scope": "SARS-CoV-2 Wuhan-Hu-1 Spike receptor-binding domain (RBD), residues 331-531 (201 aa)",
        "reference_accession": "UniProt P0DTC2 (residues 331-531)",
        "measured_property": "Binding",
        "measurement_type": "Antibody-binding escape fraction (WT minus variant)",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
        "assay": "Yeast display of RBD variants with antibody-binding FACS and deep sequencing"
    })
    rbd_antibody_dataset.save(str(cleaned_dataset_dir), save_type="mutcleaner")
    rbd_antibody_cleaning_pipeline.save_artifacts(artifact_path, format="pickle")

    # Read artifacts from the pickle file
    with artifact_path.open("rb") as file:
        artifacts = pickle.load(file)

    for artifact_name, artifact_df in artifacts.items():
        artifact_df.to_csv(artifact_csv_dir / f"{artifact_name}.csv", index=False)
```

You can download the source file directly by running (see {py:func}`mutcleaner.utils.download_rbd_antibody_source_file` for details):
```python
from mutcleaner import download_rbd_antibody_source_file

file_paths = download_rbd_antibody_source_file("path/to/target/folder")
```

You can also download and process a specific sub-dataset:

```python
from mutcleaner import download_rbd_antibody_source_file

file_paths = download_rbd_antibody_source_file(
    "path/to/target/folder",
    sub_dataset="Moderna",
)
```

Supported sub-datasets:
- `Moderna`
- `Rockefeller`
- `Vir_mAbs`

Alternatively, you can download it from
[Hugging Face](https://huggingface.co/datasets/xulab-research/MutCleaner/tree/main/RBD_Antibody_Dataset).

### Advanced Settings

See {py:class}`mutcleaner.cleaners.RBDAntibodyCleanerConfig` for details.


## TEV Protease Dataset

### Basic Usage

Place `flighted_fitnesses.csv` (from `Data/TEV_Landscape/` in `Data.zip` on [Zenodo](https://doi.org/10.5281/zenodo.10779337), published with [Sundar et al.](https://doi.org/10.1016/j.cels.2026.101739)) in `raw_dataset/TEV_Protease_Dataset/`, and run the example from the directory containing `raw_dataset/`. The cleaner uses the configured 233-aa experimental TEV protease reference sequence (`TEV_wt_sequence`; N-terminal `GESL` replaced by `M`, C-terminal `ELVYSQ` truncated, and `S219V` background), infers zero-based amino acid substitutions across the four mutated S1-pocket positions (`T146`, `D148`, `H167`, `S170`; zero-based indices `142`, `144`, `163`, `166`), and subtracts the measured wild-type `Fitness Mean` (`WT = 0`) before exporting the variants.

```python
from pathlib import Path

import mutcleaner

# File settings
dataset_filepath = Path("raw_dataset/TEV_Protease_Dataset/flighted_fitnesses.csv")
artifact_dir = Path("logs/TEV_Protease_Dataset")
artifact_dir.mkdir(parents=True, exist_ok=True)

# Clean data
tev_cleaning_pipeline = mutcleaner.cleaners.create_tev_protease_cleaner(dataset_filepath, config=None)
tev_cleaning_pipeline, tev_dataset = mutcleaner.cleaners.clean_tev_protease_dataset(tev_cleaning_pipeline)

# Save data
tev_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1016/j.cels.2026.101739",
    "source_url": "https://doi.org/10.1016/j.cels.2026.101739",
    "source_data_url": "https://doi.org/10.5281/zenodo.10779337",
    "reference_scope": "Engineered 233-aa TEV NIa protease catalytic domain (N-terminal GESL replaced by M, C-terminal ELVYSQ truncated, S219V background)",
    "reference_accession": "UniProt P04517 (residues 2042-2273 with N-terminal M and S219V)",
    "measured_property": "Activity",
    "measurement_type": "FLIGHTED-DHARMA inferred fitness mean minus the measured wild-type value (WT = 0)",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "DHARMA base-editing molecular recording assay of TEV protease cleavage activity on the wild-type substrate"
})
tev_dataset.save("cleaned_dataset/cleaned_TEV_Protease_Dataset", save_type="mutcleaner")
tev_cleaning_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

# Export artifacts as CSV
for artifact_name, artifact_df in tev_cleaning_pipeline.artifacts.items():
    artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.TEVProteaseCleanerConfig` for details.

## Chitosanase dTm Dataset

### Basic Usage

You can download the source file directly by running (see {py:func}`mutcleaner.utils.download_chitosanase_dtm_source_file` for details):
```python
import pickle
from pathlib import Path
from mutcleaner import download_chitosanase_dtm_source_file
from mutcleaner.cleaners import (
    create_chitosanase_dtm_cleaner,
    clean_chitosanase_dtm_dataset,
)

# Prepare data
raw_data_dir = Path("raw_dataset/Chitosanase_dTm_Dataset")
download_chitosanase_dtm_source_file(raw_data_dir, overwrite=True)

# File settings
artifact_path = Path(f"logs/Chitosanase_dTm_Dataset/artifacts.pkl")
artifact_csv_dir = Path(f"logs/Chitosanase_dTm_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
chitosanase_cleaning_pipeline = create_chitosanase_dtm_cleaner("raw_dataset/Chitosanase_dTm_Dataset/Chitosanase_dTm_Dataset.csv")
chitosanase_cleaning_pipeline, chitosanase_dataset = clean_chitosanase_dtm_dataset(chitosanase_cleaning_pipeline)

# Save data
chitosanase_dataset.save(f"cleaned_dataset/cleaned_Chitosanase_dTm_Dataset")
chitosanase_cleaning_pipeline.save_artifacts(artifact_path)

# open the pickle file
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.ChitosanasedTmCleanerConfig` for details.


## MGnify ddG Dataset

### Basic Usage

The source dataset pairs sequences by cluster and reports the change in
unfolding free energy (ΔΔG) in kcal/mol. The `ddG` column is the member's
unfolding free energy minus the reference sequence's (`mut_dG - wt_dG`).
A positive label means the member is more stable than the reference.
The underlying free energies were measured using cDNA display proteolysis.

The following example downloads and cleans the dataset, adds the measurement
metadata, and saves the results and cleaning artifacts.

```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare data
mutcleaner.download_mgnify_ddg_source_file("raw_dataset/MGnify_ddG_Dataset", overwrite=True)

artifact_path = Path("logs/MGnify_ddG_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/MGnify_ddG_Dataset")
artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
mgnify_cleaning_pipeline = mutcleaner.cleaners.create_mgnify_ddg_cleaner(Path("raw_dataset/MGnify_ddG_Dataset/MGnify_ddG_Dataset.csv"), config=None)
mgnify_cleaning_pipeline, mgnify_dataset = mutcleaner.cleaners.clean_mgnify_ddg_dataset(mgnify_cleaning_pipeline)

# Save data
mgnify_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.64898/2026.05.19.726285",
    "source_url": "https://www.biorxiv.org/content/10.64898/2026.05.19.726285v1",
    "source_data_url": "https://doi.org/10.5281/zenodo.19411306",
    "measured_property": "Stability",
    "measurement_type": "ΔΔG",
    "label_unit": "kcal/mol",
    "label_direction": "higher_is_more",
    "assay": "cDNA display proteolysis"
})
mgnify_dataset.save("cleaned_dataset/cleaned_MGnify_ddG_Dataset", save_type="mutcleaner")
mgnify_cleaning_pipeline.save_artifacts(artifact_path, format="pickle")

with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.MGnifyddGCleanerConfig` for details.

## Codon cDNA Proteolysis Dataset

### Basic Usage

You can download the source file directly by running (see {py:func}`mutcleaner.utils.download_codon_cdna_proteolysis_source_file` for details):
```python
import pickle
from pathlib import Path

import mutcleaner

# download the Codon cDNA Proteolysis dataset
mutcleaner.download_codon_cdna_proteolysis_source_file("raw_dataset/Codon_cDNA_Proteolysis_Dataset", overwrite=True)

# File settings
dataset_filepath = Path("raw_dataset/Codon_cDNA_Proteolysis_Dataset/Codon_cDNA_Proteolysis_Dataset.csv")
artifact_path = Path("logs/Codon_cDNA_Proteolysis_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/Codon_cDNA_Proteolysis_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
codon_cdna_cleaning_pipeline = mutcleaner.cleaners.create_codon_cdna_proteolysis_cleaner(dataset_filepath, sequence_source="raw_dataset/Codon_cDNA_Proteolysis_Dataset/wt.fasta")
codon_cdna_cleaning_pipeline, codon_cdna_dataset = mutcleaner.cleaners.clean_codon_cdna_proteolysis_dataset(codon_cdna_cleaning_pipeline)

# Save data
# The provider of the preprocessed data identifies fitness as the original ddG_ML column.
codon_cdna_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1038/s41586-023-06328-6",
    "source_url": "https://www.nature.com/articles/s41586-023-06328-6",
    "source_data_url": "https://doi.org/10.5281/zenodo.7992926",
    "measured_property": "Stability",
    "measurement_type": "ΔΔG",
    "label_unit": "kcal/mol",
    "label_direction": "higher_is_more",
    "assay": "cDNA display proteolysis"
})
codon_cdna_dataset.save("cleaned_dataset/cleaned_Codon_cDNA_Proteolysis_Dataset")
codon_cdna_cleaning_pipeline.save_artifacts(artifact_path)

# open the pickle file
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.CodoncDNAProteolysisCleanerConfig` for details.

## Codon DHFR Dataset

### Basic Usage

Place `fitness_data_wt.csv` from [Zenodo](https://doi.org/10.5281/zenodo.13837982), published with [Papkou et al.](https://doi.org/10.1126/science.adh3860), in `raw_dataset/DHFR_Dataset/` and run the example from the directory containing `raw_dataset/`. The cleaner keeps the original `m` label for each non-stop variant and omits the exact wild-type row. Each exported sequence is the full-length 477-nt chromosomal `folA` coding sequence (`NC_000913.3:49823-50299`, translates to UniProt `P0ABQ4` / RefSeq `NP_414590.1`) with the 9-nucleotide saturation window placed at nucleotides 76–84 (zero-based codon indices 25–27, corresponding to DHFR residues 26–28).

```python
from pathlib import Path

import mutcleaner

# File settings
dataset_filepath = Path("raw_dataset/DHFR_Dataset/fitness_data_wt.csv")
artifact_dir = Path("logs/Codon_DHFR_Dataset")
artifact_dir.mkdir(parents=True, exist_ok=True)

# Clean data
codon_dhfr_cleaning_pipeline = mutcleaner.cleaners.create_codon_dhfr_cleaner(dataset_filepath, config=None)
codon_dhfr_cleaning_pipeline, codon_dhfr_dataset = mutcleaner.cleaners.clean_codon_dhfr_dataset(codon_dhfr_cleaning_pipeline)

# Save data
codon_dhfr_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1126/science.adh3860",
    "source_url": "https://doi.org/10.1126/science.adh3860",
    "source_data_url": "https://doi.org/10.5281/zenodo.13837982",
    "reference_scope": "Full 477-nt chromosomal folA coding sequence",
    "reference_accession": "NC_000913.3:49823-50299 (translates to UniProt P0ABQ4 / RefSeq NP_414590.1)",
    "measured_property": "Organismal Fitness",
    "measurement_type": "Relative growth rate difference (selection coefficient m, per generation) from grouped-binomial logit regression",
    "label_unit": "per generation",
    "label_direction": "higher_is_more",
    "assay": "Pooled competitive growth selection under trimethoprim (0.4 µg/mL)"
})
codon_dhfr_dataset.save("cleaned_dataset/cleaned_Codon_DHFR_Dataset", save_type="mutcleaner")
codon_dhfr_cleaning_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

# Export artifacts as CSV
for artifact_name, artifact_df in codon_dhfr_cleaning_pipeline.artifacts.items():
    artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.CodonDHFRCleanerConfig` for details.

## Codon DMS Substitutions Dataset

### Basic Usage

Place `mavedb_metadata.csv` in `raw_dataset/Codon_DMS_Substitutions_Dataset/` and run the example from the `clean_dataset/` directory. Each run downloads the source ZIP with `overwrite=True`. The cleaner matches each score set directory in the ZIP archive to one CSV row using `urn_name`. For example, the score set `urn:mavedb:00000001-a-4` uses the directory name `urn_mavedb_00000001-a-4` as its matching key.

| CSV column | Meaning |
| --- | --- |
| `urn_name` | Score set directory name, used only for matching |
| `experiment_title` | Title of the parent MaveDB experiment |
| `shortDescription` | Short description of the parent experiment |
| `abstractText` | Abstract of the parent experiment |
| `methodText` | Methods text of the parent experiment |
| `urn` | Parent experiment URN, for example `urn:mavedb:00000001-a` |

The five parent experiment fields are saved as top-level keys in each score set's `metadata.json`, alongside its existing metadata. The original text and paragraph breaks are preserved.

```python
from pathlib import Path

import mutcleaner

# Prepare dataset
source_dir = Path("raw_dataset/Codon_DMS_Substitutions_Dataset")
mutcleaner.download_codon_dms_substitutions_source_file(str(source_dir), overwrite=True)

# File settings
dataset_filepath = source_dir / "Codon_DMS_Substitutions_Dataset.zip"
metadata_filepath = source_dir / "mavedb_metadata.csv"
artifact_dir = Path("logs/Codon_DMS_Substitutions_Dataset")
artifact_dir.mkdir(parents=True, exist_ok=True)

# Clean data
# Match the MaveDB experiment metadata to each score set by its directory name.
pipeline = mutcleaner.cleaners.create_codon_dms_substitutions_cleaner(dataset_filepath, config={"metadata_path": metadata_filepath})
pipeline, dataset = mutcleaner.cleaners.clean_codon_dms_substitutions_dataset(pipeline)

# Save data
dataset.save("cleaned_dataset/cleaned_Codon_DMS_Substitutions_Dataset")

# Export cleaning artifacts
pipeline.save_artifacts(artifact_dir / "artifacts.pkl")
for artifact_name, artifact_df in pipeline.artifacts.items():
    artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

Omit `metadata_path` to clean the dataset using the ZIP archive or an extracted directory alone.
See {py:class}`mutcleaner.cleaners.CodonDMSSubstitutionsCleanerConfig` for details.

## Codon Human Myoglobin Epistasis Dataset

### Basic Usage

The following example shows the complete workflow for downloading, cleaning,
saving the cleaned Codon Human Myoglobin Epistasis dataset, and exporting the
cleaning artifacts:
```python
import pickle
from pathlib import Path

import mutcleaner

# Prepare data
mutcleaner.download_codon_human_myoglobin_source_file("raw_dataset/Codon_Human_Myoglobin_Epistasis_Dataset", overwrite=True)
# File settings
dataset_filepath = Path("raw_dataset/Codon_Human_Myoglobin_Epistasis_Dataset/Codon_Human_Myoglobin_Epistasis_Dataset.csv")
artifact_path = Path("logs/Codon_Human_Myoglobin_Epistasis_Dataset/artifacts.pkl")
artifact_csv_dir = Path("logs/Codon_Human_Myoglobin_Epistasis_Dataset")

artifact_csv_dir.mkdir(parents=True, exist_ok=True)

# Clean data
pipeline = mutcleaner.cleaners.create_codon_human_myoglobin_cleaner(dataset_filepath, config=None)
pipeline, dataset = mutcleaner.cleaners.clean_codon_human_myoglobin_dataset(pipeline)

# Save data
dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1002/pro.70112",
    "source_url": "https://onlinelibrary.wiley.com/doi/full/10.1002/pro.70112",
    "source_data_url": "https://doi.org/10.5281/zenodo.10658344",
    "reference_scope": "Full 462-nt yeast-expressed human myoglobin coding sequence (154 codons, translates to residues 1-154)",
    "reference_accession": "UniProt P02144 (protein translation)",
    "measured_property": "Expression",
    "measurement_type": "Expression fitness score",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "Yeast surface display, fluorescence-activated cell sorting (FACS) and deep sequencing"
})
dataset.save("cleaned_dataset/cleaned_Codon_Human_Myoglobin_Epistasis_Dataset", save_type="mutcleaner")
pipeline.save_artifacts(artifact_path, format="pickle")

# open the pickle file and read the object
with open(artifact_path, "rb") as file:
    artifacts = pickle.load(file)

for artifact_name, artifact_df in artifacts.items():
    artifact_df.to_csv(f"{artifact_csv_dir}/{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.CodonHumanMyoglobinCleanerConfig` for details.

## Hydro Dataset

The Hydro cleaner uses the `Protein`, `aa_seq` and `fitness_raw` columns in `GSE266299_sparse_DTS_core_mutagenesis_scores.csv`. Place the CSV in `raw_dataset/Hydro_Dataset/` and run the example from the directory containing `raw_dataset/`.

For proteins with a measured native wild type, each variant label is its fitness minus the wild-type fitness. Proteins without a native wild-type measurement retain their original `fitness_raw` values. Each protein's `metadata.json` records its label definition in `measurement_type`.

```python
from pathlib import Path

import mutcleaner

# File settings
dataset_filepath = Path("raw_dataset/Hydro_Dataset/GSE266299_sparse_DTS_core_mutagenesis_scores.csv")
artifact_dir = Path("logs/Hydro_Dataset")
artifact_dir.mkdir(parents=True, exist_ok=True)

# Clean data
hydro_cleaning_pipeline = mutcleaner.cleaners.create_hydro_cleaner(dataset_filepath, config=None)
hydro_cleaning_pipeline, hydro_dataset = mutcleaner.cleaners.clean_hydro_dataset(hydro_cleaning_pipeline)

# Save data
hydro_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1126/science.adq3948",
    "source_url": "https://www.science.org/doi/10.1126/science.adq3948",
    "source_data_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE266nnn/GSE266299/suppl/GSE266299_sparse_DTS_core_mutagenesis_scores.csv.gz",
    "measured_property": "Stability",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "Yeast abundance protein-fragment complementation assay (AbundancePCA)"
})
reference_metadata = {
    "CI-2A": ("Barley chymotrypsin inhibitor 2A (CI-2A) core domain, residues 22-84 (63 aa)", "UniProt P01053 (residues 22-84)"),
    "CspA": ("E. coli K-12 cold shock protein CspA, residues 5-69 (65 aa)", "UniProt P0A9X9 (residues 5-69)"),
    "FYN-SH3": ("Human FYN SH3 domain, residues 85-141 (57 aa)", "UniProt P06241 (residues 85-141)")
}
inferred = hydro_cleaning_pipeline.get_step_result("infer_mutations_from_sequences")
proteins_with_wt = set(inferred.loc[inferred["inferred_mutations"] == "WT", "name"])
for protein, sequence in hydro_dataset.reference_sequences.items():
    measurement_type = "AbundancePCA fitness difference (variant minus native wild type)" if protein in proteins_with_wt else "AbundancePCA fitness (unscaled DiMSum score)"
    reference_scope, reference_accession = reference_metadata[protein]
    sequence.metadata["dataset_metadata"] = {
        "reference_scope": reference_scope,
        "reference_accession": reference_accession,
        "measurement_type": measurement_type
    }

hydro_dataset.save("cleaned_dataset/cleaned_Hydro_Dataset", save_type="mutcleaner")
hydro_cleaning_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

# Export artifacts as CSV
for artifact_name, artifact_df in hydro_cleaning_pipeline.artifacts.items():
    artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

## CRX Dataset

### Basic Usage

Place `Supplemental_Table_S3.xlsx` from [Shepherdson et al.](https://doi.org/10.1101/gr.279415.124) in `raw_dataset/CRX_Dataset/` and run the example from the directory containing `raw_dataset/`. The cleaner reads the second row (`header=1`) as column headers, uses the canonical 299-residue human CRX wild-type sequence (UniProt `O43186`), retains `normalized_activity_score_mean` (wild type = 1) as the label, and exports zero-based mutation coordinates.

```python
from pathlib import Path

import mutcleaner

# File settings
dataset_filepath = Path("raw_dataset/CRX_Dataset/Supplemental_Table_S3.xlsx")
artifact_dir = Path("logs/CRX_Dataset")
artifact_dir.mkdir(parents=True, exist_ok=True)

# Clean data
crx_cleaning_pipeline = mutcleaner.cleaners.create_crx_cleaner(dataset_filepath, config=None)
crx_cleaning_pipeline, crx_dataset = mutcleaner.cleaners.clean_crx_dataset(crx_cleaning_pipeline)

# Save data
crx_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1101/gr.279415.124",
    "source_url": "https://doi.org/10.1101/gr.279415.124",
    "source_data_url": "https://github.com/barakcohenlab/crx-dms-manuscript",
    "reference_scope": "Full-length human CRX, residues 1-299 (mutated positions 2-299)",
    "reference_accession": "UniProt O43186",
    "measured_property": "Activity",
    "measurement_type": "Mean activity score normalized to wild type",
    "label_unit": "dimensionless",
    "label_direction": "higher_is_more",
    "assay": "Fluorescent transcriptional reporter assay with FACS and barcode sequencing"
})
crx_dataset.save("cleaned_dataset/cleaned_CRX_Dataset", save_type="mutcleaner")
crx_cleaning_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

# Export artifacts as CSV
for artifact_name, artifact_df in crx_cleaning_pipeline.artifacts.items():
    artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.CRXCleanerConfig` for details.
## DBD-2017 Dataset

### Basic Usage

Generate `dt_output_11P.csv` and `dt_output_SR1.csv` by running `1_calc-meanF_11P.R` and `2_calc-meanF_SR1.R` from [JoeThorntonLab/nature-2017_RH-scanning](https://github.com/JoeThorntonLab/nature-2017_RH-scanning) ([Starr et al.](https://doi.org/10.1038/nature23902)), place both files in `raw_dataset/DBD_2017_Dataset/`, and run the example from the directory containing `raw_dataset/`.

The cleaner supports all four combinatorial four-site deep mutational scanning assays across both genetic backgrounds (`AncSR1+11P` and `AncSR1`) and both DNA response elements (`ERE` and `SRE`). Full 82-residue DNA-binding domain reference sequences 鈥?`AncSR1` (GenBank `AJC02122.1`, PDB `4OLN`) and `AncSR1+11P` (`AJC02122.1` plus the 11 permissive substitutions `W22L`, `V39H`, `V42L`, `K74L`, `G76A`, `Q77R`, `R78K`, `K79S`, `E80K`, `R81K`, and `R82L` from [McKeown et al., Fig. S4A](https://doi.org/10.1016/j.cell.2014.09.003)) 鈥?are built into `DBD2017CleanerConfig`. Each 4-character recognition-helix variant (`AAseq`, wild type `EGKA`) is mapped to 1-based DBD positions 25, 26, 28, and 29 (exported as zero-based indices 24, 25, 27, and 28).

Following the original study (`Methods` and `5_assess-replicates.R`), the cleaner removes stop-codon (`*`) variants, the wild-type (`EGKA`) row, low-coverage variants with `pooled.cfu < 15`, and non-finite `pooled.meanF` entries, and retains the calibrated pooled maximum-likelihood mean natural-log GFP fluorescence directly as the label (without subtracting wild type, because `EGKA` has pooled coverage below 15 cells in both `SRE` libraries).

```python
from pathlib import Path

import mutcleaner

ASSAYS = (
    ("AncSR1+11P", "ERE", "dt_output_11P.csv", "AncSR1_11P_ERE"),
    ("AncSR1+11P", "SRE", "dt_output_11P.csv", "AncSR1_11P_SRE"),
    ("AncSR1", "ERE", "dt_output_SR1.csv", "AncSR1_ERE"),
    ("AncSR1", "SRE", "dt_output_SR1.csv", "AncSR1_SRE")
)

REFERENCE_METADATA = {
    "AncSR1+11P": (
        "Full 82-residue AncSR1+11P steroid receptor DNA-binding domain (AncSR1 DBD with 11 permissive substitutions W22L, V39H, V42L, K74L, G76A, Q77R, R78K, K79S, E80K, R81K, R82L; combinatorial mutations at recognition-helix positions 25, 26, 28, and 29; yeast assay expresses an N-terminal SV40 NLS-Gal4 AD-IQQGGSGGS fusion)",
        "GenBank AJC02122.1 (AncSR1 DBD; 11P substitutions from McKeown et al., Cell 2014, Fig. S4A)"
    ),
    "AncSR1": (
        "Full 82-residue AncSR1 steroid receptor DNA-binding domain (combinatorial mutations at recognition-helix positions 25, 26, 28, and 29; yeast assay expresses an N-terminal SV40 NLS-Gal4 AD-IQQGGSGGS fusion)",
        "GenBank AJC02122.1; PDB 4OLN"
    )
}

# File settings
dataset_dir = Path("raw_dataset/DBD_2017_Dataset")

for background, response_element, filename, assay_slug in ASSAYS:
    dataset_filepath = dataset_dir / filename
    artifact_dir = Path("logs/DBD_2017_Dataset") / assay_slug
    artifact_dir.mkdir(parents=True, exist_ok=True)

    # Clean data
    dbd_2017_pipeline = mutcleaner.cleaners.create_dbd_2017_cleaner(dataset_filepath, config={"background": background, "response_element": response_element})
    dbd_2017_pipeline, dbd_2017_dataset = mutcleaner.cleaners.clean_dbd_2017_dataset(dbd_2017_pipeline)

    # Save data
    reference_scope, reference_accession = REFERENCE_METADATA[background]
    dbd_2017_dataset.metadata.update({
        "mutcleaner_version": mutcleaner.__version__,
        "source_doi": "10.1038/nature23902",
        "source_url": "https://doi.org/10.1038/nature23902",
        "source_data_url": "https://github.com/JoeThorntonLab/nature-2017_RH-scanning",
        "reference_scope": reference_scope,
        "reference_accession": reference_accession,
        "measured_property": "Activity",
        "measurement_type": "Calibrated pooled maximum-likelihood mean natural-log GFP fluorescence (pooled CFU >= 15)",
        "label_unit": "dimensionless",
        "label_direction": "higher_is_more",
        "assay": f"Yeast {response_element}2-yeGFP transcriptional reporter FACS-seq assay ({background} background)"
    })
    dbd_2017_dataset.save(f"cleaned_dataset/cleaned_DBD_2017_Dataset/{assay_slug}", save_type="mutcleaner")
    dbd_2017_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

    # Export artifacts as CSV
    for artifact_name, artifact_df in dbd_2017_pipeline.artifacts.items():
        artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.DBD2017CleanerConfig` for details.

## RhoMax Dataset

### Basic Usage

Place `data.xlsx` from [RhoMax / OpsiGen](https://github.com/dina-lab3D/OpsiGen/blob/colab/excel/data.xlsx) ([Sela et al.](https://doi.org/10.1021/acs.jcim.4c00467), compiled by [Inoue et al.](https://www.nature.com/articles/s42003-021-01878-9)) in `raw_dataset/Rho_Max_Dataset/` and run the example from the directory containing `raw_dataset/`.

The cleaner reads `Name`, `Wildtype`, `Sequence`, and `lmax`, standardizes inconsistent wild-type names (`GPB BR` to `GRB BR`, `HvSR` to `HvSRI`) and the mislabeled `PoXeR` P179T entry, trims N-terminal extensions on 341-aa `GlNaR` (61 aa) and 262-aa `BR` (13 aa) sequences to match their wild-type references, reconstructs the missing `IndiR2` wild-type sequence from `IndiR2 S60P`, drops records lacking a wild-type reference, infers amino acid substitutions against each matched wild-type sequence, excludes wild-type rows, and exports zero-based mutation coordinates with maximum absorption wavelength (λmax, in nm) as the label.

```python
from pathlib import Path

import mutcleaner

# File settings
dataset_filepath = Path("raw_dataset/Rho_Max_Dataset/data.xlsx")
artifact_dir = Path("logs/Rho_Max_Dataset")
artifact_dir.mkdir(parents=True, exist_ok=True)

# Clean data
rho_max_cleaning_pipeline = mutcleaner.cleaners.create_rho_max_cleaner(dataset_filepath, config=None)
rho_max_cleaning_pipeline, rho_max_dataset = mutcleaner.cleaners.clean_rho_max_dataset(rho_max_cleaning_pipeline)

# Save data
rho_max_dataset.metadata.update({
    "mutcleaner_version": mutcleaner.__version__,
    "source_doi": "10.1038/s42003-021-01878-9",
    "source_url": "https://www.nature.com/articles/s42003-021-01878-9",
    "source_data_url": "https://github.com/dina-lab3D/OpsiGen/blob/colab/excel/data.xlsx",
    "measured_property": "Activity",
    "measurement_type": "Wavelength of maximum absorption (λmax)",
    "label_unit": "nm",
    "label_direction": "higher_is_more",
    "assay": "Experimental determination of microbial rhodopsin absorption maxima, compiled from multiple studies"
})
rho_max_dataset.save("cleaned_dataset/cleaned_Rho_Max_Dataset", save_type="mutcleaner")
rho_max_cleaning_pipeline.save_artifacts(artifact_dir / "artifacts.pkl", format="pickle")

# Export artifacts as CSV
for artifact_name, artifact_df in rho_max_cleaning_pipeline.artifacts.items():
    artifact_df.to_csv(artifact_dir / f"{artifact_name}.csv", index=False)
```

### Advanced Settings

See {py:class}`mutcleaner.cleaners.RhoMaxCleanerConfig` for details.
