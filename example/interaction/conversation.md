# PhoQ cleaning conversation

## 1. User submits the task

**User**

```text
The data is on abc. Use its login shell for MutCleaner commands over SSH.
For example, use ssh abc 'bash -lc "mutcleaner guide"'.

Please run mutcleaner guide, read the full guide, and follow it.

Clean the dataset at example/inputs/PhoQ.xlsx
and save the result to example/outputs.

Reference sequence on abc:
- example/inputs/phoq_P23837.fasta

Reference materials on abc:
- example/inputs/qiu_2021_paper.pdf
- example/inputs/Qiu_2021_NatComputSci_SI_MOESM1.pdf
```

## 2. Agent reads the guide and investigates the inputs

**Recorded actions**

```bash
mutcleaner guide
mutcleaner guide agent
mutcleaner guide inspect
mutcleaner guide clean
mutcleaner guide measurements
mutcleaner guide output
mutcleaner clean --help
```

**Agent**

The table has two columns, `Variants` and `Fitness`, and 140,517 rows. The `Variants` column contains short sequences describing the mutated sites. I will check the site numbering and Fitness definition against the paper and examine the full table for duplicates, wild-type records, and special cases.

**Agent**

The paper identifies four sites, A284, V285, S288, and T289. Fitness comes from enrichment under high-magnesium conditions. The maximum value in the workbook is 133.59427, while the paper also describes normalization to [0, 1] for CLADE. I will compare the table and supplementary material before adding a transformation.

## 3. Agent presents evidence and asks about cleaning decisions

**Agent**

I have read the MutCleaner guide and completed the full-table inspection. One decision remains about the Fitness scale.

| Check | Finding |
| --- | --- |
| Four-character amino acid combinations | 140,517 rows, all using standard amino acid characters |
| Finite Fitness values | 140,517 |
| Duplicate combinations | 0 |
| Zero-valued Fitness records | 89,506 |
| Wild-type AVST | One row, Fitness = 3.28744733333 |
| Single, double, triple, and quadruple substitutions | 69, 1,830, 23,798, and 114,819 |

The reference FASTA contains 486 amino acids. Residues 284, 285, 288, and 289 are A, V, S, and T, matching the paper. The table supports protein-level output.

### Q1. Fitness scale

**Agent**

Would you like to retain the original Fitness values, or divide all values by the measured wild-type value of 3.28744733333 so that WT equals 1?

The workbook spans 0 to 133.59427. The paper's Methods describe high-magnesium enrichment measurements and normalization to [0, 1] for CLADE. Supplementary Figure 3 describes an absolute Fitness scale with WT = 1, whereas AVST is 3.28744733333 in this workbook. The installed PhoQ cleaner divides by the measured WT value. These observations do not establish why the workbook's WT value differs from the figure's scale.

Both choices retain the same variants but give the labels different numerical meanings. I recommend retaining the original Fitness values while documenting the discrepancy. Alternatively, division by WT follows the scale used by the installed PhoQ cleaner.

### Q2. Variant and wild-type handling

**Agent**

May I reconstruct the complete 486-residue variant sequences, retain all 140,516 non-WT variants, including zero-valued and multi-substitution records, and omit AVST from the standard variant output?

The complete table has no duplicate combinations, missing labels, or non-standard amino acids. One row matches the reference at all four sites. All other rows contain one to four substitutions.

I recommend retaining all measured substitution variants, without an additional Fitness or substitution-count filter. Repeated-measurement aggregation is unnecessary. The expected output is one PhoQ dataset containing `data.csv`, `wt.fasta`, `metadata.json`, and a reproducible `cleaner.py`.

## 4. User confirms the decisions

**User**

Q1. Divide by WT.

Q2. OK.

## 5. Agent prepares and validates the custom step

The custom source executed during the run is embedded in [the generated cleaner](../outputs/PhoQ/cleaner.py).

**Agent**

The small-sample checks passed. WT becomes 1, zero Fitness remains zero, and both single-site and four-site substitutions have the expected numbering. The two original columns are preserved. I am now running read-only inspection across all 140,517 rows to check the generated annotations against the reference.

**Agent**

Full-table read-only validation passed.

- All 140,517 rows remain in the preprocessed table, with added mutation annotations and WT-normalized labels.
- All 140,516 non-WT annotations parse successfully, use valid positions, and match the reference residues.
- There are no duplicate variants.
- Labels equal Fitness / 3.28744733333, are all finite, and span 0 to 40.63769133137. WT equals 1.
- The small-sample checks cover WT, zero Fitness, single substitutions, and four substitutions.

```bash
mutcleaner clean example/inputs/PhoQ.xlsx example/outputs --sheet Sheet1 --custom-cleaner tmp/phoq_cleaning_20261215/phoq_custom.py --sequence-type protein --reference-id PhoQ --reference-fasta example/inputs/phoq_P23837.fasta --mutation-column mutation --mutation-separator , --wild-type-marker WT --offset 1 --label-column fitness_wt_ratio --workers 1
```

## 6. Agent reports completion

**Agent**

Cleaning is complete, and all validation checks passed. Results are saved on abc at the following location.

```text
example/outputs/PhoQ/
```

| File | Contents |
| --- | --- |
| data.csv | Mutation annotations, full protein sequences, and normalized labels for 140,516 variants |
| wt.fasta | The supplied 486-residue reference sequence |
| metadata.json | Dataset size, reference length, and site coverage |
| cleaner.py | Reproducible cleaning script with the executed custom source and parameters embedded |

Each label follows the confirmed rule.

```text
label = original Fitness / 3.28744733333
```

All non-WT variants were retained, including 89,506 zero-valued records and all multi-site substitutions. The single AVST record supplied the normalization baseline and was omitted from the standard variant table. There were no additional filters, aggregations, or failed records.

| Substitutions per variant | Exported variants |
| --- | --- |
| 1 | 69 |
| 2 | 1,830 |
| 3 | 23,798 |
| 4 | 114,819 |
| Total | 140,516 |

The standard output verification command passed for all 140,516 rows, with zero sequence failures and zero invalid labels.

```bash
mutcleaner inspect example/outputs --verify
```

An independent full-table comparison confirmed that each exported sequence matches its source four-site combination, all other positions match the reference, and every label matches the WT division. The output labels span 0 to 40.63769133137.

Output mutation annotations use zero-based numbering, so source positions 284, 285, 288, and 289 become 283, 284, 287, and 288.
