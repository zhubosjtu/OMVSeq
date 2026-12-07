# PXO99A OMV protein and peptide identification data

Version **1.0.0**, released 7 December 2026. Download the data from the [versioned GitHub release](https://github.com/zhubosjtu/OMVSeq/releases/tag/pxo99a-omv-data-v1.0.0).

This dataset accompanies OMVSeq and contains the supplied protein/peptide identification reports from outer membrane vesicle (OMV) preparations of *Xanthomonas oryzae* pv. *oryzae* PXO99A, together with the frozen sequence mapping and validation outputs.

## Samples

| Sample | Culture condition | Biological samples |
|---|---|---:|
| Pre | Before type III secretion (T3S) induction | 1 |
| After | After T3S induction | 1 |

The report contains 564 protein rows and 9,577 peptide rows. The two conditions are pooled for the primary OMV-association endpoint. There is no parental whole-cell or outer-membrane control. Exact medium, isolation protocol, LC–MS/MS settings, search-engine parameters and original search-FASTA version have not yet been supplied; their metadata fields remain null. The original material comprises identification/quantification reports rather than instrument raw-spectrum files.

## Files

| Directory/file | Contents |
|---|---|
| `original/PXO99A_OMV_identification_reports_original.zip` | Byte-identical supplied archive: TXT protein report and Excel workbook with Summary, Protein_quant and Peptide_quant sheets |
| `reports/` | TSV exports of all three workbook sheets; missing intensities are retained |
| `processed/primary_panel.tsv` | Frozen scores, labels, homology families and prelabel partitions for all 4,566 primary-reference sequences |
| `processed/protein_mapping_audit.tsv` | Report-row reconciliation against both reference annotations |
| `processed/peptide_target_mapping.tsv` | Peptide-to-reference sequence-hash mapping |
| `processed/target_groups.tsv` | Prelabel target-family assignments and training-overlap annotations |
| `processed/frozen_primary_metrics.tsv` | Frozen development, reserved-family and whole-cohort summaries |
| `references/` | Validation sequence FASTAs and annotation aliases; source records identified in DATASET_METADATA.json |
| `provenance/` | Source schema, mapping rules, analysis-protocol excerpt and source hashes |
| `DATASET_METADATA.json` | Samples, provenance, evidence counts, missing experimental metadata and transformations |
| `verify_dataset.py` | Integrity, sequence-hash and frozen-ranking verification with standard-library Python |
| `SHA256SUMS` | Checksums for every payload file |

`DATA_DICTIONARY.tsv` defines every primary-panel column. The files labelled original in provenance record their historical workflow state at generation.

`DATA_DICTIONARY.tsv` defines every primary-panel column. The files labelled original in provenance record their historical workflow state at generation.

The primary panel has 361 peptide-supported observed positives. The `observed_omv` column uses 1 for qualifying detections and 0 for unlabeled reference proteins. `condition_Pre` and `condition_After` indicate sample-supported detections. `association_score` is the frozen model's ranking score. `partition` was assigned from target homology families before the supplied identifications were inspected. These partitions protect the model-retention decision; training overlap is separately recorded in the exact/close/near homology columns.

On the reserved-family panel (949 proteins; 93 observed positives), the top 48 proteins include 34 observed positives: 70.8% observed-positive fraction and 7.23-fold enrichment. All released scores and labels are the original frozen outputs; public deposition does not refit the model.

## Verify and cite

After extraction, run `python verify_dataset.py` from any directory. The script verifies the included hashes and reproduces the primary detection and top-5% counts.

Suggested data citation: *PXO99A OMV protein and peptide identification data*, version 1.0.0 (2026), OMVSeq repository. https://github.com/zhubosjtu/OMVSeq/releases/tag/pxo99a-omv-data-v1.0.0

The source archive SHA256 is `530eb16978766458d8a8195424e3d86b81dd0c15315376cb809ac39a25a3af98`.

## Attribution

Experimental reports were supplied by the PXO99A OMV study team. UniProt and NCBI-derived reference sequences and annotations retain their upstream attribution and terms; see [UniProt](https://www.uniprot.org/help/license) and [NCBI](https://www.ncbi.nlm.nih.gov/home/about/policies/). The project's MIT licence applies to software. Cite this versioned data release when using the experimental reports and derived validation tables.
