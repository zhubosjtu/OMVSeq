# OMVSeq

[![Model](https://img.shields.io/badge/model-v0.4.0-blue)](https://github.com/zhubosjtu/OMVSeq/releases/tag/v0.4.0) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24997720.svg)](https://doi.org/10.5281/zenodo.24997720) [![License: MIT](https://img.shields.io/badge/source-MIT-green)](LICENSE)

**Rank proteins from a Gram-negative bacterial proteome for outer membrane vesicle (OMV) experiments.** Supply a protein FASTA to obtain a complete ranking and top-5%/top-10% candidate lists. OMVSeq uses frozen ESM-2 representations and ten positive–unlabelled logistic classifiers.

The current **public24 model (v0.4.0)** was trained on 24 curated public studies spanning 19 genera. PXO99A mass-spectrometry data were used for assessment after the model and its predictions were frozen. Earlier versions and their release assets remain available.

## Install and predict offline

Use Python 3.11 on Linux x86_64 with glibc >=2.28. On Windows, run the Linux distribution through WSL. Download the model archive and checksum file from [v0.4.0](https://github.com/zhubosjtu/OMVSeq/releases/tag/v0.4.0):

```sh
BASE=https://github.com/zhubosjtu/OMVSeq/releases/download/v0.4.0
curl -fL "$BASE/OMVSeq-v0.4.0-public24.tar.gz" -o OMVSeq-v0.4.0-public24.tar.gz
curl -fL "$BASE/SHA256SUMS" -o SHA256SUMS
sha256sum -c --ignore-missing SHA256SUMS
tar -xzf OMVSeq-v0.4.0-public24.tar.gz
python3.11 -m venv omvseq-env
omvseq-env/bin/pip install --no-index --find-links OMVSeq-v0.4.0-public24/wheelhouse -r OMVSeq-v0.4.0-public24/requirements-cpu.txt
omvseq-env/bin/python -B OMVSeq-v0.4.0-public24/software/omvseq_public24.py --bundle OMVSeq-v0.4.0-public24 --fasta proteins.faa --out results/predictions.tsv --threads 8
```

Encoder weights, classifier and pinned dependency wheels are included. Python 3.11 must already be installed. Installation and inference have been tested in a network-disabled environment. A small public input is available at [examples/public_smoke.faa](examples/public_smoke.faa). Keep outputs outside the frozen model directory.

## Outputs

| Output | Contents |
|---|---|
| `predictions.tsv` | All input identifiers, scores, ranks, training-overlap and quality flags |
| `predictions_top5.tsv` | Top 5% candidate sequences and their identifiers |
| `predictions_top10.tsv` | Top 10% candidate sequences and their identifiers |
| `predictions.tsv.json` | Input/model hashes, sequence counts and version |

Identical amino-acid sequences share a score and rank; all identifiers remain in the table. Cutoffs use `ceil(q × N)` valid unique sequences, with sequence hash breaking ties. Supply the complete proteome for whole-proteome ranks. The association score ranks support for OMV proteomic detection.

## Training corpus and model selection

The public corpus contains 82,025 distinct sequences, including 15,441 observed positives and 66,584 unlabelled reference proteins. Twelve studies supply strict A evidence; twelve further studies add B evidence, with documented source differences retained. There are 11,129 A-positive sequences and 4,312 additional B-positive sequences. The final classifier used 82,016 eligible sequences after excluding nine low-quality unlabelled sequences.

All currently curated usable sources in the 28-source audit were included. Two non-vesicle fractionation studies were excluded by scope. Two further sources were quarantined for reconstructed PSM error-control failure or conflicting source FDR. The [source ledger](docs/public24/data/training_source_ledger.tsv) and [snapshot](docs/public24/data/sequence_snapshot.json) give each DOI, counts and decision. Bibliographic metadata candidates that have not completed curation are tracked separately and are not counted as training studies.

Public leave-one-genus-out development removed the heldout genus and all 30%-identity/80%-bidirectional-coverage homology components represented in its test reference panel. Public data alone selected the global ESM-2 model with B-positive weight 1.0. Across 11 genus panels, macro-average precision was 0.501 and mean EF@5% was 3.68. Adding 486 physicochemical descriptors did not improve the selected configuration. [Configurations, folds and full metrics](docs/public24/evaluation/public_development_summary.json) are available.

## PXO99A assessment and comparisons

On the complete author-specified RefSeq reference, 367 of 3,639 distinct sequences had strict peptide support. The public24 model recovered **123/182 top-5% candidates (67.6%; 6.70-fold enrichment)** and **194/364 top-10% candidates (53.3%)**. The three-study model recovered 120/182 in the same reference; the paired difference was not significant. The physicochemical and sequence-homology baselines recovered 100 and 86/182, respectively (Holm-adjusted paired family-bootstrap P=0.040 and 0.012).

On 362 RefSeq proteins scored by all evaluated human-EV methods, OMVSeq recovered 16/19 top-5% candidates, versus 7 for ExoProPred ML, 6 for its hybrid, and 4 each for the ExoPred algorithm reproduction and reconstructed Waury workflow. These are matched-subset comparisons; coverage and paired results are supplied in the validation package. Pre and after denote PSB and 6-h XOM3 conditions, one sample each. Earlier releases had already been assessed on PXO99A; v0.4.0 selection used public outcomes alone.

## Release assets and reproduction

| Asset | Purpose |
|---|---|
| `OMVSeq-v0.4.0-public24.tar.gz` | Frozen model, encoder, inference source and offline dependency wheels |
| `OMVSeq-public24-training-v1.tar.gz` | Public sequences, source observations, frozen features, homology groups and training code |
| `OMVSeq-PXO99A-Validation-0.4.0.zip` | Separate PXO99A labels, frozen scores, mapping evidence and reproducible assessment |
| `SHA256SUMS` | Integrity checks for every release asset |

The training package contains no PXO99A mass-spectrometry labels. To reproduce the released classifier:

```sh
omvseq-env/bin/python -B OMVSeq-public24-training-v1/software/train_reproduce.py --package OMVSeq-public24-training-v1 --out retrained --workers 8
```

Public retraining reproduced the classifier byte-for-byte. The validation package includes `software/reproduce_assessment.py` for replaying primary metrics and paired family intervals. Full historical workflow scripts are retained in [research_workflow/public24](research_workflow/public24); the portable model/training entry points accept explicit package paths. The original identification reports remain in the [PXO99A data release](https://github.com/zhubosjtu/OMVSeq/releases/tag/pxo99a-omv-data-v1.0.0).

Source installation also provides the `omvseq-public24` command. Use the pinned release environment for frozen-model inference. Legacy v0.2.0 commands and assets remain at their original tag.

## Citation and license

Cite the fixed software release used in an analysis; see [CITATION.cff](CITATION.cff). The fixed [v0.4.0 source archive](https://doi.org/10.5281/zenodo.24997720) is maintained through Zenodo, and release assets contain the larger model, public training and validation packages. Source code uses the [MIT license](LICENSE); third-party components, pretrained weights and public data retain their upstream licenses and attribution. See `third_party_licenses/` and the model bundle notices.
