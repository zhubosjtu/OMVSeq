# OMVSeq

[![Version](https://img.shields.io/badge/model-v0.2.0%20%2F%20M1-blue)](https://github.com/zhubosjtu/OMVSeq/releases/tag/v0.2.0) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24930991.svg)](https://doi.org/10.5281/zenodo.24930991) [![License: MIT](https://img.shields.io/badge/source-MIT-green)](LICENSE)

**Prioritize proteins for bacterial outer membrane vesicle (OMV) experiments from a protein FASTA.** OMVSeq ranks a Gram-negative bacterial proteome and exports the top 5% and top 10% for candidate selection. A frozen ESM-2 encoder and ten positive–unlabeled (PU) classifiers learn from public bacterial OMV proteomics; prediction needs amino acid sequences alone.

![OMVSeq: public bacterial evidence trains a fixed model; protein FASTA produces ranked candidate lists.](docs/images/omvseq_workflow.svg)

## Install and run

The ready-to-run distribution includes Python, pinned dependencies, encoder weights, classifier and a public example. It targets **Linux x86_64, glibc >= 2.28**; CPU inference works offline after download and installation. The bundled MMseqs2 build uses AVX2. On Windows, use a compatible Linux environment such as WSL2; the packaged runtime itself is Linux.

Download the two inference archives and their checksum file from the [v0.2.0 release](https://github.com/zhubosjtu/OMVSeq/releases/tag/v0.2.0):

```bash
mkdir -p omvseq-v0.2.0
cd omvseq-v0.2.0
BASE=https://github.com/zhubosjtu/OMVSeq/releases/download/v0.2.0
curl -fL "$BASE/OMVSeq-CPU-Research-0.2.0-Linux-x86_64-py311.tar.gz" -o OMVSeq-CPU-Research-0.2.0-Linux-x86_64-py311.tar.gz
curl -fL "$BASE/OMVSeq-Screening-Tools-0.2.0.tar.gz" -o OMVSeq-Screening-Tools-0.2.0.tar.gz
curl -fL "$BASE/SHA256SUMS" -o SHA256SUMS
sha256sum -c --ignore-missing SHA256SUMS

tar -xzf OMVSeq-CPU-Research-0.2.0-Linux-x86_64-py311.tar.gz
tar -xzf OMVSeq-Screening-Tools-0.2.0.tar.gz
CORE=OMVSeq-CPU-Research-0.2.0-Linux-x86_64-py311
bash "$CORE/install_offline.sh"
bash OMVSeq-Screening-Tools-0.2.0/screen.sh "$CORE"   --proteome "$CORE/examples/public_smoke.faa" --out-dir example_results
```

The public example checks installation and output generation. To screen your organism, supply its complete protein FASTA:

```bash
bash OMVSeq-Screening-Tools-0.2.0/screen.sh "$CORE"   --proteome /path/to/proteome.faa --out-dir my_results --threads 8
```

Keep both archives, extracted files and a writable results directory on a drive with sufficient free space. The CPU archive is approximately 786 MB; the installed environment and output require additional space. Internet access is used for download, while model inference runs locally.

## Input and outputs

Use amino acid FASTA with informative identifiers after `>`. The bundled example is [examples/public_smoke.faa](examples/public_smoke.faa). Records with identical sequences share one ranking entry and retain their accession aliases.

| File | Use |
|---|---|
| `ranking_all.tsv` | All valid unique sequences, ordered by association score |
| `candidates_top5.tsv` | Priority set for a smaller experimental budget |
| `candidates_top10.tsv` | Broader candidate set |
| `screening_summary.json` | Model version, input/sequence counts, candidate counts and output hashes |
| `unscored_inputs.tsv`, when present | Records excluded from scoring, with their recorded status |
| `source_predictions.tsv` and its metadata JSON | Per-record inference results and provenance |

Important columns are `rank`, `protein_id`, `protein_ids` (aliases), `sequence_sha256`, `association_score`, `selected_fraction` and `status`. Candidate counts use `ceil(q × N)`, where N counts valid unique sequences: a proteome with 4,000 valid unique proteins gives 200 top-5% and 400 top-10% candidates. Score ties are resolved by sequence hash.

## Reading the predictions

Higher scores place a protein earlier in the candidate list. The score ranks **OMV-preparation association**, learned from proteins detected in public OMV preparations and the corresponding unlabeled reference proteins. Use top 5% for focused follow-up and top 10% for broader discovery. Treat score values as ranking scores; they are not calibrated percentages of experimental success.

The frozen public-development model gave mean enrichment at the top 5% of **3.94** under homology grouping and **3.34** under study/genus holdout, compared with **3.19** and **2.45** for the selected physicochemical baseline. These comparisons cover three public studies. Enrichment is the observed-positive fraction in a candidate set divided by the evaluated panel's background fraction; it is distinct from the fraction of all OMV proteins recovered. Model and training provenance are described in [docs/model](docs/model).

## Resume and command options

```bash
bash OMVSeq-Screening-Tools-0.2.0/screen.sh "$CORE"   --proteome /path/to/proteome.faa --out-dir my_results --threads 8 --resume
```

`--resume` verifies inputs, model and output hashes and reuses a completed run. Use a new output directory for different input. All screening options, existing-prediction export and troubleshooting are documented in the [usage guide](docs/USAGE.md).

## Downloads and reproducibility

| Release asset | Purpose |
|---|---|
| `OMVSeq-CPU-Research-0.2.0-Linux-x86_64-py311.tar.gz` | Offline CPU runtime, dependencies, model weights, matching source wheel and public test FASTA |
| `OMVSeq-Screening-Tools-0.2.0.tar.gz` | FASTA-to-ranking wrapper |
| `OMVSeq-Public-Training-Inputs-0.2.0.tar.gz` | Public development inputs and provenance for training/evaluation |
| `SHA256SUMS` | Integrity checks for release archives |

Prediction requires the first two archives. The separate training-input archive is for reproducing public development. The [reproducibility guide](docs/REPRODUCIBILITY.md) explains source, runtime, data and model versions. Cloning the source repository provides code and examples; use the release assets to obtain the bundled inference environment and weights.

**Archived software:** [10.5281/zenodo.24930991](https://doi.org/10.5281/zenodo.24930991) preserves the v0.2.0 source, documentation, environment locks, public example and source tests. The binary CPU runtime, weights and full public training inputs are the canonical GitHub release assets. Tags `v0.2.0` and `v0.2.0-archive.1` identify the same frozen source commit; subsequent documentation updates on `main` retain the v0.2.0/M1 model.

## PXO99A OMV proteomics data

The experimental protein/peptide identification reports, sample metadata, frozen sequence mappings, labels and validation outputs are publicly available in the [PXO99A OMV data release v1.0.0](https://github.com/zhubosjtu/OMVSeq/releases/tag/pxo99a-omv-data-v1.0.0). See the [dataset README](data/PXO99A_OMV_v1/README.md) for files, verification and citation.

## Citation, support and license

Cite the archived software version using [CITATION.cff](CITATION.cff). The associated manuscript is in preparation. For a reproducible problem report, open a [GitHub issue](https://github.com/zhubosjtu/OMVSeq/issues) with the software version, command, platform and error message; use the public example when possible.

Project source is available under the [MIT license](LICENSE). Third-party software, encoder weights and public reference data retain their upstream terms; see [third-party notices](third_party_licenses/README.md) and the distribution.
