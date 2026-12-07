# Reproducing OMVSeq

The evaluated software/model is **v0.2.0/M1**. Documentation updates on `main` do not change the frozen classifier or encoder.

## Source, model and data

- **Frozen source:** tags `v0.2.0` and `v0.2.0-archive.1`, commit `cb6194e25b1f4002e4d740abd83c6bf2e6478613`. The source under `src/omvseq/` matches the tested CPU distribution's Python wheel.
- **Source archive:** [Zenodo DOI 10.5281/zenodo.24930991](https://doi.org/10.5281/zenodo.24930991), including documentation, environment locks, public FASTA and source tests.
- **Executable model:** the CPU core and matching Screening Tools companion in the [canonical v0.2.0 GitHub release](https://github.com/zhubosjtu/OMVSeq/releases/tag/v0.2.0).
- **Public development inputs:** the separate `OMVSeq-Public-Training-Inputs-0.2.0.tar.gz` asset, with source provenance and training/evaluation inputs.

The binary runtime, weights and complete public training inputs are GitHub release assets. They are distinct from the source-only Zenodo archive. `RELEASE_ASSETS.json` records asset sizes and hashes, and the release supplies `SHA256SUMS`.

## Reproduce prediction

Follow the [README](../README.md) to verify the two inference archives, install offline and run `examples/public_smoke.faa`. The public example is an installation check. For a new organism, supply the complete bacterial protein FASTA and preserve the input, `source_predictions.tsv`, adjacent metadata, `screening_summary.json` and output hashes. See [USAGE.md](USAGE.md) for all wrapper options.

The distribution has passed clean offline installation and prediction on Linux. Packaged inference reproduced frozen reference scores. Identical input sequences share one ranking position; top fractions use the number of valid unique sequences and round up.

## Reproduce public development

Use the public training-input asset together with `configs/`, `docs/model/`, pinned requirements and source tests. Preserve the source-study accessions, reference-sequence versions, label rules and split manifests. Homology-grouped and study-held-out results are development benchmarks; three source studies represent three genera, so study/genus holdout uses the same source panels. Public studies are PXD011378, PXD025405 and PXD034641; their detailed reconstruction and mapping provenance accompany the public inputs.

The PXO99A mass-spectrometry cohort is available as a separate [experimental data release v1.0.0](https://github.com/zhubosjtu/OMVSeq/releases/tag/pxo99a-omv-data-v1.0.0), including the supplied protein/peptide identification reports, sample metadata, frozen labels, scores and mapping outputs. Its [dataset README](../data/PXO99A_OMV_v1/README.md) explains the evidence and verification. The public training-input archive remains the original public-development dataset; the PXO99A cohort was not used to refit v0.2.0/M1.

## Model identity

- Model freeze SHA256: `025ef26f26924bb42b2d5f3f10bef52d04a14f80bdeb9a03eb477e6cbea02167`
- Classifier SHA256: `7d3ad6a83053d1635aa5ef52d42e8b8a9e7b55cf22968613da174c109c199390`

Cite the archived version used for analysis via `CITATION.cff`. Manuscript edits and expanded documentation retain this same model.
