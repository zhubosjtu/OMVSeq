# OMVSeq

OMVSeq ranks proteins from Gram-negative bacterial proteomes for outer membrane vesicle association. Supply a protein FASTA to obtain a complete ranking and top-5% and top-10% candidate lists.

## Version and downloads

The model evaluated in the manuscript is **v0.2.0 / M1**. Download the CPU core and Screening Tools companion from the [v0.2.0 release](https://github.com/zhubosjtu/OMVSeq/releases/tag/v0.2.0). Source code and documentation are maintained in this repository. The v0.2.0 source, documentation, public example and source tests are archived on Zenodo: **[10.5281/zenodo.24930991](https://doi.org/10.5281/zenodo.24930991)**. The archival tag `v0.2.0-archive.1` points to the same source commit as `v0.2.0`; the CPU runtime, weights and full public training inputs are distributed in the canonical GitHub release linked above.

| Asset | Contents |
|---|---|
| OMVSeq-CPU-Research-0.2.0-Linux-x86_64-py311.tar.gz | Python runtime, pinned dependencies, encoder weights, classifier, source wheel, public example and model provenance |
| OMVSeq-Screening-Tools-0.2.0.tar.gz | FASTA-to-ranking screening wrapper |
| OMVSeq-Public-Training-Inputs-0.2.0.tar.gz | Public development inputs and provenance for reproducing training and evaluation |

The prebuilt runtime targets Linux x86_64 with glibc >=2.28. The bundled MMseqs2 build uses AVX2. Inference runs on CPUs and supports offline use after installation.

## Quick start with the CPU distribution

```bash
tar -xzf OMVSeq-CPU-Research-0.2.0-Linux-x86_64-py311.tar.gz
tar -xzf OMVSeq-Screening-Tools-0.2.0.tar.gz
CORE=OMVSeq-CPU-Research-0.2.0-Linux-x86_64-py311
bash "$CORE/install_offline.sh"
bash OMVSeq-Screening-Tools-0.2.0/screen.sh "$CORE" \
  --proteome "$CORE/examples/public_smoke.faa" --out-dir example_results
```

Replace the example FASTA with a bacterial proteome for screening. Add `--resume` to reuse verified results for the same input.

## Output

- `ranking_all.tsv`: complete ranking of valid unique protein sequences.
- `candidates_top5.tsv`: priority candidates for follow-up experiments.
- `candidates_top10.tsv`: expanded candidate set.
- `screening_summary.json`: sequence counts, model version and result metadata.
- `unscored_inputs.tsv`, when present: invalid or unscored input records.

Identical amino acid sequences share a score and retain identifier aliases. Candidate counts round up the chosen fraction of valid unique sequences. The score ranks OMV-preparation association learned from observed-positive and unlabeled proteins.

## Source and reproducibility

`src/omvseq/` is copied directly from the tested v0.2.0 Python wheel. `scripts/omvseq_screen.py` and `screening-tools/` provide the candidate-export interface. Public example input, pinned runtime requirements, model descriptions and public provenance are included. See `docs/REPRODUCIBILITY.md` for the relationship between code, model, data and manuscript versions.

## Citation

See `CITATION.cff` for the software citation. Cite the fixed version used in your analysis.

## License

OMVSeq project source is distributed under the [MIT license](LICENSE). Third-party software, model weights and public reference data retain their upstream terms and attribution in `third_party_licenses/` and the distribution.
