# Screening usage

The examples below use the CPU distribution and matching Screening Tools companion from release v0.2.0. Set `CORE` to the extracted CPU package directory after running its `install_offline.sh`.

## Options

| Option | Required/default | Meaning |
|---|---|---|
| `--proteome FASTA` | One input mode required | Protein FASTA for inference and ranking |
| `--predictions TSV` | Alternative to `--proteome` | Export an existing standard OMVSeq prediction TSV; its adjacent `.metadata.json` must be present |
| `--out-dir DIR` | Required | Writable result directory, outside the frozen model directory |
| `--threads INT` | Default 8 | CPU threads requested by the inference pipeline |
| `--resume` | Off | Verify matching source/model/output hashes and reuse complete results or compatible source predictions |
| `--help` | — | Show the wrapper's help |

The shell wrapper supplies `--bundle "$CORE/model"` automatically. The underlying Python interface also exposes `--bundle`; users of `screen.sh` should supply the core directory as the first argument instead.

## Existing predictions

```bash
bash OMVSeq-Screening-Tools-0.2.0/screen.sh "$CORE"   --predictions previous_run/source_predictions.tsv --out-dir exported_candidates
```

The metadata filename for this example is `previous_run/source_predictions.tsv.metadata.json`. Export verifies its frozen-model marker. Keeping the complete results directory preserves this provenance.

## Common questions

**Which FASTA?** Supply proteins from the organism's reference annotation. DNA, RNA, promoters and parental transcriptomes are not required by v0.2.0/M1. Supply the complete proteome when you want proteome-wide top fractions; a selected subset ranks within that subset.

**Why fewer rows than FASTA records?** Identical sequences are collapsed into one ranked entry, with accession aliases in `protein_ids`. Review any `unscored_inputs.tsv` for quality/status exclusions. Candidate budgets count valid unique sequences.

**Can a score of 0.8 be read as an 80% probability?** Use score order to select candidates. Scores are means of discriminative PU heads and have not been calibrated as biological success probabilities.

**Why does a rerun say results already exist?** For the same input, model and wrapper, add `--resume`. For a changed FASTA or model, choose a new directory.

**Installation or platform error?** Confirm Linux x86_64 and glibc >=2.28 (`uname -m`; `ldd --version`), verify archive checksums, and retain the package directory structure. The bundled MMseqs2 executable requires AVX2. Run `bash "$CORE/install_offline.sh"` before prediction. A native Windows executable is not part of this release.

**Permission or storage error?** Place the package and outputs in writable directories. The wrapper creates package-local temporary/cache directories. Keep results outside `$CORE/model` and retain the model's `FREEZE.json`.

**How can I reproduce public training?** Download the Public Training Inputs archive and use the source configuration, environment locks and provenance described in [REPRODUCIBILITY.md](REPRODUCIBILITY.md).
