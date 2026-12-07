# Reproducing OMVSeq

The software/model version associated with the manuscript is v0.2.0/M1. Manuscript revision v0.4 describes the same frozen model.

1. Use the versioned CPU core together with its matching Screening Tools companion for inference.
2. Use the public FASTA example for an installation check; use a complete bacterial protein FASTA for a proteome ranking.
3. Obtain the separate public training-input archive to reproduce public data preparation, model fitting and evaluation. Its provenance is distinct from the model weights.
4. Preserve download checksums and model/FREEZE.json. Cite the archived software version used for an analysis.

Private PXO99A mass-spectrometry identifications are a separate experimental dataset. This source-repository candidate contains public software, public examples and public model documentation. Any later experimental-data deposition has its own repository accession and author release decision.

The CPU distribution has already been tested with offline installation and inference on the server. This handoff preserves that distribution byte-for-byte. The source snapshot here is extracted from its matching Python wheel; it is not a new classifier or re-trained release.
