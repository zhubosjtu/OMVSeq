# Changelog

## v0.4.0 (2026-12-09)

- Train on all 24 currently curated usable public studies across 19 genera, with 15,441 observed positive sequences.
- Select evidence weight and feature mode using public genus/homology-blocked development.
- Freeze the global ESM-2 PU classifier before the new PXO99A assessment.
- Export whole-proteome rankings,top5%/top10% candidates and quality/training-overlap flags.
- Distribute separate public training and PXO99A validation packages;include portable retraining and assessment entry points.
- Verify offline installation and prediction;public retraining reproduces the released classifier byte-for-byte.

## v0.2.0

Earlier three-study model and offline CPU distribution, retained at the original release tag.
