# OMVSeq Frozen research model

Input: protein FASTA. Output: sequence-only association ranking for natural Gram-negative OMV preparations. The score measures support for observed public association, not packaging probability or confirmed vesicle-lumen localization.

Classifier: M1_PLM_global_linear, C=0.01; ten P/U bags. Selection used grouped inner validation on all public release training data; benchmark outer results were not used. Release checkpoint: release-fit-7d3ad6a83053d163.

Evidence scope: A_primary. Full data, reference and mapping provenance is retained by hash. The public A-tier evidence gate passed; measured scope and public panel limitations are recorded in the public report. Xanthomonas public panels and eligibility are reported explicitly. No private data were used.

Locked train-side selected workflow, top 5% (equal reference means):

- G: Recall_known=0.1673; EF_known=3.3375, reference-bootstrap 95% interval [1.8211, 5.0378]; independent references=3.
- H: Recall_known=0.1991; EF_known=3.9393, reference-bootstrap 95% interval [1.9492, 5.3785]; independent references=3.
- H50: Recall_known=0.2028; EF_known=4.0159, reference-bootstrap 95% interval [1.9609, 5.5749]; independent references=3.
- S: Recall_known=0.1673; EF_known=3.3375, reference-bootstrap 95% interval [1.8211, 5.0378]; independent references=3.

Three references give unstable cross-source intervals; S/G represent the same sources in this snapshot. These are exploratory A+B results when the primary gate is unmet. Full per-model/per-reference results are included.

U means unlabeled. Low score does not establish biological exclusion from OMVs. Quality, length, feature distance and ensemble variation flags describe measured applicability. Exact training overlap and known public evidence are reported separately.

No private validation has been run. External validation requires FREEZE.json; EXPLORATORY.json does not authorize independent final-test claims.
