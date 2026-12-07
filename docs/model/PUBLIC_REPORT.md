# OMVSeq 0.2 public development assessment

The audited snapshot contains 3,277 unique A-tier known positives from 3 independent studies and 3 genera. The fixed amino-acid pool contains 22,884 unique sequences, including complete corresponding reference proteomes and B-only sensitivity sources. Primary scoring uses only the three qualified A-study backgrounds. The start gate passed.

The original v0.1 A+B public pilot is preserved in `versions/v0.1.0/`. Some public proteins, including Aeromonas, were exposed in that pilot. This successor is a public development benchmark with a new source audit and preregistered splits. It is not an independent private test. No private OMV list was accessed or required.

At top 5%, the following are equal-reference means. H and H50 fold fragments are averaged within a reference before comparisons. The 95% EF intervals resample the independent reference panels, with 2,000 draws. Three sources yield unstable cross-source intervals; within-panel homology-group intervals are retained separately.

| benchmark | model | Recall_known | EF_known | EF_known_ci95_low | EF_known_ci95_high | Coverage_known | AP_observed | independent_references |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| G | B0_random | 0.0486 | 0.9693 | 0.8932 | 1.0894 | 0.2402 | 0.2502 | 3 |
| G | B1_physchem_linear | 0.1222 | 2.4383 | 1.5061 | 3.7158 | 0.5033 | 0.4120 | 3 |
| G | B2_physchem_tree | 0.1200 | 2.3929 | 1.5553 | 3.3585 | 0.5042 | 0.4279 | 3 |
| G | B3_homology | 0.0974 | 1.9411 | 1.8014 | 2.0723 | 0.4736 | 0.3215 | 3 |
| G | B4_localization_proxy | 0.1028 | 2.0501 | 1.0631 | 2.9655 | 0.4011 | 0.3088 | 3 |
| G | M1_PLM_global_linear | 0.1673 | 3.3375 | 1.8211 | 5.0378 | 0.6620 | 0.5061 | 3 |
| G | M2_PLM_terminal_physchem_PU | 0.1576 | 3.1442 | 1.8211 | 4.8591 | 0.6349 | 0.4776 | 3 |
| G | Selected_CPU_baseline | 0.1231 | 2.4547 | 1.5553 | 3.7158 | 0.5112 | 0.4202 | 3 |
| G | Selected_PLM_workflow | 0.1673 | 3.3375 | 1.8211 | 5.0378 | 0.6620 | 0.5061 | 3 |
| G | Selected_workflow | 0.1673 | 3.3375 | 1.8211 | 5.0378 | 0.6620 | 0.5061 | 3 |
| H | B0_random | 0.0488 | 0.9650 | 0.9139 | 1.0503 | 0.2401 | 0.2543 | 3 |
| H | B1_physchem_linear | 0.1463 | 2.8946 | 1.6554 | 4.0828 | 0.5859 | 0.4775 | 3 |
| H | B2_physchem_tree | 0.1610 | 3.1854 | 1.7235 | 4.4061 | 0.6320 | 0.5232 | 3 |
| H | B3_homology | 0.1090 | 2.1565 | 1.2225 | 2.9717 | 0.4341 | 0.3269 | 3 |
| H | B4_localization_proxy | 0.1058 | 2.0923 | 1.0969 | 3.0158 | 0.4112 | 0.3233 | 3 |
| H | M1_PLM_global_linear | 0.1991 | 3.9393 | 1.9492 | 5.3785 | 0.7614 | 0.6094 | 3 |
| H | M2_PLM_terminal_physchem_PU | 0.1916 | 3.7895 | 1.8423 | 5.3213 | 0.7272 | 0.5751 | 3 |
| H | Selected_CPU_baseline | 0.1610 | 3.1854 | 1.7235 | 4.4061 | 0.6320 | 0.5232 | 3 |
| H | Selected_PLM_workflow | 0.1991 | 3.9393 | 1.9492 | 5.3785 | 0.7614 | 0.6094 | 3 |
| H | Selected_workflow | 0.1991 | 3.9393 | 1.9492 | 5.3785 | 0.7614 | 0.6094 | 3 |
| H50 | B0_random | 0.0493 | 0.9748 | 0.8832 | 1.1240 | 0.2405 | 0.2543 | 3 |
| H50 | B1_physchem_linear | 0.1544 | 3.0583 | 1.6678 | 4.5111 | 0.6052 | 0.4808 | 3 |
| H50 | B2_physchem_tree | 0.1647 | 3.2621 | 1.7167 | 4.5021 | 0.6408 | 0.5236 | 3 |
| H50 | B3_homology | 0.0922 | 1.8256 | 1.4735 | 2.1277 | 0.4181 | 0.3244 | 3 |
| H50 | B4_localization_proxy | 0.1111 | 2.1993 | 1.0916 | 3.2427 | 0.4255 | 0.3270 | 3 |
| H50 | M1_PLM_global_linear | 0.2028 | 4.0159 | 1.9609 | 5.5749 | 0.7707 | 0.6103 | 3 |
| H50 | M2_PLM_terminal_physchem_PU | 0.1915 | 3.7909 | 1.9212 | 5.1905 | 0.7370 | 0.5761 | 3 |
| H50 | Selected_CPU_baseline | 0.1647 | 3.2621 | 1.7167 | 4.5021 | 0.6408 | 0.5236 | 3 |
| H50 | Selected_PLM_workflow | 0.2028 | 4.0159 | 1.9609 | 5.5749 | 0.7707 | 0.6103 | 3 |
| H50 | Selected_workflow | 0.2028 | 4.0159 | 1.9609 | 5.5749 | 0.7707 | 0.6103 | 3 |
| S | B0_random | 0.0486 | 0.9693 | 0.8932 | 1.0894 | 0.2402 | 0.2502 | 3 |
| S | B1_physchem_linear | 0.1222 | 2.4383 | 1.5061 | 3.7158 | 0.5033 | 0.4120 | 3 |
| S | B2_physchem_tree | 0.1200 | 2.3929 | 1.5553 | 3.3585 | 0.5042 | 0.4279 | 3 |
| S | B3_homology | 0.0974 | 1.9411 | 1.8014 | 2.0723 | 0.4736 | 0.3215 | 3 |
| S | B4_localization_proxy | 0.1028 | 2.0501 | 1.0631 | 2.9655 | 0.4011 | 0.3088 | 3 |
| S | M1_PLM_global_linear | 0.1673 | 3.3375 | 1.8211 | 5.0378 | 0.6620 | 0.5061 | 3 |
| S | M2_PLM_terminal_physchem_PU | 0.1576 | 3.1442 | 1.8211 | 4.8591 | 0.6349 | 0.4776 | 3 |
| S | Selected_CPU_baseline | 0.1231 | 2.4547 | 1.5553 | 3.7158 | 0.5112 | 0.4202 | 3 |
| S | Selected_PLM_workflow | 0.1673 | 3.3375 | 1.8211 | 5.0378 | 0.6620 | 0.5061 | 3 |
| S | Selected_workflow | 0.1673 | 3.3375 | 1.8211 | 5.0378 | 0.6620 | 0.5061 | 3 |


P means observed, qualified association with an OMV preparation. U means biological status is unknown. EF_known, Recall_known, AP_observed and family-equal recovery describe known evidence capture. Scores are not calibrated packaging probabilities. EF_known measures concentration of known evidence in the ranking, not OMV/cellular protein-abundance enrichment. True specificity, PPV and accuracy cannot be inferred from U; vesicle-lumen localization is not established by preparation-level proteomics.

A-tier conversion requires exact source sequence identity, original protein-group support, 1% group/original-search FDR, at least two group peptides and one unique peptide, and sample-specific unique-peptide/MSMS evidence. MBR or quantified-only detections remain B. Ambiguous groups remain Q; reverse/contaminant/site-only groups are X. S01 uses original summary-mapped OMV pellet experiments 9–12 only. S08 retired accessions use the exact historical entry/sequence version 1 and must hash-match the complete strain-306 reference. S09 uses archived source-date version history and immutable reference sequences; the culture JF2267 and paper's search reference M22710-11 are recorded separately.

The complete reference backgrounds are corresponding retrieved strain/reference proteomes; unavailable original search FASTA files are not claimed to be byte-identical. Positives require individually verified historical amino-acid identity. S03 locus/length matches and S02 candidates with unresolved original high-confidence filtering remain outside primary training. The limited B-only S06/S10 sources contribute 2,356 and 54 sequences, respectively. S10 uses the available 129-row author summary and does not pretend to reconstruct the complete paper-reported 451-protein set. The optional manual methods PDF is listed in `MANUAL_DOWNLOADS.md`.

H uses connected components at 30% identity and at least 80% coverage in both sequences. H50 repeats the assessment at 50% identity. Two separately run MMseqs searches are unioned before splitting; mandatory group and exact-sequence intersections, including U, are zero. S holds out study groups; G holds out genera. Each primary genus currently corresponds to one study, so S/G use the same source evidence and do not establish two independent demonstrations of transfer. Test labels are rebuilt from held-out sources only.

All model/C choices use grouped inner validation. Ten PU bags use seeds 17/42/2026 and U:P=5, with capped source/family weights. High-ambiguity training sequences are excluded before fitting imputers, scalers or heads. B1/B2 use physicochemical columns; B4 is an explicitly sequence-derived localization proxy, not an installed PSORTb result. M1 uses frozen global ESM-2 150M vectors; M2 adds N128/C128 and physicochemical features. CPU FP32 extraction was admitted by the actual 200-sequence profile. Full-length sliding windows cover long proteins; only FP16 pooled vectors persist. No residue embeddings, contacts or attention maps are saved. A 650M encoder was skipped because no functioning GPU was available; no 650M result or optional MLP/ESMC result is claimed.

The selected workflow prefers a simpler CPU head unless a PLM configuration improves EF_known by more than 0.02 in every complete matched inner fold, with at least two folds. Public outer metrics do not choose the release family. Full-public release fitting repeats that locked train-side rule using leave-one-genus-out inner folds on the three qualified public genera; its weights have seen the qualified public training backgrounds and are distinct from benchmark checkpoints. All candidate outer results remain visible even when they are not selected.

Architecture, terminal/physicochemical, one-bag/ten-bag, weighting, U:P=1/10, largest-study/family removal, and A versus A+B training sensitivities are retained. A+B training applies its own training-source restrictions and exact test-sequence exclusions; it uses the same primary A test candidates and labels. Length, localization-proxy and physicochemical matched-background controls are auxiliary sensitivities; they do not replace full-reference primary rankings. Unavailable cases and technical failures retain explicit status.

Xanthomonas public challenge status: **PRIMARY_PUBLIC_CHALLENGE_EVALUATED**. Eligibility and measured metrics are in `reports/Xanthomonas_public_challenge.json` and the G rows above. This assessment does not validate any unprovided private list.

Paired comparisons against B1, the train-side selected CPU baseline and the homology control are in `reports/paired_baseline_comparisons.json`. Ensemble SD measures sampling/model variation, not biological probability confidence. Reference protein-ID coverage is retained in `reports/public_id_level_coverage.tsv` alongside sequence-level metrics. Technical coverage, length/similarity strata, family concentration, source hashes, training samples, resource accounting and recovery commands are retained on the server. The decimal disk ceiling remains 3,000,000,000,000 bytes; raw MS downloads and private-data access are zero.

Figures use actual data. Points represent references and black marks their means; those marks are not confidence intervals.

![public_evidence_audit](figures/public_evidence_audit.png)

![sequence_baselines_HSG](figures/sequence_baselines_HSG.png)

![pu_ablations_HSG](figures/pu_ablations_HSG.png)

![plm_architecture_HSG](figures/plm_architecture_HSG.png)

![plm_fusion_sensitivity_HSG](figures/plm_fusion_sensitivity_HSG.png)

![homology_threshold_sensitivity](figures/homology_threshold_sensitivity.png)

![reference_length_coverage](figures/reference_length_coverage.png)

![length_similarity_strata](figures/length_similarity_strata.png)

![family_concentration](figures/family_concentration.png)
