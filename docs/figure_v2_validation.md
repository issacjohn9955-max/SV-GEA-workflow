# Figure System v2 release validation

## Scientific checks

| Check | Result |
| --- | --- |
| Frozen cohort | Verified the split BCF and index against the frozen manifest, BCF sample order, all 1,505 IDs, complete climate design, 84 groups, 34 spatial blocks and 79,200 BCF records. The 1,523 QC registry retains the 13 low-support and 5 unmatched-location dispositions. |
| Whole-genome PCA | Recomputed the score matrix and eigenspectrum from the frozen genotypes. Replay matched the archived first ten sample scores and all eigenvalues. 78,427 of 79,173 ALT columns were variable. Subgroup PCA was fit on 1,326 samples and 63,618 variable ALT columns off Chr1. [PCA receipt](../figures/fig3/data/v2/loco_receipt.json) |
| Environmental PCA | 84 unique climate rows aligned with audited chicken counts, covariance of scores matched the eigenvalues, and standardized spectra summed to 5. Independent raster re-extraction passed for all frozen proxy groups. [PCA receipt](../figures/fig2/validation/v2_environment_pca.json) · [raster scope and thresholds](../figures/fig2/validation/v2_worldclim_render.json) |
| Associations | Reconstructed pilot ALT frequencies from the frozen genotype calls. Replicated archived local-PC3 partial-rank tests. Validated the exact five keys, reference position, END, ALT sequence/index and record IDs. Retained raw subgroup results, missing/testability states, spatial residual diagnostics, and the 84 and 34 omission analyses. [Pilot validation](../figures/fig3/data/v2/config_and_validation.json) |
| Formal interface | Regression-rendered a temporary, segregated fixture. Rejected wrong coordinates, absent ALT–climate combinations, invalid robust-candidate flags and the observed pilot scope supplied as formal associations. No fixture output is published. [Formal requirements](../figures/fig3/output/formal/) |
| Candidate LD and regulation | Verified LD pair call counts against locus diagonals, allele count constraints, and match of panel. ATAC archive lengths and SHA-256 verified. All six deposited GRCg7b peak sets checked by accession and the GEO sample assembly. No sequence liftover was used. [ATAC receipt](../figures/fig4/data/v2/atac_receipt.json) |
| Prediction folds | Checked 98 outer fold audit records. Standard design has 34 complete outer folds and 2,940 OOF rows across 84 groups, five environments and seven models. Verified disjoint groups and blocks, 250 km buffer geometry, and nested holdout membership. Held-out feature perturbation changed projections while retaining training-selected ALTs and training scores in checked inner and outer fits. Independently recomputed inner option selection. [Fold audits](../figures/fig5/data/fold_audit/) |
| Prediction metrics | All 1,680 original ridge OOF rows matched archived keys, predictions, targets and penalties. Independently recomputed 175 metrics rows and 60 paired contrasts. A fresh computational run reproduced the stored SHA-256 manifest, including fold files and raw predictions. The original random forest was checked against the full prepared-input fingerprint, exact archive bytes and matching held-out keys. |
| Generalization limits | All 84 were assessed under 5° blocks, the 250 km buffer, and 10° blocks. The longitude-band coverage was 23 groups. Population-category coverage was 9. The longitude band from 100° east and the Chinese indigenous category did not meet the documented training-support criteria. Feature attribution requires additional design or validation. [Fold eligibility](../figures/fig5/data/folds.tsv) |

## Paper figures and text

The baseline PNG, PDF and SVG checksums are preserved. A full separate paper-only render completed all five figures. All 94 baseline PNGs and 34 v2 PNGs matched their published bytes. Historical checksum manifests remain alongside the current Fig. 1 and 3 manifests. The current gallery includes 128 observed paper panels and the linked Fig. 5G table. New panel PNGs use 600 dpi. The verification checks each raster and single-page PDF, parses all listed SVGs, verifies native text for the Python v2 SVGs, checks the current paths and paper scopes, and validates 17 baseline and v2 artifact receipts. The verification resolved 821 repository-local links and heading targets. Manuscript and presentation assembly are deferred under the repository policy.

[Rendered contact sheets and review](../figures_current/review/) show the baseline and revised outputs. Standalone PDF spot-checks covered Fig. 1E, Fig. 2F, Fig. 3H, Fig. 4G and Fig. 5D. The checked PDFs embed TrueType Unicode fonts. Dense group and annotation panels were checked at their standalone export size. Journal map clearance and final journal layout review remain pending.

## Runtime and commands

The validated environment used Python 3.14.7, NumPy 2.5.3, pandas 3.0.5, SciPy 1.18.1, scikit-learn 1.9.1, Matplotlib 3.11.1, Pillow 12.3.0, bcftools 1.24, R 4.5.3 with jsonlite 2.0.0, and Pandoc 2.9.2.1. The released [prediction configuration](../figures/fig5/config.json) and [input fingerprint](../figures/fig5/data/inputs.json) fix the folds and preprocessing rules. Plot receipts hash the actual WorldClim rasters and completed paper outputs. The nonfatal Matplotlib warning for `violinplot(vert=...)` is recorded because the current compatibility call also supports the repository's minimum version.

```bash
python scripts/restore_panel_data.py final_panel
python tests/verify_final_panel.py final_panel/run.json
python tests/verify_scientific_figures_v2.py
python tests/verify_figure_release.py
python publication/verify.py
```
