# Complete 10 Mb pilot output

This directory contains the first completed **chromosome 1, VCF POS 1–10,000,000 inclusive** run. The workflow used **1,484 samples**, **81 environmental groups**, and **31 spatial blocks**. Input BCF, sample IDs, environment groups, configuration, and verification tools are linked in the [pilot guide](../README.md). The same run can be rebuilt into a fresh output directory using the original pilot configuration.

| Directory or file | Contents |
| --- | --- |
| [prepared/](prepared/) | Ordered sample and group designs, SV principal-component eigenvalues, variant/allele eligibility catalogue, group frequencies and LFMM2 dosage matrix |
| [lfmm_pc3/](lfmm_pc3/), [lfmm_pc5/](lfmm_pc5/), [lfmm_pc10/](lfmm_pc10/) | Full per-locus and per-environment association tests, calibration diagnostics, q-filtered discoveries, and R package information |
| [rda_pc3/](rda_pc3/), [rda_pc5/](rda_pc5/), [rda_pc10/](rda_pc10/) | Global, marginal and axis tests, executed permutations, group scores, environment arrows, locus loadings, candidate screen and R package information |
| [partial_pc3/](partial_pc3/), [partial_pc5/](partial_pc5/), [partial_pc10/](partial_pc10/) | Full partial rank estimates, group counts and testability, plus discoveries |
| [ml/](ml/) | Spatial holdout assignments, selected model parameters, all held-out predictions and performance metrics |
| [summary/](summary/) | Comparison across PC specifications and cross-model overlap |
| [progress.json](progress.json), [worker.log](worker.log) | Completed stage list and actual execution log |
| [run_fingerprint.json](run_fingerprint.json), [SHA256SUMS](SHA256SUMS) | Input and code fingerprints and exact checksums for the public archive |

The output checkpoints preserve the first run's input and output signatures. R stage receipts are stored as `source_checkpoint.json` because the public session reports use a generic installation path. Use the archive checksums to verify the published files.

```bash
cd pilot/results
sha256sum -c SHA256SUMS
```

Use the [full environment audit](../environment_audit/) to trace the included and held samples by replacement ID. Association results describe this pilot window. Whole-genome analyses require a prespecified design and separate validation.
