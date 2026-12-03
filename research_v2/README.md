# Missingness and spatial inference development

The [scientific release report](../docs/workflow_development_v2/) describes this development snapshot. All three genotype inputs used by these diagnostics are read-only. No module here creates production associations.

## Input contracts and commands

`CALLS` is the output of `locus_inference/prepare.py`. It requires matching `allele_audit.tsv.gz`, `dosage.npy` and `missingness_by_sample.tsv`. `DESIGN` is the output of `parameter_selection/diagnostic_inputs.py`. Its individual table must be in the same order. `MARKERS` is the selective-panel PCA marker index with column `marker`. `AUDIT` is the original raw FORMAT extraction with one NPZ and TSV per chromosome from `genotype_imputation/audit.py`.

```bash
bash research_v2/launch_validation.sh CALLS DESIGN MARKERS VALIDATION_OUT
bash research_v2/status.sh VALIDATION_OUT
python research_v2/pattern_mixture.py --calls CALLS --design DESIGN --markers MARKERS --output PATTERN
python research_v2/render.py --output PLOTS
```

The launch script uses the existing timestamped 3-attempt wrapper, 3-hour attempt limit, per-replicate resume and a separate read-only tmux view. The screen uses 48 repeats and the holdout uses 144, split evenly between fixed observed and simulated spatial climates. Selection from even and odd ranks in each chromosome's eligible pool gives disjoint tested marker sets. Both exclude structure marker IDs and all four target chromosomes from the LFMM2 Gram matrix. Explicit PCs use the existing whole-genome PCA. They may retain regional information. `--help` for each script lists all inputs.

Additional modules:

- `raw_audit.py` uses an indexed full original VCF and the original per-chromosome NPZ arrays to count missing FORMAT availability and GT encodings. Supply a private alias table for SNP matching; outputs are aggregate.
- `eligibility.py` joins the source ALT catalog and export eligibility in exact matching order. It computes per-ALT descriptive point-biserial associations between remaining missingness and the quantitative design and quality proxies. It keeps every ALT. Existing diagnostic associations can be joined by ALT, environment and method. Evidence tiers 3 and 4 mean exploratory or currently ineligible; all significance fields remain production pending.
- `snp_pilot.py` requires a GRCg7b indexed SNP VCF, an unambiguous alias table, and raw Chr1 TSV/NPZ. All methods use the same targets, individual folds and observed original diploid truth. The nearest neighbors use local distances, ignoring unavailable scaffold values. Evaluated score thresholds are descriptive. Haplotypes and genuine newly recovered calls are outside this pilot.
- `pattern_mixture.py` uses group frequencies with a one-count prior on each allele, then assumes an odds change per climate SD for the unresolved cells. It uses the same complete group design at every scenario within a locus and holds GLS choices fixed. The intervals and P values are conditional on the chosen shift and theoretical expected missing dosage. The odds range is exploratory. See the previous [partial-identification bounds](../docs/locus_inference/#缺失来源及灵敏度) for arbitrary missing counts.
- `ipw_pilot.py` evaluates observed genotype dosage on presampled incomplete ALT across the same four chromosomes. DP and GQ proxies use the other autosomes. Fit pooled slopes with per-ALT intercepts while holding each spatial fold out. Compare weighted and ordinary group responses using the same nuisance design and working GLS covariance. Effective size and clipping are exported. Standard errors condition on propensity estimates.
