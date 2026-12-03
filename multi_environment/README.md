# Marginal multi-environment GEA

The [research release](../docs/multi_environment/) records the observed 35-factor panel, working inference, and production decision. Historical five-environment inputs and the Word/PPT snapshot retain their original scope.

## Portable inputs and execution

Use the Python scientific environment from [deployment](../deployment/). Install NumPy, pandas, SciPy, Matplotlib, scikit-learn and Pillow as recorded in the existing dependency file. Reuse or recreate the selective-panel call matrix, ALT audit, sample QC, individual design, group PC design and 30,177-marker index from the [locus and parameter reproduction workflows](../docs/locus_inference/). Use the original 5 arcmin local TIFF directory to reproduce the environmental panel. The published 35-factor inputs already contain checked group and individual tables and raster hashes.

```bash
python multi_environment/environment.py --frozen final_panel --rasters RASTERS \
  --group-pcs DIAGNOSTIC_INPUTS/group_design.tsv \
  --sample-qc CALLS/missingness_by_sample.tsv --output ENVIRONMENT

bash multi_environment/launch.sh --config multi_environment/config.json \
  --environment ENVIRONMENT --calls CALLS \
  --individual DIAGNOSTIC_INPUTS/individual_design.tsv \
  --group-pc DIAGNOSTIC_INPUTS/group_design.tsv --markers STRUCTURE/pca_markers.tsv \
  --out RUN --mode validation --workers 16
bash multi_environment/status.sh RUN

python multi_environment/summarize.py --run RUN --environment ENVIRONMENT --out RESULTS
python multi_environment/check.py --environment ENVIRONMENT --run RUN --combined RESULTS
python multi_environment/render.py --combined RESULTS --environment ENVIRONMENT --output FIGURES
```

Run the launch arguments with `--dry-run` to verify input identity without computing. Pilot omits simulations; validation runs both the stratified observed diagnostic and fixed-climate simulations. CPU consumption is bounded by the worker count, with one BLAS thread per worker. Choose a modest number of workers for external full families because mask data and intermediate matrices consume memory per process. Each environment shard is atomically written, fingerprinted and revalidated on resumption. The detached wrapper logs timestamps, retries up to three times with a 15-second interval and uses a three-hour execution window per attempt. tmux watches status independently. Persist the Gram cache, per-environment shards, root manifest and combined manifest when moving or resuming a run.

Production requires a future reviewed configuration with `production_ready: true`, explicit `--mode production --authorize-production --receipt RECEIPT`, a destination host distinct from the development host, and matching configuration/input SHA-256 values. The receipt fields are illustrated in [production receipt template](production_receipt.template.json). Input hashes are in the validation dry-run receipt. Production currently fails closed. The batch runner supports all represented autosomes once authorized. Unverified Z/W calls remain in the source catalog. The checkpointed validation mode is tested on this server; full-scale production runtime and memory have not been measured. Under a reviewed release run the audited concatenation command to produce within- and cross-environment corrections.

## Methods and outputs

Fit separately to each standardized climate, retaining shared PC and geography nuisance inputs. Estimate a distinct LFMM2 factor space for each climate, PC design and held-out chromosome, using nested leading components for K within that space. Cache the shared chromosome Gram matrices. Reuse observations and group frequencies for identical valid genotype masks. Group tests require three diploid calls per included group and report the individuals in the included groups. Each group response is mean dosage, i.e. twice the frequency among called alleles. Nominal OLS and GC are comparators, together with CR2 and a distance-weighted group-score HAC. Partial rank uses the residual ranks of PCs/geography and a nominal t reference. Group GLS test calibration is assessed separately from these comparators. `k: 0` labels an explicit-PC group model, with no LFMM2 K=0 fit. Existing multivariable conditional GEA and standard partial RDA keep their separate estimands and complete matrix requirement. The 9-factor design and environment PC scores provide separate inputs for future conditional analyses.

Only standardized marginal exposure effects from the same dosage model can be compared directly. P values and adjusted quantities from the pilot or uncalibrated models are diagnostic. Families are defined for each method and PC/K specification, within environment and across all eligible registered ALT × environment combinations. Omitted tests contribute implicit P=1, including members that do not pass a model-specific fit. Complete and incomplete ALT are in one family. Ecological categories also use a Bonferroni category gate with equal allocation and Holm within each opened category. On valid P values this controls familywise error, a distinct target from BH. BY is provided as a dependence-sensitive FDR comparison. Correlation clusters annotate co-evidence so correlated exposures do not count as separate replications.

The Fig. 3 renderer uses scoped association and manifest inputs, supports multi-track visualization, and marks trial output as diagnostic. Published trial CircOS uses only four chromosomes; the formal coordinate/contig contract remains in [Fig. 3](../figures/fig3/output/formal/). Fig. 4 plots standardized effects and diagnostic intervals across the focal pilot exposure and its correlated environments. [prediction.py](prediction.py) exercises Fig. 5 with seven climate targets and training-only transforms in nested spatial folds.

## Candidate evidence

1. **Exploratory.** Prioritize observed diagnostic P ≤0.001 on the common pilot PC5/K20 GLS family. Record raw P, effect, interval, missing-rate priority, correlated environment group and family adjustments. The cutoff controls review workload.
2. **Statistically calibrated.** Require accepted independent calibration at the declared testing scale, a prespecified correction, sufficient power, sensitivity to PC/K, and an auditable review receipt tied to the ALT–environment key.
3. **Robust candidate.** Require level 2 and reviewed concordance across relevant missingness sensitivity and spatial methods. Same-cohort corroboration remains same-cohort evidence.
4. **Independently supported.** Require level 3 and clearly described external cohort replication, independent read/genotype evidence, or a targeted experiment. Each evidence type supports a different part of the hypothesis. Genotype confirmation alone supports the call; a replicated association or experiment provides separate biological evidence.

`evidence.py` checks sequential promotions with hash-linked relative review files and rejects promotion from exploratory statistics to calibrated status. The [ledger template](evidence_ledger.template.tsv) records these keys. Reviewers must verify study design and conclusions in each linked receipt.
