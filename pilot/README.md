> 当前正式输入已冻结为[1505只最终面板](../final_panel/README.md)。本页的1484只、79195位点及既有结果属于历史版本。

# Observed chromosome 1 pilot

- **Coordinate window:** contig `1`, VCF POS 1–10,000,000 inclusive on the delivered Jasmine SV panel. The source contig length is 196,449,156 bp. Each included record retains the source CHROM, POS, END, ID, REF and ALT.
- **Source:** the 2026-11-26 curated registry with 1,503 joint VCF columns and 31 supplementary independent calls. The frozen BCF contains a GT-only pilot projection. Full-panel INFO values, DP, GQ and other FORMAT fields stay with the source.
- **Cohort:** 1,484 individuals with five finite climate values across 81 coordinate groups in 31 five-degree grid blocks. The joint VCF contributed 1,453 selected columns. The 31 independent calls match the exact ordered site keys of the joint VCF for this window. Any later region or whole-genome join needs its own compatibility check.
- **Excluded from the common pilot:** 46 pending environment locations and 4 individuals in two two-sample groups. The counts are pilot dispositions. The original 1,534-member retained registry remains the curation baseline.
- **Coordinates:** the delivered values represent a region or breed origin. Each has a corresponding WorldClim 2.1 5 arcmin cell. The analysis uses the regional proxy interpretation.
- **Model:** PC1–3, PC1–5 or PC1–10 from this window, LFMM2 K=5, five environmental predictors, explicit longitude and latitude, RDA 199 reduced-model permutations within the five-degree grid blocks, seed 20261201. ML uses outer block holdout, grouped inner cross-validation and no full-sample PCs.
- **Interpretation:** the run checks reproducibility, alignment, model fitting and output schemas for this window. Significance and prediction performance apply to this analysis scope and should be re-evaluated with a predefined whole-genome design.

| File | Meaning |
| --- | --- |
| `window.gt.bcf`, `window.gt.bcf.csi` | Indexed pilot genotypes with replacement sample IDs and observed GT |
| `samples.tsv`, `groups.tsv` | Exact one-to-one sample map and one-row-per-environment-group design |
| `aligned_environment.tsv` | Individual environment join for all 1,488 individuals with climate, including 4 with insufficient group size for this pilot |
| `cohort_audit.json` | Checks and counts by disposition, plus a hash of ordered variant keys |
| `climate_check.json` | Independent point-extraction comparison for all 83 locations and five variables |
| `window_gt_check.json` | Independent per-record and per-sample GT comparison with the original inputs |
| `run.json` | Portable real-data pilot configuration |
| `expected/` | Reference method summaries and held-out ML predictions |
| `SHA256SUMS` | Exact checksums of committed pilot inputs and reference results |

From the repository root, run `(cd pilot && sha256sum -c SHA256SUMS)` and then follow the [root workflow](../README.md#复跑). The comparison script checks input bytes and reference tables. Changing hardware or software may cause small numeric variation. The bundled expected software information provides the runtime versions used here.

## Rebuild from authorized source inputs

Use the curated metadata table and its selected, indexed 1,503-sample joint VCF. The metadata contains paths to the indexed independent calls. Update those paths for the server hosting the files. The rebuild validates genotype headers, original record keys, groups and finite environment values. Specify a private output location for the original-to-replacement ID map.

```bash
python3 scripts/freeze_curated_window.py \
  --metadata /path/to/retained1534.with_quality_geography.tsv \
  --joint /path/to/SV_1503.user_selected.full.vcf.gz \
  --region 1:1-10000000 --out runs/rebuilt_pilot --local runs/private_key
bcftools index runs/rebuilt_pilot/window.gt.bcf
```

Copy the pilot configuration into the rebuilt directory to use its relative input paths. The public fixture and supplied configuration can also run directly, without access to the original inventory or WorldClim rasters. The optional test scripts accept local sources for independent genotype and climate verification.

## Reference run completed 2026-12-01

The fixture retained all 1,452 source records and yielded 1,313 variable, complete-group allele columns for RDA and 854 complete, variable individual-dosage columns for LFMM2. A separate readback verified 2,154,768 sample-by-record GT fields and found zero differences from the source calls. The lowest window-level complete GT rate was 87.47%.

| Adjustment | RDA global P | RDA eligible axes | LFMM2 discovery rows across environments | Partial rank discovery rows |
| --- | ---: | ---: | ---: | ---: |
| PC3 | 0.210 | 0 | 13 | 0 |
| PC5 | 0.100 | 0 | 11 | 0 |
| PC10 | 0.065 | 0 | 8 | 0 |

LFMM2 discoveries are locus–environment rows at per-environment BH q < 0.05. Genomic-control factors range from approximately 1.58 to 2.74 in this window. Check the complete environment-specific diagnostics and the genomic structure before interpreting a discovery. Climate proxies are repeated within a group. The predictive assessment reports held-out errors for 81 groups in 31 spatial blocks. For BIO3, the geography-plus-SV kernel obtained MAE 4.46 and pooled out-of-fold R² 0.614. For solar radiation the training-mean baseline outperformed the model kernels by RMSE. See the complete [ML metrics](expected/ml/metrics.tsv).

The 46 environment holds contain 16 records localized to a subnational place that still needs a climate point, 5 with multiple candidate counties, 11 zoo records without confirmed city or facility, 10 private-collection records without a precise site and 4 Sri Lanka records with conflicting sources. Keep the source genotype and review these location classes separately before assigning an environmental group.

## Publication figures

The [pilot figure gallery](figures/gallery.pdf) and [individual figures](figures/) were rendered from the completed statistical outputs and sample audit. Use the [plotting guide](../figures/README.md) to rebuild them or change the PC, climate variable, and focal SV.

## Complete output and curation audit

- [Complete first-run output](results/) contains all 12 stages, including full per-locus association tables, RDA scores and loadings, nested ML predictions, input preparation and the executed progress log. [Output map](results/README.md)
- [Environment and cohort audit](environment_audit/) contains all 1,534 retained dispositions, 83 proxy sites, 50 pilot holds, 47 reviewed wild-origin records and 223 prior exclusions, along with the independent climate and GT checks. [Audit map and interpretation](environment_audit/README.md)

The [expected tables](expected/) remain the fixed comparison subset used by `tests/verify_pilot.py`. The full archive records the original first run.
