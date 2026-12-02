---
title: "Structural variation and regional climate in chickens: a reproducible genotype–environment pilot"
author: "[Author names and affiliations to be supplied]"
---

Running title: Chicken SV–environment analysis

Correspondence: [Name, institution, postal address, and email]

Article type: Original Research format demonstration for *Poultry Science*

## ABSTRACT

Structural variants (SVs) provide a complementary representation of genetic variation for studying environmental differentiation in chickens. We organized an auditable chicken SV resource and evaluated genotype–environment methods in a prespecified 10-Mb chromosome 1 pilot. Of 1,523 animals retained after genotype quality review, 1,505 were included in a shared analysis cohort assigned to 84 regional climate proxies in 34 spatial blocks. We tested five WorldClim variables using group-level partial rank correlation, partial redundancy analysis (RDA), and individual-level latent factor mixed models (LFMM2). The pipeline compared adjustment for 3, 5, or 10 structural-variant principal components. Joint and single-environment LFMM2, sensitivity to latent dimension, and nested spatial prediction were tested on the same cohort. The pilot comprised 1,452 SV records, represented by 1,451 alternative-allele columns. The RDA global permutation P values were 0.160, 0.085, and 0.105, respectively; no models passed the global screening gate. LFMM2 yielded environment-specific candidate rows whose interpretation depends on model adjustment, testability, and genomic-control calibration. For isothermality, the spatially held-out geography-plus-SV ridge model produced a mean absolute error of 4.44 across the proxy locations. The analysis demonstrates reproducible linkage, alternative model fitting, and spatial validation using observed SV data. Selection and ecological interpretation of individual SVs require prespecified genome-wide analyses and independent evidence.

Key words: chicken, structural variant, climate, landscape genomics, spatial validation

## INTRODUCTION

The distribution of domestic chickens across diverse environments reflects domestication, dispersal, breed formation, and subsequent management (Wang et al., 2020). Climate-associated genomic differences can arise alongside population structure and geography. A geographic association is therefore insufficient evidence of adaptation on its own. A previous chicken study combined multiple complementary genotype–environment approaches to compare the support for climate-associated SNPs (Zhao et al., 2025). SVs add alternative alleles with distinct frequency and missingness patterns; these patterns motivate explicit checks of which individuals, loci and environments contribute to each model.

Univariate, multivariate and prediction analyses answer distinct questions. Individual-level LFMM2 accounts for latent structure while estimating conditional climate effects (Caye et al., 2019). Group-level RDA evaluates joint environment-associated changes across marker frequencies (Forester et al., 2018). Spatially structured holdout sets assess how climate prediction transfers to geographic blocks (Roberts et al., 2017). We assembled an auditable SV–environment workflow and used a chromosome 1 window to assess the portability of its inputs, models, and graphics.

## MATERIALS AND METHODS

### Ethical and data provenance statement

The analysis uses previously generated genotypes. Before submission, insert the original study accessions, permissions and relevant institutional approval references for every data source, and identify any newly collected material. The public workflow uses replacement identifiers and keeps the proof of correspondence to source IDs with the original registry.

### Cohort and environments

The inventory comprised 1,757 records. The genotype-quality review retained 1,523 animals. Of these, 1,518 had a complete environmental proxy, although 13 animals belonged to groups below the shared minimum-size rule. The remaining five lacked an accepted environmental assignment. The common analysis cohort therefore included 1,505 individuals across 84 proxy locations. Figure 1 organizes the 1,505 frozen GEA samples by named breed and broad geographic or breeding class. Supplementary Figures S01 and S02 describe the preceding quality-control cohort. Coded lines without resolved names retain their registry codes. Proxy locations were based on documented breed or regional provenance. The workflow records stated precision, evidence and uncertainty separately from numeric raster verification.

Isothermality (BIO3), precipitation seasonality (BIO15), precipitation of the warmest quarter (BIO18), annual mean wind speed, and annual mean solar radiation were extracted from WorldClim 2.1 climate normals for 1970–2000 at 5 arcmin resolution (Fick and Hijmans, 2017). Wind and solar radiation were calculated from monthly values, with solar radiation converted to W/m². The climate table is supplied as a location-level design and a separately audited individual join. Spatial blocks used a fixed 5-degree grid.

### Observed SVs and structure

The validation window covered positions 1 to 10,000,000 on chromosome 1. SV records were split into ALT columns for analysis. The observed alternative dosage was scaled to a two-copy individual scale using observed ploidy, and group frequencies used observed allele counts and observed ploidy. Incomplete GT remained missing. Mean projection was used for the work matrix of the PCA only. The first 3, 5 or 10 SV PCs from the same PCA were used to assess sensitivity to structure adjustment. The prepared matrix records the observed individual call count and the number of groups with estimable frequency for every ALT column.

### Association analyses

Group-based partial rank correlation tested each climate variable separately while accounting for SV PCs, longitude and latitude. Each locus used its observed group subset. Nominal P values were corrected across testable alleles for each environment and PC design using the Benjamini–Hochberg procedure. The sensitivity branch compared the unadjusted, PC-only, and autosomal test-family settings; the latter changes the multiple-testing family. For significant focal pairs the branch refits the association after omitting each group in turn, keeping the original PC basis fixed.

Partial RDA used complete variable group allele frequencies with all five climates as joint constraints and the same explicit covariates. It used 199 reduced-model permutations within spatial blocks and reported overall, marginal and constrained-axis tests. The overall test and within-model axis adjustment gated exploratory loading tails. The sensitivity analysis compared absolute standardized loadings above 3, 3.5 and 4. These thresholds are interpreted after the global and axis gates.

LFMM2 used complete, variable observed individual ALT dosage columns. Joint models included all five climates together with the specified PCs and geography. Main analyses fixed latent K at 5; the extension compared K values of 3, 5 and 10 at PC3 and fitted each climate separately at K = 5 on the same individuals and allele columns. Tests produced effect estimates, nominal P values, genomic-control calibrated P values and within-environment BH q values. RDA exploratory support was combined with matching environment–allele signals from LFMM2 and partial rank correlation using effect-direction concordance. This intersection was treated as descriptive evidence prioritization.

### Spatial prediction

We predicted location-level regional climate using a mean baseline and models supplied with geography, SV frequencies, or both. Kernel ridge tuning used grouped inner validation within each outer leave-one-spatial-block-out fold. Marker eligibility, variance ranking and missing-feature projection were computed on training groups. An optional random forest used the same outer blocks and its own grouped tuning of leaf size and candidate feature fraction, with up to 200 training-selected SV features. Targets were centered and scaled using training values for forest fitting. Held-out errors were summarized per climate variable. The prediction comparison concerns out-of-block climate reconstruction.

## RESULTS

### Cohort and data validation

The 1,505 analysis samples linked one to one to the BCF columns and to the individual environment table. All 84 representative locations had independently verified values for the five climates. The full frozen genotype panel contained 79,200 SV graph records; the analyses reported here used only the 1,452 chromosome 1 records in the pilot window. Figures 1 and 2 show cohort composition, proxy locations and equally weighted group-level climate summaries. Supplementary Figures S08 and S09 show window PCA and ALT testability. There were 1,441 variable columns for PCA, 848 complete variable columns for LFMM2, and 1,301 complete variable group-frequency columns for RDA.

### Association and model sensitivity

The overall partial RDA permutation P values were 0.160, 0.085 and 0.105 for PC3, PC5 and PC10, respectively. The global gate consequently yielded no exploratory RDA loading candidates in the pilot. The joint LFMM2 fit returned 13, 12 and 7 significant allele–environment rows at these specifications. Rows can include repeated alleles across climates. Genomic-control factors ranged approximately from 1.62 to 2.99. Supplementary Figures S14 and S15 show discovery counts across latent dimensions and compare joint and single-environment effects. Supplementary Figures S17 and S18 show the blocked RDA tests and axis gates. Figure 3B–G shows the Chr1 pilot association scans, matched statistics, ordination, sensitivity, calibration and evidence counts. Figure 4 illustrates regional context for pilot candidates, with SV000001443_A1 × BIO18 as the detailed example. Fig. 3A and genome-wide association and fine-scale panels remain pending.

### Spatial prediction

In the 84-group isothermality analysis, the geography-plus-SV ridge model produced MAE 4.44 and pooled held-out R² 0.683. The corresponding mean, geographic and SV-only baselines returned MAE 8.53, 5.57 and 6.68. Supplementary Figure S20 shows model-specific held-out isothermality error. The random forest provides a nonlinear benchmark under the same outer spatial partition (Supplementary Figure S23); inner search and feature budgets are algorithm-specific.

## DISCUSSION

The pilot linked the same freeze of genotypes and regional climate to several inferential and predictive analyses. The methods' eligibility criteria generated different denominators, making comparison of raw candidate counts insufficient. Joint LFMM2 effects are conditional on the other fitted climates. Single-climate effects may also capture a correlated environmental gradient. Discrepancies between these settings can therefore reflect both conditioning and a change in latent factors.

The proxy designs share one climate vector across multiple individual genotypes. Independent observational support for climatic contrasts is governed by the climate groups and spatial structure. Location-linked ancestry, artificial selection and management history can provide alternative explanations for signals. Genomic control and additional PC adjustment are useful diagnostics. They do not remove all dependence or substitute for independent cohort validation.

For subsequent whole-genome analysis, the environmental predictor set, admissible groups, structure adjustment, multiplicity family, and spatial holdout blocks should be defined before interpretation. Regional, ancestry-matched replication and orthogonal functional evidence are needed to connect candidate structural variants with biological mechanisms. The provided analysis and graphics templates can be updated without changing the original pilot archive.

## CONCLUSIONS

An observed SV resource and audited environmental assignments supported reproducible model fitting and spatial prediction in the chicken chromosome 1 test window. The pilot provides a documented basis for subsequent genome-wide evaluation under prespecified models.

## DATA AND CODE AVAILABILITY

Frozen public inputs, audit and provenance tables, executables, and figure sources are available in the [SV–GEA workflow repository](https://github.com/issacjohn9955-max/SV-GEA-workflow). Add study accession numbers before submission.

## ACKNOWLEDGMENTS

[Insert contributors, funding, institutional support, and relevant disclosures.]

## DISCLOSURES

[Insert author declarations, competing interests and CRediT contributions before submission.]

## REFERENCES

Caye, K., B. Jumentier, J. Lepeule, and O. François. 2019. LFMM 2: fast and accurate inference of gene-environment associations in genome-wide studies. Mol. Biol. Evol. 36:852–860. [DOI](https://doi.org/10.1093/molbev/msz008).

Fick, S. E., and R. J. Hijmans. 2017. WorldClim 2: new 1-km spatial resolution climate surfaces for global land areas. Int. J. Climatol. 37:4302–4315. [DOI](https://doi.org/10.1002/joc.5086).

Forester, B. R., J. R. Lasky, H. H. Wagner, and D. L. Urban. 2018. Comparing methods for detecting multilocus adaptation with multivariate genotype–environment associations. Mol. Ecol. 27:2215–2233. [DOI](https://doi.org/10.1111/mec.14584).

Roberts, D. R., et al. 2017. Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. Ecography 40:913–929. [DOI](https://doi.org/10.1111/ecog.02881).

Wang, M.-S., et al. 2020. 863 genomes reveal the origin and domestication of chicken. Cell Res. 30:693–701. [DOI](https://doi.org/10.1038/s41422-020-0349-y).

Zhao, X., et al. 2025. Genome-environment association analysis reveals climate-driven adaptation of chickens. Genet. Sel. Evol. 57:43. [DOI](https://doi.org/10.1186/s12711-025-00989-9).

## FIGURE LEGENDS AND FIGURES

Figures 1–2 describe the frozen cohort. Figures 3B–G and 4A–G show the Chr1 pilot. [Complete panel gallery](../../figures_current/README.md).

![Figure 1A. Global and Asian locations of the 84 representative environmental points for the frozen 1,505-chicken panel.](../../figures/fig1/output/gea/paper/Fig1A/Fig1A_map.png){width=6.5in}

![Figure 1B. Selected breed counts within the frozen GEA panel.](../../figures/fig1/output/gea/paper/Fig1B_bar/Fig1B_bar.png){width=6.5in}

![Figure 1C. Chinese indigenous breeds, junglefowl taxa and other domestic breeds in the frozen GEA panel.](../../figures/fig1/output/gea/paper/Fig1C_bar/Fig1C_bar.png){width=6.5in}

![Figure 2A. WorldClim 2.1 isothermality and the 84 environmental proxy points. The other four climate maps are indexed in the gallery.](../../figures/fig2/output/A_bio3.png){width=6.5in}

![Figure 2B. Distributions of the five climate variables in their original units, with equal weight per environmental group.](../../figures/fig2/output/B_raincloud.png){width=6.5in}

![Figure 2C. Pearson correlations across the 84 environmental groups.](../../figures/fig2/output/C_pearson.png){width=6.5in}

![Figure 2D. Climate-only variance inflation factors.](../../figures/fig2/output/D_vif.png){width=6.5in}

![Figure 2E. Three highest and three lowest group values per climate variable.](../../figures/fig2/output/E_extremes.png){width=6.5in}

![Figure 3B. Chr1 pilot PC3 LFMM2 associations, with per-environment BH q ≤ 0.05 highlighted.](../../figures/fig3/output/pilot/Fig3B_manhattan.png){width=6.5in}

![Figure 3C. Chr1 pilot statistics matched by ALT locus and climate. BIO18 is shown here.](../../figures/fig3/output/pilot/Fig3C_BIO18.png){width=6.5in}

![Figure 3D. Chr1 pilot PC3 partial RDA ordination. The blocked overall permutation P value is 0.160.](../../figures/fig3/output/pilot/Fig3D_rda_biplot.png){width=6.5in}

![Figure 3E. Chr1 pilot overlap of significant ALT–environment pairs across the three PC specifications.](../../figures/fig3/output/pilot/Fig3E_pc_sensitivity.png){width=6.5in}

![Figure 3F. Chr1 pilot observed and expected LFMM2 probabilities before and after genomic-control adjustment.](../../figures/fig3/output/pilot/Fig3F_qq.png){width=6.5in}

![Figure 3G. Chr1 pilot tested and significant ALT loci, with joint support evaluated only in the common tested set.](../../figures/fig3/output/pilot/Fig3G_evidence.png){width=6.5in}

![Figure 4A. Chr1 pilot, SV000001443_A1 × BIO18. Regional LFMM2 association and nearby gene context.](../../figures/fig4/fig4A_regional_association/output/pilot/SV000001443_A1__BIO18/regional.png){width=6.5in}

![Figure 4B. Chr1 pilot, SV000001443_A1 × BIO18. Observed ALT composition across environmental proxy groups over WorldClim BIO18.](../../figures/fig4/fig4B_geographic_frequency/output/pilot/SV000001443_A1__BIO18/worldclim.png){width=6.5in}

![Figure 4C. Chr1 pilot, SV000001443_A1 × BIO18. Partial rank residuals and the archived sensitivity estimates.](../../figures/fig4/fig4C_environmental_gradient/output/pilot/SV000001443_A1__BIO18/partial_rank.png){width=6.5in}

![Figure 4D. Chr1 pilot, SV000001443_A1 × BIO18. Observed ALT frequency by audited breed grouping.](../../figures/fig4/fig4D_population_frequency/output/pilot/SV000001443_A1__BIO18/breed_frequency.png){width=6.5in}

![Figure 4E. Chr1 pilot, SV000001443_A1 × BIO18. Conditional LFMM2 effect and test calibration across PC adjustments.](../../figures/fig4/fig4E_robustness/output/pilot/SV000001443_A1__BIO18/lfmm_robustness.png){width=6.5in}

![Figure 4F. Chr1 pilot, SV000001443_A1 × BIO18. Local ALT-dosage linkage disequilibrium in the full pilot cohort.](../../figures/fig4/fig4F_local_LD/output/pilot/SV000001443_A1__BIO18/ld_all.png){width=6.5in}

![Figure 4G. Chr1 pilot, SV000001443_A1 × BIO18. Breakpoint and nearby regulatory annotation evidence.](../../figures/fig4/fig4G_SV_architecture/output/pilot/SV000001443_A1__BIO18/regulatory_context.png){width=6.5in}

## SUPPLEMENTARY FIGURES

![Supplementary Figure S01. Genotype eligibility, climate linkage and common analysis counts across the curated inventory.](../../figures/supplement/publication/panels/01_cohort/01_cohort.png){width=6.5in}

![Supplementary Figure S08. Individual SV principal components from the chromosome 1 10 Mb window, colored by isothermality.](../../figures/supplement/publication/panels/08_pca/08_pca.png){width=6.5in}

![Supplementary Figure S09. Numbers of alternative-allele columns available for PCA, LFMM2 and partial redundancy analysis (RDA).](../../figures/supplement/publication/panels/09_callability/09_callability.png){width=6.5in}

![Supplementary Figure S14. Number of joint LFMM2 isothermality discoveries under K = 3, 5 or 10 on the same PC3 cohort and observed dose matrix.](../../figures/supplement/publication/panels/14_k/14_k.png){width=6.5in}

![Supplementary Figure S15. Matched joint and single-environment LFMM2 standardized effect estimates for isothermality at PC3 and K = 5.](../../figures/supplement/publication/panels/15_paired/15_paired.png){width=6.5in}

![Supplementary Figure S17. Partial RDA overall permutation P values under three SV PC specifications.](../../figures/supplement/publication/panels/17_rda_tests/17_rda_tests.png){width=6.5in}

![Supplementary Figure S20. Spatially held-out isothermality mean absolute error across the mean, geographic, SV and combined kernel ridge benchmarks.](../../figures/supplement/publication/panels/20_ml/20_ml.png){width=6.5in}

![Supplementary Figure S23. Spatially held-out isothermality mean absolute error for the forest benchmark, using the same outer spatial blocks.](../../figures/supplement/publication/panels/23_forest/23_forest.png){width=6.5in}

![Supplementary Figure S02. QC retained samples by audited breed presentation category.](../../figures/supplement/publication/panels/02_categories/02_categories.png){width=6.5in}

![Supplementary Figure S18. RDA constraint-axis tests and screening gates.](../../figures/supplement/publication/panels/18_rda_load/18_rda_load.png){width=6.5in}
