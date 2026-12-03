---
title: "Callability, population structure and spatial inference in chicken pangenome structural variant–environment analyses"
subtitle: "Working research manuscript · pre-production validation"
author: "[AUTHOR_NAMES_AND_AFFILIATIONS]"
date: "3 December 2026"
lang: en-US
---

**Correspondence** [CORRESPONDING_AUTHOR_AND_CONTACT]

**Scope.** This manuscript synthesizes observed cohort and genotype data, independent statistical simulation and a historical chromosome 1 pilot. The formal genome-wide association scan is pending.

# Abstract

Pangenome genotypes expand the diversity of structural variants (SVs) available for landscape genomics. Their utility depends on how genotype uncertainty, repeated environmental exposures and spatially patterned ancestry affect inference. We developed a missingness-aware workflow for 1,505 chickens assigned to 84 representative environment groups in 34 geographic blocks. The source data contained 79,200 graph variant records and 79,173 alternative-allele (ALT) features. Selective SV self-imputation resolved 54,344 of 3.80 million missing genotype calls. Among calls accepted in masking validation, exact concordance was 96.90% at 14.86% acceptance. Locus-wise analysis enabled group spatial generalized least squares (GLS) for 65,486 ALT features, including 21,566 incomplete features excluded by the older filter. In fixed-climate simulations using a 334-ALT family, cross-fitted inverse probability weighting reduced mean per-environment false discovery rate (FDR) from 1.90% to 1.39% under the tested missing-at-random (MAR) mechanism. Under genotype-dependent missingness, the corresponding FDR values were 20.69% and 21.30%. An earlier validation with a 50,472-ALT family yielded 3.80% mixed FDR and 3.56% BH power under fixed observed climate. These findings describe the assumptions and detection limits relevant to the eventual genome-wide scan. Group spatial GLS remains a candidate. Five principal components provide the working specification, with ten retained for sensitivity analysis. The latent dimension and production model remain pending independent acceptance.

**Keywords** chicken · structural variation · genotype callability · landscape genomics · spatial GLS · latent factors

# Introduction

Chicken populations span environments that differ in temperature seasonality, rainfall, wind and solar exposure. Breed history, management, migration and past selection can all contribute to geographic patterns of genetic variation. Climate proxies assigned to breeds permit comparisons across regional gradients, although their relationship to individual lifetime exposure depends on the quality of provenance assignments. Population differentiation correlated with these proxies can motivate adaptive hypotheses. Establishing a mechanism additionally requires exposure, phenotypic, functional and replication evidence. Integrating several analytical approaches can help identify the assumptions responsible for a particular pattern (Gheyas et al., 2021; Zhao et al., 2025).

Graph pangenomes provide an opportunity to examine structural alleles that are difficult to represent against a single linear reference. Genotype recovery remains dependent on read coverage, graph path support and the reference panel available for phasing or imputation. Studies in cattle illustrate the use of sequence-derived and pangenome-derived imputed SVs in association and prediction, including designs that measure imputation sensitivity to scaffold density and allele frequency (Chen et al., 2021; Yang et al., 2026). The chicken graph panel provides a distinct callability distribution and ascertainment design. Here imputation decisions were assessed within the available cohort and observed-call truth.

Two additional features complicate inference. First, cohorts grouped by breed or regional origin can share climate values and residual genetic similarity. A sample of 1,505 birds assigned to 84 proxies contains replicated responses, and the exposures themselves are spatially correlated. Explicit principal components (PCs), latent factors and spatial covariance describe different aspects of this dependence. Second, the individuals with called genotypes can change substantially across loci. A complete-column filter discards loci with partial information and can preferentially retain particular variant or population patterns. Conversely, retaining every available observation requires attention to which genotype cells are observed.

We asked how many SVs remain eligible under locus-wise inference, which callability patterns are supported by raw FORMAT evidence, how group GLS and latent-factor-derived methods behave under realistic spatial and missingness scenarios, and which signals could be detected by this environmental design. An earlier chromosome 1 analysis illustrates association, candidate characterization and spatial prediction outputs. The resulting framework documents the evidence needed before any genome-wide findings can be interpreted.

# Materials and methods

## Population, climate and geographic design

The genotype quality review retained 1,523 chickens. The shared GEA panel retained 1,505 individuals after climate linkage and group eligibility review. Five lacked accepted environmental assignments and 13 belonged to groups below the eligibility threshold in the original inclusion procedure. Regional and breed provenance generated 84 climate proxies and 34 occupied 5° spatial blocks. Representative coordinates describe source provenance or geographical proxies. Their precision, data source and validation status are recorded in the environment manifest.

WorldClim climate variables comprised isothermality (BIO3), precipitation seasonality (BIO15), precipitation of the warmest quarter (BIO18), mean wind speed and mean solar radiation (Fick and Hijmans, 2017). Environmental descriptive analyses used groups as the units. Individual models joined corresponding group exposures by the frozen sample-to-group map. We used one complete environment exposure matrix for each prespecified five-variable design.

## Genotype panel and raw callability audit

The frozen source represented 79,200 VCF records. We retained the mapping from graph records and original REF/ALT sequences to 79,173 statistical ALT features. Multi-allelic calls contribute counts to each original ALT feature. Ambiguous ploidy is recorded at the locus and excluded from the working autosomal analyses. We preserved the original panel and selective imputation as distinct immutable versions. A private identity map controls the link from analytical identifiers to source VCF sample names.

Existing SV-only imputation masked known genotypes to measure exact and non-reference concordance and the fraction meeting the acceptance rule. Changes were restricted to unresolved genotype cells that met the empirically selected reliability gate. Existing calls were retained. We computed the fraction of truly unresolved calls filled from the difference between source and selective panels, using the original missing GT denominator.

We audited diploid, partial and other GT encodings in per-chromosome arrays derived from the full raw VCF. The source fields include allelic depths (AD), read depth (DP), genotype quality (GQ), log-scaled genotype likelihoods (GL), and a single GP value associated with the chosen genotype. We queried the first 100 records per chromosome on chromosomes 1, 5, 22, Z and W for FORMAT values among missing diploid calls. Marker- and individual-level summaries examined associations of callability with PC1–PC10, geography, climate and the proportions of called genotypes exceeding DP and GQ thresholds. These technical proxies are conditional on called genotypes. Independent sex, batch and read-evidence linkage for this frozen cohort was incomplete.

## Population structure and individual inference

The same genome-wide PCA provided five- and ten-component nested specifications. An independent 30,177-marker set supported latent factor estimation. The Gram solver excluded the target chromosome when recovering the nuisance factor space (Caye et al., 2019). The new screening simulation withheld all four target chromosomes from the same Gram matrix. Explicit PCs used global PCA and can still carry signal from target chromosomes.

For each ALT, dosage and design matrices were restricted to observed individuals using a shared sample-order contract. Sites with identical masks reused computations. Eligibility recorded actual called individuals and alleles, minor allele count (MAC), environmental group and block coverage, design rank and residual degrees of freedom. Individual-level models included observed climate, explicit PCs, geography and estimated latent factors. CR2 adjusted group scores for leverage and used a Satterthwaite reference distribution. A spatial score covariance used distance-weighted cross-products with working finite-sample degrees of freedom (Conley, 1999; Pustejovsky and Tipton, 2018, 2023). These tests use LFMM2-derived latent factors. The original LFMM2 with genomic control (GC) was retained as a comparator.

## Group GLS, multiplicity and multivariate analysis

For callable diploid loci, group frequency used the observed ALT count divided by the number of called allele copies. Groups with insufficient calls were excluded from that locus, and successful fits used their actual group-specific support. The working exponential covariance model combined an exponential spatial component at 750 km, a group-specific nugget, and a sampling component related to the number of calls. The working covariance also varied by MAF category. A new common-family screen compared exponential ranges of 250, 750 and 1,500 km, Matérn 3/2, a correlation matrix estimated from disjoint structure markers, and a fixed spatial–genetic combination. The new screen compared PC5 and PC10 with K of 8, 18, 20 and 22 and a group model using explicit PCs alone.

Each climatic variable defined its own Benjamini–Hochberg (BH) family. Incomplete and complete eligible ALT features shared that denominator. Simulated untestable responses retained the prescribed family denominator through a P value of one. We reported the probability of a false rejection anywhere among the five separate families as a separate, more stringent cross-environment diagnostic. The previous partial-rank analysis used locus-specific groups. Standard partial redundancy analysis (RDA) used a complete common multivariate response matrix, spatially restricted permutations, and a significant global test before interpreting individual axes or loadings.

## Simulation, IPW and missing-genotype scenarios

Existing independent calibrations included genome-scale families, fixed and randomized climates, LD-preserving empirical draws, transposed actual missing masks and genotype-dependent missingness. The present analysis used disjoint, marker-stratified screen and validation sets on chromosomes 1, 5, 10 and 22. The screen and validation included 48 and 144 independent repetitions. Half used actual standardized climate and half used generated spatially correlated climates with observed cross-variable correlations. Each environment had 334 ALT per analysis family. Groups retained the observed sample sizes and design. Simulated group responses contained empirical dependency across loci and a spatial–genetic covariance mixture at variable ranges. For fixed climate, full-null and sparse mixed settings were run for each simulation. Eight percent of loci received an effect on one of five climates, with both signs and magnitudes of 0.2, 0.4, 0.8 or 1.2 simulated residual standard deviations.

Starting from continuous simulated individual responses around group means, we sampled a mask from MCAR, MAR or MNAR mechanisms. The MAR probability depended on recorded climate, PC1 and a callability-derived individual quality proxy. The MNAR probability additionally depended on the individual outcome deviation within group and its interaction with climate. Inverse probability weighting (IPW) used out-of-block predictions from pooled ridge logistic models. We clipped estimated probabilities below 0.05. Group responses were formed as the weighted sum of observed responses divided by the sum of their weights. A GLS comparator used the unweighted group mean and an oracle used the true mechanism probabilities. The GLS uncertainty calculation treats these weighted group means as inputs and does not propagate full propensity-estimation uncertainty. We tracked empirical type I error, FDR, power, coverage, signed effect bias, Brier loss, weights and effective sample size. Monte Carlo errors were computed by independent replicate, with LD and dependence across climate outcomes retained within each replicate.

As a separate observed-data sensitivity analysis, 815 presampled incomplete ALT were compared under weighted and unweighted GLS using the same environmental groups, nuisance designs and spatial covariance. We fit pooled propensity slopes and locus intercepts outside spatial folds, used DP and GQ proxies from other autosomes, and bounded predicted call probabilities below at 0.10.

For observed incomplete ALT features, a pattern-mixture diagnostic used a smoothed within-group reference ALT probability. We imposed shifts on the log odds for unobserved alleles, scaling the shift by standardized climate and clipping the climate multiplier to ±2. Odds ratios per SD ranged from one-third to three. The selected frozen GT remained unchanged. We compared fitted effects, conditional intervals, sign changes and nominal significance crossings to the zero-shift scenario. These choices define a sensitivity grid. They do not estimate the missing allele distribution or provide confidence intervals integrating uncertainty in the shift. Existing effect bounds provide a complementary partial-identification calculation.

## SNP scaffold and historical analyses

An indexed SNP scaffold contained 403 genotyped individuals, with 271 matched one-to-one to the SV panel. SNP quality screening used call rate and frequency and retained 4,000 SNPs in the Chr1 1–10 Mb validation interval. The matched trial masked original observed target GT at 140 ALT loci in five individual folds. The identical training and assessment partitions compared local dosage-neighbor predictors using SV, SNP, or joint SNP+SV information. The target and SVs at the same coordinate were excluded from predictors. Truth comprised the original diploid calls. We reported threshold-dependent coverage, genotype and non-reference concordance, dosage r², precision, recall, F1 and frequency bias. This experiment did not use phased haplotype predictors, and local observed-genotype performance is specific to the matched cohort and region.

The historical Chr1 pilot contained 1,452 variant records and 1,451 ALT columns. Its associations and candidate evidence demonstrate the workflow interfaces. The archived spatial prediction comparison used training means, geography, PCs, SVs and combinations. Outer folds left out one occupied block, and inner grouped folds selected hyperparameters. Feature eligibility, scaling, missing-value handling and PCA occurred within the relevant training fold. Results describe the archive's jointly genotyped cohort. Predictions and candidate tiers remain to be recomputed under the eventual production design.

# Results

## Observed cohort and marker retention

The 1,505 chickens represented 84 environmental groups and 34 blocks, with climate groups spanning heterogeneous environmental gradients (Figs. 1–2). The original panel contained 3,802,450 missing diploid GT across 119,196,000 sample–record cells. The audited raw GT contained no partially called or explicitly haploid genotypes. Imputation filled 54,344 unique GT, equivalent to 1.43% of the originally unresolved cells. In artificial masking, 14.86% of eligible masked observations met the acceptance rule, with 96.90% exact and 93.29% non-reference concordance among accepted predictions (Supplementary Fig. S1).

The legacy complete-and-variable subset comprised 50,472 ALT. The excluded 28,701 comprised 27,955 incomplete variable, 57 incomplete invariant and 689 complete invariant ALT. Of the excluded alleles, eight belonged to multiallelic records. No exclusions were attributed to a nonliteral ALT or explicit haploid coding in this table. Callability, genetic variation and ploidy qualification contributed separate eligibility outcomes. The locus-wise individual fit was computable for 66,082 ALT, and group GLS for 65,486. The group count included 21,566 formerly excluded incomplete ALT. Of the old 50,472, 43,920 entered the new group family, and 6,552 were deferred by the revised low-MAC and sex-chromosome rules (Supplementary Fig. S2).

## Callability and sensitivity to unobserved alleles

The individual raw missing-cell fraction correlated −0.952 with PC1. Its associations with individual climate assignments were weaker and included BIO3 at −0.178. The sign reflects the arbitrary PC orientation. These associations document nonuniform callability across the panel. The targeted 500-record raw FORMAT sample contained 59,926 missing diploid GT. GL was absent for all of these GT; GP was recorded as a caller-specific scalar. A genotype posterior for the unresolved cells therefore could not be reconstructed from a complete likelihood vector in this sample. W had 2,102 ALT and Z had 7,900. Diploid heterozygous encoding in W highlights the requirement for linked sex, pseudoautosomal and mapping information before using these dosages.

At more than 25% missingness, IPW reduced the median effective sample size to 87.37% of the original called count and changed 6.30% of ALT–environment effect directions relative to unweighted GLS. This weighting contrast is conditional on the observed masks and estimated call model.

In the pattern-mixture diagnostic with ALT odds multiplied by two per climate SD, 1.50%, 12.65%, 33.33% and 45.41% of fitted ALT–environment pairs changed sign in the successive missingness strata of up to 2.5%, 2.5–10%, 10–25% and over 25%. These results quantify the change under a specified shift. The actual direction and magnitude of genotype-dependent missingness remain unobserved.

## Statistical calibration, power and parameter choice

In the earlier 50,472-ALT experiment, group spatial GLS attained 3.97% mean mixed FDR with spatially simulated climate. A separate fixed-climate experiment produced 3.80% mixed FDR and 3.56% BH power. Earlier locus-wise simulations using borrowed observed masks gave 3.52% mixed FDR. A separate genotype-dependent scenario yielded 12.38%. The previous legacy GC comparator had serious false rejection in full-family tests (Supplementary Fig. S3).

In the 72 independent fixed-climate repetitions of the new 334-ALT validation, mixed FDR under MAR was 1.90% for unweighted GLS and 1.39% for cross-fitted IPW (Monte Carlo SE 0.48 percentage points for IPW). Under the selected MNAR model, FDR rose to 20.69% and 21.30%, and IPW coverage fell to 88.97%. Oracle weighting with the simulated true probabilities reduced FDR to 1.60% and increased coverage to 96.44%. Any false rejection across the five separately BH-adjusted families occurred in all 72 full-null MNAR simulations with estimated IPW (95% Wilson interval 94.9–100%). The scenario represents a genotype-dependent stress mechanism. It does not estimate the prevalence of that mechanism in the cohort (Supplementary Fig. S4).

Under complete fixed-climate simulated responses, baseline 750-km exponential GLS at PC5/K20 attained 4.02% mixed FDR and 95.65% coverage, versus 2.98% and 95.94% for Matérn 3/2. At 0.8 SD, powers were 57.18% and 52.08%, respectively. Baseline 0.2 and 0.4 SD effects had 0.99% and 5.75% power. The GLS using only PC5 and geography had 3.04% mixed FDR and 62.27% power at 0.8 SD in this family. PC10/K20 yielded 3.25% and 50.46%. The genetic-only covariance fit had 19.84% mixed FDR. These results narrow the next set of plausible covariance and structure specifications. The smaller family and continuous-response assumptions prevent final PC/K selection. PC5 and K20 remain diagnostic settings and PC10 remains a sensitivity specification.

## Historical pilot and supplementary SNP experiment

Historical association, candidate and prediction plots use the original Chr1 1–10 Mb pilot (Figs. 3–5). Global partial RDA permutation P values were 0.160, 0.085 and 0.105 for PC3, PC5 and PC10, respectively. These global tests left the loadings exploratory. In the spatial prediction comparison, geography and SVs together reduced BIO3 MAE from 5.57 with geography alone to 4.44 (20.2% improvement; spatial-block bootstrap interval 5.1–33.0%). Several other climate variables did not improve with SVs. This result verifies the prediction interface and describes the archived pilot.

In the local SNP trial, the SV neighbor model achieved 71.92% exact concordance and 0.472 dosage r² across 37,599 masked observed GT. Joint SNP+SV achieved 73.72% and 0.512, respectively. At a score threshold of 0.90, SV and joint predictors accepted 28.59% and 29.74%, with exact concordance among accepted cells of 91.84% and 92.86%. The accepted cells differ by predictor, and the joint benefit in this matched subset requires replication before any genotypes are updated.

## Genome-wide associations and follow-up

[PRODUCTION_RESULT_PENDING]

After independent acceptance and a separately authorized scan, report the per-environment eligible family sizes, sensitivity-adjusted effect sizes with intervals, and the full list of candidates whose evidence tiers and multiplicity decisions satisfy the frozen rules. Preserve [FINAL_CANDIDATE_COUNT] and [FIG3_FORMAL_MANHATTAN_PENDING] until those inputs exist. Characterization of candidates, intervals for allele frequencies, phenotype and functional support, locus-specific diagnostics and out-of-fold genomic prediction await the corresponding production output.

# Discussion

Locus-wise analysis increases the amount of informative SV data considered while respecting the uncertainty of incomplete genotypes. The difference between 50,472 and 65,486 group-model ALT reflects both newly computable incomplete columns and explicit deferral of poorly supported or unresolved old columns. The selective imputation recovered a small fraction of the missing cells at high measured concordance among accepted predictions. This accuracy–coverage balance is relevant for preserving rare and divergent alleles. Artificial masking conditions on the availability of known truth. Its performance cannot establish accuracy for systematically unresolved genotypes.

The pronounced association between callability and population structure can have biological and technical explanations. Local diversity, ancestry-related representation in the graph, read depth and unrecorded batch effects can all correlate with PC1. Phase, individual sex and GRCg7b coordinate confirmation would improve interpretation at sex chromosomes. Sensitivity to the assumed missing ALT probability is larger in more incomplete strata. Independent read-supported genotyping and an expanded, matched SNP panel would help constrain credible sensitivity ranges. Covariate-adjusted MAR models describe one tractable setting; observed fit alone does not identify an MNAR model (Molenberghs et al., 2008).

Population structure and spatial exposure are correlated, so both excessive and insufficient adjustment can impair inference. The group comparisons show a power cost to including extra latent factors in some scenarios. The same reduction in factors could leave residual confounding under other designs. While a Matérn working covariance performed competitively in the new screen, local sample size, MAF, spatial range and the number of tests constrain generalizability. The lack of power for modest effects under fixed climate was most pronounced in previous complete-family experiments. The useful unit of environmental replication is the environment group. A pooled sample-count increase alone cannot create new climate contrasts.

The distinction between statistical calibration and a biological interpretation matters for the integrated figure framework. Climate-associated variants can reflect history, agriculture or linked alleles. Group ancestry, representative locations and sampling time may be imperfect exposure proxies. Independent replication and functionally appropriate evidence are needed for adaptive claims. Spatial predictions quantify held-out error within this design and require an independently characterized external cohort for claims about external transfer. The final candidate section should link each reported interval to reference version, called allele counts, quality evidence, missingness sensitivity, study design and a separately justified functional hypothesis.

# Conclusions

The workflow retains partial but usable genotype information and makes denominators, structure adjustment and model eligibility auditable. Inverse probability weighting produced a limited improvement under the tested MAR design and did not withstand the tested MNAR mechanism. The current evidence supports deployment checks and further validation with group spatial GLS, PC5 and PC10 sensitivity analysis. Final choice of a latent dimension and authorization of formal GEA remain separate milestones.

# Data, software and declarations

Code, aggregate validation tables, scripts, and figure sources are maintained in SV-GEA-workflow. The original and selective panels have distinct manifests. Private identity linkage and read-level files are managed under source-specific permissions. [ACCESSIONS_AND_APPROVALS], [FUNDING], [AUTHOR_CONTRIBUTIONS] and [COMPETING_INTERESTS] should be completed before external submission.

# References

Benjamini Y and Hochberg Y (1995). Controlling the false discovery rate. *Journal of the Royal Statistical Society B* 57, 289–300. [DOI](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x).

Caye K, Jumentier B, Lepeule J and François O (2019). LFMM 2. Fast and accurate inference of gene–environment associations in genome-wide studies. *Molecular Biology and Evolution* 36, 852–860. [DOI](https://doi.org/10.1093/molbev/msz008).

Chen L et al. (2021). Investigating the effect of imputed structural variants from whole-genome sequence on genome-wide association and genomic prediction in dairy cattle. *Animals* 11, 541. [DOI](https://doi.org/10.3390/ani11020541).

Conley TG (1999). GMM estimation with cross sectional dependence. *Journal of Econometrics* 92, 1–45. [DOI](https://doi.org/10.1016/S0304-4076(98)00084-0).

Fick SE and Hijmans RJ (2017). WorldClim 2. New 1-km spatial resolution climate surfaces for global land areas. *International Journal of Climatology* 37, 4302–4315. [DOI](https://doi.org/10.1002/joc.5086).

Frichot E and François O (2015). LEA. An R package for landscape and ecological association studies. *Methods in Ecology and Evolution* 6, 925–929. [DOI](https://doi.org/10.1111/2041-210X.12382).

Gheyas AA et al. (2021). Integrated environmental and genomic analysis reveals the drivers of local adaptation in African indigenous chickens. *Molecular Biology and Evolution* 38, 4268–4285. [DOI](https://doi.org/10.1093/molbev/msab156).

Molenberghs G, Beunckens C, Sotto C and Kenward MG (2008). Every missingness not at random model has a missingness at random counterpart with equal fit. *Journal of the Royal Statistical Society B* 70, 371–388. [DOI](https://doi.org/10.1111/j.1467-9868.2007.00640.x).

Pustejovsky JE and Tipton E (2018). Small-sample methods for cluster-robust variance estimation and hypothesis testing in fixed effects models. *Journal of Business & Economic Statistics* 36, 672–683. [DOI](https://doi.org/10.1080/07350015.2016.1247004). See also the [corrigendum](https://doi.org/10.1080/07350015.2023.2174123).

Roberts DR et al. (2017). Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography* 40, 913–929. [DOI](https://doi.org/10.1111/ecog.02881).

Yang L et al. (2026). Pangenome-based structural variant imputation enables large-scale genotype–phenotype studies in dairy cattle. *Nature Communications* 17, 8281. [DOI](https://doi.org/10.1038/s41467-026-75219-x).

Zhao X et al. (2025). Genome–environment association analysis reveals climate-driven adaptation of chickens. *Genetics Selection Evolution* 57, 43. [DOI](https://doi.org/10.1186/s12711-025-00989-9).

# Figure legends

![**Figure 1A. Representative population geography.** Regional climate proxies for the frozen cohort of 1,505 chickens. The coordinates represent group-level provenance assignments.](cohort.jpg){width=85%}

![**Figure 1D–E. Genome-wide structure.** Principal component representation and explained variance for the selective SV panel. The two explicit-PC specifications use the same PCA.](pca.jpg){width=85%}

![**Figure 2. Climate design.** PCA of five climate variables using the 84 environmental groups as the units. Climate values are regional proxies assigned to the 1,505 chickens.](climate.jpg){width=85%}

![**Figure 3. Historical Chr1 association interface.** BIO18 Manhattan panel from the observed 1–10 Mb Chr1 pilot. The eventual production panel is [FIG3_FORMAL_MANHATTAN_PENDING].](manhattan.jpg){width=90%}

![**Figure 4. Historical candidate characterization.** Called alleles and local LD around the archived Chr1 focal SV. Coordinate system GRCg7b. Genome-wide follow-up [FIG4_FORMAL_EVIDENCE_PENDING].](candidate.jpg){width=86%}

![**Figure 5. Historical spatial prediction validation.** Paired contrasts in equal-group held-out errors under the 34-block design. Intervals use whole-block resampling. The prospective result is [FIG5_PRODUCTION_PREDICTION_PENDING].](prediction.jpg){width=86%}

# Supplementary information

![**Supplementary Figure S1. Selective SV self-imputation.** Masking-based acceptance and agreement across confidence criteria. Accuracy is conditional on the set assessed at each threshold.](imputation.jpg){width=86%}

![**Supplementary Figure S2. Locus inference.** Eligibility, callability and the earlier missingness-aware comparison on the 79,173-ALT master catalog.](eligibility.jpg){width=86%}

![**Supplementary Figure S3. Historical spatial model validation.** Complete-family calibration under multiple group-space covariance and fixed-climate designs, with formal GEA pending.](spatial.jpg){width=86%}

![**Supplementary Figure S4. New observed and simulated diagnostics.** Raw GT missingness, 72 fixed-climate validation repetitions, BH power for 334 simulated ALT per environment, and matched Chr1 SNP dosages assessed against 37,599 held-out observed GT. Error bars denote ±1.96 Monte Carlo standard errors.](validation.jpg){width=95%}

See `figure_manifest.tsv` for image provenance and `production_update_manifest.tsv` for replacement stages.
