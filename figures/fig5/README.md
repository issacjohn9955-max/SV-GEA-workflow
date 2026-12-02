# Fig. 5 · Spatial prediction and generalization

[中英文主图入口](../../figures_current/fig5/) · [等权 OOF 预测](data/predictions.tsv) · [模型指标](data/metrics.tsv) · [配对差值](data/paired_metrics.tsv)

Fig. 5 uses the observed Chr1:1–10 Mb pilot. Responses are five climate variables measured at 84 representative environment groups. Predictors are geography and ALT frequencies from the frozen 1,505 chickens. Geography uses sine/cosine longitude and latitude. All 1,451 pilot ALT columns are considered for training callability and variance filtering.

## Reproduction

```bash
SV_PYTHON=python3 bash figures/fig5/scripts/run_background.sh runs/fig5-v2
bash figures/fig5/scripts/status.sh runs/fig5-v2
OPENBLAS_NUM_THREADS=1 python3 tests/verify_scientific_figures_v2.py --data runs/fig5-v2
python3 figures/render_main.py --figures 5 --out runs/figure-preview --fig5-data runs/fig5-v2
```

For an immediate render, omit `--fig5-data` to use the verified archive. Each gzip fold checkpoint contains the ordered group and ALT indices referenced by [inputs.json](data/inputs.json), retained features, outer and inner training/assessment memberships, PC scores/eigenvalues, candidate inner predictions, and selected outer parameters and predictions. The bootstrap seed and holdout configurations are frozen in [config.json](config.json). Deterministic ridge and PCA fits use no random draws. The archived forest uses the pilot seed 20261201.

## Method and interpretation

| Panel | Data and scope |
|---|---|
| A | Leave one occupied 5° spatial block out across 34 outer folds. Four group-partitioned inner folds tune options using summed absolute validation errors separately for each response. Each fold recomputes callability, feature selection by training variance, training mean imputation, scaling, PCA and kernel construction. Only train data enter refits. |
| B | Training mean, geography, SV, geography+SV, PCA, geography+PCA, geography+PCA+SV. Ridge alpha uses the original four-value grid. PCs use 3/5/10 training dimensions, with the PCA kernel normalized to unit mean training diagonal and joint kernels equally weighted. Fig. 1 scores and Fig. 3 candidate q values are excluded from development inputs. The four archived ridge baselines were reproduced at 1e-8 relative tolerance. Three published forest inputs use the same outer blocks and response table with the archive’s cap of 200 training-selected SV columns and shared multi-target tuning. [Archived forest configurations and predictions](data/archive/forest_predictions.tsv) · [recomputed matched metrics](derived/forest_metrics.tsv). |
| C | Actual held-out predictions for geography+SV, the plotted joint predictor preset for illustration. Predictions and metrics for each model and climate are in the tables. |
| D | Four paired contrasts. ΔMAE = MAE(reference) − MAE(first), ΔRMSE defined analogously, relative improvement = 100 × ΔMAE / MAE(reference). Block bootstrap resamples 34 whole blocks, combines group-level losses and renormalizes by groups per draw. Intervals describe variability of fixed OOF losses over observed blocks. They do not incorporate complete retraining variation or imply independent validation cohorts. |
| E | Observed minus predicted residuals with zero-centered scales. Block heatmap MAE uses the climate sample’s pooled observed population SD for descriptive cross-climate display. Spatial sensitivity includes 250 km haversine buffers (inner and outer), 10° blocks, predefined longitude bands, and strict-majority population categories. Shared canonical blocks are removed from training if a sensitivity split divides one. Folds must have sufficient training groups, blocks, covariate support and variable targets. Coverage differs for the incomplete designs, with exclusion reasons in [folds.tsv](data/folds.tsv). |
| F | ALT eligibility across training folds. The 1,370 columns retained in all 34 folds reflect training callability and variance; eligibility is independent of the climate response. Many outer folds have too few groups for within-block permutation. The release provides eligibility and candidate LD diagnostics. Reliable feature-level predictive contribution remains unestimated. |
| G | [Structured evidence table](derived/integrative_evidence.tsv) uses the exact GRCg7b ALT and environment, registry p/q and gate status, LD pair support, frequency, functional evidence and eligibility. Feature contribution is explicitly unresolved, so G is delivered as a table. |

MAE and RMSE use the original units and equal weights per group. Pooled R² uses the pooled held-out observed mean as the SST reference. Skill uses the OOF training-mean model’s SSE on the same assessment groups. Negative values are retained. In the canonical design geography+SV reduced BIO3 MAE from 5.57 to 4.44, a 20.2% reduction (95% spatial-block bootstrap interval 5.1% to 33.0%). Its MAE was higher for BIO15, BIO18 and WIND, and slightly lower for SRAD with negative pooled R². Results concern climate proxies in the observed pilot and dependence among the available populations.

**中文图注。** A，84 个气候代理点与 34 个空间留出区块的嵌套设计。B，七种基准和扩展模型的等权留出预测能力及历史随机森林对照。C，地理+SV 联合模型的实测与 OOF 预测值。D，按相同环境组配对的 MAE 改善，区块重采样估计不确定性。E，空间残差、区块分母和不同留出方案的覆盖。F，ALT 特征在外层训练折中满足保留规则的频率。G，关联、频率、LD、功能及特征预选状态的结构化候选证据。

**English caption.** A, Nested assessment with 84 climate proxies and 34 spatial holdouts. B, Group-weighted assessment of seven models and the archived random-forest benchmarks. C, Observed climate and OOF predictions from geography+SV ridge. D, Paired held-out MAE improvements with whole-block uncertainty intervals. E, Spatial residuals, block counts and alternative assessment coverage. F, ALT eligibility across outer training folds. G, Structured candidate evidence linking association statistics, frequency, LD, annotation and training feature eligibility.
