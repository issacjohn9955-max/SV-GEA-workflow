# 最终1505只：1号染色体前10 Mb试跑结果

12个统计阶段和17张图全部完成，独立验收通过。冻结最终面板未改变。

| 范围 | 个体 | 环境组 | 图记录 | ALT列 | PCA列 | LFMM2列 | RDA列 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 最终试跑 | 1505 | 84 | 1452 | 1451 | 1441 | 848 | 1301 |
| 历史试跑 | 1484 | 81 | 1452 | 1451 | 1441 | 854 | 1313 |

PC3/5/10、LEA LFMM2 K=5、199次固定区块内置换、随机种子20261201及嵌套空间机器学习设置均与历史公开试跑一致。新队列保留全部旧1484只，新增21只；旧队列2154768个窗口GT字段和环境值一致。

## 环境数据的准确性与对应关系

1505个真实ID、替代P编号及基因型样本列唯一；按ID连接、环境组和值逐项核对通过，无未匹配或重复个体。84个代表点的WorldClim五变量提取已全部独立核验。

这些环境记录是84个区域代理点的1970–2000常年气候，不能称为1505个精确采样GPS环境。1411只沿用既有品种/地区代表点，73只使用此前用户确认的区域代理，21只为本轮新增已授权代理。21只分别为Chiang Mai7、Sri Lanka Uva4、Belgium KV相关局部区域10。Uva为用户指定；比利时历史具体采样农场未确认。数值和对应关系已验证；原始地理证据的精度不因栅格校验而提高。

## 模型诊断

RDA整体置换P：PC3=0.160、PC5=0.085、PC10=0.105，整体门控均未通过，因此没有通过门控的RDA载荷候选。LFMM2各条件检验的GC lambda约1.62–2.99，显式气候/地理/PC设计满秩，最大VIF约5.21–6.80；这些诊断需随候选解释。窗口试跑用于验证流程和敏感性，不代表全基因组正式结论。

## 文件

- [17张图的PDF图册](figures/gallery.pdf)
- [全部模型结果](results/)
- [LFMM汇总](results/summary/lfmm_comparison.tsv)、[RDA汇总](results/summary/rda_comparison.tsv)
- [独立验收记录](validation/PILOT_ACCEPTANCE.json)
- [个体与环境对应核对](validation/INDIVIDUAL_ENVIRONMENT_CORRESPONDENCE.json)
- [逐只环境代理精度与证据](environment_provenance.tsv)

```bash
bash start.sh final_panel_pilot/run.json runs/final1505_chr1_10mb
python3 tests/verify_pilot.py runs/final1505_chr1_10mb --pilot final_panel_pilot
```

历史`pilot/`保留用于比较；本目录才是最终1505只对应的10 Mb试跑。固定最终面板仍为`final_panel/`中的全基因组输入。
