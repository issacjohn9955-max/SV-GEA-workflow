"""Strict out-of-block transfer with frozen, separately trained encoders."""
import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from src.common import PRIVATE, REPORTS, RESULTS, load_panel, log
from src.training.train import split_indices

VARIABLES = ["bio1","bio3","bio15","bio18"]
METHODS = ["Mean","Geography","PCA","Random","Pretrained","Geo+Pretrained"]


def geography(coordinates):
    lon, lat = np.deg2rad(coordinates).T
    a,b,c = np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)
    return np.column_stack((a,b,c,a*b,a*c,b*c,a*a,b*b,c*c))


def evaluate():
    metadata = load_panel()
    groups = pd.read_csv(PRIVATE/"environment.tsv",sep="\t").set_index("group")
    membership = metadata["group"]
    outputs, audit = [], []
    for fold in range(3):
        mode = f"fold{fold}"
        train, valid, test = split_indices(metadata,mode)
        fit = np.sort(np.r_[train,valid])
        x = np.load(PRIVATE/f"{mode}_features.npz")
        fit_groups = np.unique(membership[fit])
        test_groups = np.unique(membership[test])
        assert np.intersect1d(fit_groups,test_groups).size==0
        assert set(metadata["block"][fit]).isdisjoint(metadata["block"][test])
        assert set(metadata["component"][fit]).isdisjoint(metadata["component"][test])
        ys = groups.loc[fit_groups,VARIABLES].to_numpy()
        yt = groups.loc[test_groups,VARIABLES].to_numpy()
        def aggregate(array, indices, ids):
            return np.stack([array[indices[membership[indices]==group]].mean(0) for group in ids])
        g = geography(groups[["lon","lat"]].to_numpy())
        a,b = g[groups.index.get_indexer(fit_groups)],g[groups.index.get_indexer(test_groups)]
        features = [(None,None),(a,b)]
        for name in ("gt_pca","random","pretrained"):
            features.append((aggregate(x[name],fit,fit_groups),aggregate(x[name],test,test_groups)))
        features.append((np.column_stack((a,features[-1][0])), np.column_stack((b,features[-1][1]))))
        for name,(xf,xt) in zip(METHODS,features,strict=True):
            pred = (np.broadcast_to(ys.mean(0),yt.shape) if xf is None else
                    make_pipeline(StandardScaler(), Ridge(alpha=10.)).fit(xf,ys).predict(xt))
            for j,variable in enumerate(VARIABLES):
                outputs.extend(dict(fold=fold,group=group,variable=variable,model=name,
                                    observed=y,predicted=p,residual=y-p)
                               for group,y,p in zip(test_groups,yt[:,j],pred[:,j],strict=True))
        audit.append(dict(fold=fold,encoder_train_birds=len(train),encoder_valid_birds=len(valid),
                          regression_fit_groups=len(fit_groups),test_groups=len(test_groups),
                          test_birds=len(test),test_blocks=len(set(metadata["block"][test])),
                          excluded_close_relatives=len(membership)-len(fit)-len(test)))
    table = pd.DataFrame(outputs)
    expected = len(groups)*len(VARIABLES)*len(METHODS)
    assert len(table)==expected and not table.duplicated(["group","variable","model"]).any()
    table.to_csv(PRIVATE/"environment_oof.tsv",sep="\t",index=False)
    summaries,bins,folds = [],[],[]
    for (name,var),t in table.groupby(["model","variable"],sort=False):
        y,p,e = t.observed.to_numpy(),t.predicted.to_numpy(),t.residual.to_numpy()
        summaries.append(dict(model=name,variable=var,n=len(t),mae=np.mean(abs(e)),rmse=np.sqrt(np.mean(e**2)),
                              r2=1-(e**2).sum()/((y-y.mean())**2).sum()))
        for fold,group in t.groupby("fold"):
            folds.append(dict(model=name,variable=var,fold=fold,n=len(group),mean_residual=group.residual.mean(),
                              mae=group.residual.abs().mean(),rmse=np.sqrt((group.residual**2).mean())))
        rank = pd.qcut(y,8,labels=False,duplicates="drop")
        for q in np.unique(rank):
            cell = rank==q
            bins.append(dict(model=name,variable=var,bin=q,n=int(cell.sum()),observed_mean=y[cell].mean(),
                             predicted_mean=p[cell].mean(),residual_mean=e[cell].mean(),
                             predicted_sd=p[cell].std(ddof=1)))
    summary = pd.DataFrame(summaries)
    geo = summary[summary.model=="Geography"].set_index("variable")
    average = summary[summary.model=="Mean"].set_index("variable")
    summary["delta_rmse_vs_geography"] = summary.rmse - summary.variable.map(geo.rmse)
    summary["delta_rmse_vs_mean"] = summary.rmse - summary.variable.map(average.rmse)
    summary.to_csv(RESULTS/"environment_oof_metrics.tsv",sep="\t",index=False)
    pd.DataFrame(audit).to_csv(RESULTS/"environment_fold_audit.tsv",sep="\t",index=False)
    pd.DataFrame(bins).to_csv(RESULTS/"environment_oof_binned.tsv",sep="\t",index=False)
    pd.DataFrame(folds).to_csv(RESULTS/"environment_fold_metrics.tsv",sep="\t",index=False)
    text = "\n".join(f"| {r.variable} | {r.model} | {r.mae:.3f} | {r.rmse:.3f} | {r.r2:.3f} | {r.delta_rmse_vs_geography:+.3f} |"
                     for r in summary.itertuples())
    (REPORTS/"06_environment_prediction.md").write_text(f"""# 06　环境预测迁移学习

84 个环境组各提供一个环境向量及一个组均值遗传向量。先按 34 个空间区块构建三折，每折单独预训练。测试折的所有鸡与通过筛查关联的亲缘分量均从预训练、训练折频率、PCA、标准化和回归拟合排除。部分跨折中等亲缘仍可能未被规则捕获。不同折的潜空间可旋转，回归头逐折重拟合。预测各折的 held-out 组并合并为 OOF，每组只出现一次。

均值基线使用训练组均值。地理模型用球面 xyz 坐标及二阶项，基因型 PCA 用 10 个坐标。冻结编码器的个体向量按环境组平均，48 维表征及组合地理特征输入标准化后的固定 α=10 岭回归。岭目标是训练平方误差加 α 乘权重平方和。地理项用于约束气候平滑趋势，为遗传向量是否有独立预测价值提供对照。使用原环境变量单位，BIO1 为 °C，BIO3 为比值的百分数尺度，BIO15 为降水变异系数尺度，BIO18 为 mm。

| 环境 | 模型 | MAE | RMSE | OOF R² | ΔRMSE 对地理 |
|---|---|---:|---:|---:|---:|
{text}

RMSE 对大残差相对敏感，R² 以全体 OOF 观测平均值为分母，负值表示低于该常数参照。负的 ΔRMSE 表示误差小于地理模型。此为小样本迁移探索，固定正则化、3 折分组和地理简化限制外推，每个变量应单独解释。未用显著性检验给增量价值背书。逐组 OOF、残差和身份标签在服务端 `private/environment_oof.tsv`，公开结果提供合并、逐折和匿名分箱统计。
""",encoding="utf-8")
    log(f"Strict spatial OOF complete for {len(groups)} groups and {len(VARIABLES)} outcomes")


if __name__=="__main__":
    evaluate()
