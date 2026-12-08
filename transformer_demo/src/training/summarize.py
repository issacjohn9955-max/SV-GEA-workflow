import pandas as pd

from src.common import CFG, LOGS, MECHANISMS, REPORTS


def main():
    rows = []
    for file in sorted(LOGS.glob("*_T*.tsv")) + sorted(LOGS.glob("*_B2.tsv")):
        data = pd.read_csv(file, sep="\t")
        best = data.loc[data.val_loss.idxmin()]
        rows.append(f"| {file.stem} | {len(data)} | {int(best.epoch)} | {best.train_loss:.4f} | {best.val_loss:.4f} | {best.val_accuracy:.3f} | {best.val_nrc:.3f} | {data.wall_seconds.sum():.1f} | {data.peak_rss_mib.max():.0f} |")
    (REPORTS / "03_self_supervised_training.md").write_text(f"""# 03　从原始 GT 自监督训练

## 监督信号来自哪里

序列中原始已成功判读的 0、1、2 才能被人为遮蔽。输入变为 MASK，同时把原值存入独立的真值张量。NA 表示原始缺失，PAD 仅补齐窗口。二者都跳过交叉熵。训练在五种情景中按窗均匀抽样，情景为 {', '.join(MECHANISMS)}。区块遮蔽以随机中心挑附近可判读位点，原有 NA 会留下空洞。结构化情景优先选择训练鸡同窗的真实 NA 位置与训练位点的高缺失位置。它提供一种可控压力测试，无法证明真实缺失机制。

## 一次训练迭代

一次批次采样 {CFG['batch']} 个鸡×窗口对，每对最多 {CFG['context']} 个位置。前向传播将 Tokens 和协变量变成三类 logits，Softmax 变成概率。交叉熵为所有实际 MASK 上的 −log pᵧ 平均值。若原值 1，预测它的概率是 0.7，这格的损失约 0.357。反向传播用链式法则求各参数导数。概率高估或低估会经由梯度改变分类头和编码器权重。
梯度下降的直觉是沿损失变化下降方向小步更新。AdamW 使用梯度的一阶动量和二阶尺度调整各参数的步幅，另施加解耦权重衰减。学习率在暖启动阶段上升，此后余弦下降。每步先记录裁剪前梯度范数，再将范数上限设为 1。训练时 Dropout 使部分激活随机失效，推断时关闭。

## 数据尺度、早停与恢复

本任务每个 epoch 指固定数量的随机窗口更新（主实验 {CFG['steps']}，空间折 {CFG['spatial_steps']}），属于有放回采样。多个 epoch 重看同一只鸡可以学习更多遮蔽情况。验证子集和验证遮蔽固定。保存验证交叉熵最低的模型，并在连续 {CFG['patience']} 轮无改善后早停。训练最后状态保存模型、AdamW、NumPy 及 PyTorch 的随机状态和历史，按 epoch 恢复。测试集不参与训练、checkpoint 或阈值选择。

| 运行 | 轮次 | 选中轮 | 该轮训练损失 | 验证损失 | 验证一致率 | 验证 NRC | 墙钟秒 | 峰值 RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{chr(10).join(rows)}

完整逐轮学习率、梯度范数、遮蔽分母和 CPU 占用见 `logs/`。双向 Encoder 能利用缺口两侧的连锁规律，窗口之外的依赖无法进入当前预测。
""", encoding="utf-8")


if __name__ == "__main__":
    main()
