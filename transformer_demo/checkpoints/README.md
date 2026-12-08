# 模型权重和恢复

[main_T1_best.pt](main_T1_best.pt) 是主个体划分以验证交叉熵选择的 T1。其余 `*_best.pt` 为 CNN、无 bp 编码和独立空间折的权重。文件均小于 GitHub 单文件限制，可直接下载，包内包括配置、训练折数据哈希和最佳轮次。用 `torch.load(path, weights_only=True, map_location="cpu")` 加载，再将 `state` 传给 `Encoder(config, model)`。生成概率还需要 `Sequences` 从匹配训练折重建位点三类频率。详细大小和 SHA-256 见 [checkpoint_index.tsv](checkpoint_index.tsv)。

每轮 `*_last.pt` 保存恢复所需 AdamW 状态、历史和随机数状态，已留在研发服务器。跨主机恢复先核对面板和配置的 SHA-256。随机初始化对照按配置种子生成。
