# 数据来源和校验

输入 BCF 为冻结队列的 `final_panel/genotypes.gt.bcf`，仓库 [final_panel](../../final_panel/) 补充了面板说明和历史归档方式。源基因型必须与 [inputs_and_local_outputs.json](inputs_and_local_outputs.json) 一致，含 1,505 只鸡且头部注明 observed GT。未使用选择性填充输入。

扩展环境输入为 [35 变量面板](../../docs/multi_environment/data/environment/)，需要其中 `groups.tsv` 与 `variables.tsv`。群体分类为本地现行 Fig. 1 分类输出 `figures/fig1/output/gea/data/individual_classification.tsv`。只读取宽泛的已审核群体分类，用于诊断。分类、环境、个体顺序和基因型的追溯 SHA-256 已保存；原输入文件本身没有打包。

在非 Master 研发工作站，通过系统授权读取项目目录 `private/` 下逐个体分割、亲缘筛查、观察矩阵、变异元信息、预测概率及环境 OOF 原文件。联系项目数据维护者索取访问权限；公开仓库中的哈希可用于核验传输。见 [local_artifact_index.tsv](local_artifact_index.tsv)。
