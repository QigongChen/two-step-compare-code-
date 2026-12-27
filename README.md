# Two-step diagnosis on star graphs

## 新版实验一和三

运行 `python -m pip install -r requirements.txt` 安装依赖。用 `python main.py study` 预览，`python main.py study --execute` 正式运行。旧版 `cdr` 和实验二 `exp2` 仍可使用。

- S8–S12 各档 10 个随机种子，每个 500 次。实验 1.1 从 0 到各结构的节点总数，Guo 上限取同维两步结构节点数（92、121、154、191、232）。实验 1.2 从 0% 到 70% 每次增加 5%，按各结构节点总数四舍五入。
- 无修复和完整两步法共享初始样本，未判定计错。Chen 和 Zhang 也共享结构和症状，Zhang 使用固定 p=p1=p2=0.5。每对交替计时。各结构内均匀无放回抽样，含目标，故障测试者独立等概率返回 0 或 1。
- Guo 沿用仓库 ELD-PMC 的 h=1 实现。度 d=n−1，M1=2(d−1)，L=2M1+1，每个分支含 d−1 条各 ceil(L/5) 个节点的路径（含起点）。S8 使用构树种子 1，其他维度使用 20261216。模拟一般随机故障，不强加额外故障条件，也不将条件界标为无条件保证。
- 本次命令为 `python main.py study --workers 4 --execute --no-plot`。去掉 --no-plot 可使用已有断点绘图。运行时间受并行负载影响，需保持 workers 一致。
- 仅统计诊断时间，排除构树、采样、测试、模拟修复重测回调及统计。每档预热四次。CDR 使用 95% Wilson 区间，平均微秒耗时使用 10000 次百分位 Bootstrap。
- 实验三复用 S10 按数量抽样的两步法结果。修复率以试验次数为分母，正常节点修复比例以修复总数为分母，按替换前状态统计。无修复时后者记 NA。均使用 95% Wilson 区间。

构树后在原图检查所有路径。固定第二层起点因共同父节点和六元环必然共享部分邻居。星图适配版只允许起点之间已有的共享，任何涉及扩展节点的跨路径公共邻居均报错。用 `python main.py study --strict-guo` 检查原文零重叠条件，遇到冲突立即停止。该适配版不满足严格条件。故障仍在整个结构内均匀无放回抽取，不按邻接关系筛选。S8–S12 对应 218、345、514、731、1002 个节点。

默认输出到 `output/study_L5_70/`。summary.csv 含 CDR（0–1）、mean_us 及上下界，batches.csv 含各批种子和计数，repair_S10.csv 记录修复统计，PNG 为双子图。config.json 记录配置，levels/ 保存每档断点和逐次耗时。相同命令可续跑，更改配置或代码请换输出目录。

仅运行实验三用 `python main.py study --mode repair --execute --output output/repair`。小样本检查用 `python main.py study --n 10 --batches 2 --trials 10 --bootstrap 100 --execute --output tmp/quick`。

## 已归档的实验结果

| 实验 | 数据 | 图表 |
| --- | --- | --- |
| 一 · S10 正确诊断率 | [CDR 百分数](results/exp1/cdr_percent.csv) · [分类计数](results/exp1/counts.csv) | [Origin 工程](results/exp1/Experiment1.opju) · [全图](results/exp1/OriginOverview.png) · [局部放大](results/exp1/OriginDetail.png) |
| 二 · S6 至 S8 诊断开销 | [汇总](results/exp2/summary.csv) · [逐次记录](results/exp2/trials.csv) | [测试次数、成本及延迟](results/exp2/overview.png) · [计算时间](results/exp2/runtime.png) |

实验一采用固定先验 p=0.5，取消两端直接判定。Chen 和 Zhang 超出 19 个故障节点的单元格留空。归档配置保留实测时的源码哈希，之后 main.py 增加了实验二入口。Windows 上安装 Origin 和 pywin32 后，可在副本中运行 `python results/exp1/build_origin.py`，它会从同目录的 CSV 重建并覆盖工程与两张 Origin 图。

实验二共 90 次配对试验，产生 450 条记录。固定目标在这批样本中均正常，TwoStep 未触发修复，因此成本数值与测试次数一致。这批数据不能估计发生修复时的额外开销。计算时间受运行环境影响。

归档文件保存在 results 下。新运行结果写入 output，断点和中间文件不纳入版本管理。

## 实验二

运行 `python main.py exp2 --output output/exp2_new`，再用 `python plot_exp2.py output/exp2_new` 绘图。绘图需安装 matplotlib 和微软雅黑。默认输出目录为 output/exp2，重新计时请使用空目录。可选参数包括 --dims 6 7 8、--repeats 30、--seed 20261205。

采用 TwoStep、Chen、Zhang、Liu（TSFD source）、Zheng（DAPMC）。S6 是当前 TwoStep 支持的最小维度，S8 是默认十万节点限制内的最大维度。全局算法 g 或 h 为 1，r 为 2，故障数取两种诊断度最大值 4n−9。每轮随机保护一条边，令边界故障，再随机补足并校验剩余网络至少有两个分量且每个分量至少有两个节点。这是构造抽样，在全部合格故障集合上不保证均匀。

对全网双向 PMC 测试只生成一份症状 A，Liu 使用其稀疏表示，Zheng 读取完整字典。局部算法对固定根节点诊断一次，按结构从 A 提取 B，Zhang 的 p 固定为 0.5。NT 统计各算法独立运行需要的有向测试数，包含复测。仿真生成 A 的操作不会重复计给局部算法。局部的 correct 表示目标判对，全局的 correct 表示完整故障集匹配，两者不能直接比较。

随机打乱每轮调用顺序。DA_ms 只计诊断函数耗时，排除预建拓扑及结构、采样、症状生成、输入准备、模拟修复复测及评分。提取 B 和稀疏格式转换耗时单列为 prep_ms。按文档逐次累加，成本为 NT + 10 NR，总延迟为 (NT + 10 NR) ms + DA_ms，未模拟并行轮次。trials.csv 为明细，summary.csv 按维度和算法汇总，除 repairs 为修复总数及 median_DA_ms 为中位数外，开销字段均为均值。

## 旧版实验一

Use Python 3.10+ and run from the repository root.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests
python main.py cdr
python main.py cdr --execute
```

The CDR experiment compares two-step diagnosis with and without repair, Chen (2025), and Zhang (2025) on S10. Each fault count has 10,000 trials by default. Sample 0 to 154 faulty vertices for both TwoStep variants and 0 to 19 for Chen and Zhang uniformly without replacement, including the target. The two-step structure has 154 vertices and the Chen/Zhang structure has 19, so equal counts give different fault densities. Zhang uses a fixed prior p = 0.5 and evaluates the syndrome at every level, including both endpoints. A first-stage failure counts as an error without repair.

See `output/cdr_s10_154_p05/cdr_percent.csv` for percentages and `counts.csv` for counts and fractions. Use twostep_no_repair.csv for the no-repair series. Add --workers 8 for parallel execution. Rerun the same command to resume. Use a new output directory when changing settings or code.

For a quick check, run `python main.py cdr --repeats 10 --output output/smoke --execute`. See [README.txt](README.txt) for the Chinese guide and legacy experiment commands.

### Guo 2025 extension

[ELD-PMC methodology and reproduction](results/exp1/Experiment1-Guo/README.md) · [Origin project with Lin and Guo](results/exp1/Experiment1-Guo/Experiment1-Guo.opju). Run `python experiment1_guo.py` and `python experiment1_guo.py --conditional` separately. The S10 adaptation does not satisfy all path-neighborhood assumptions of the paper.
