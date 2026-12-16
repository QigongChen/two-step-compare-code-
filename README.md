# Two-step diagnosis on star graphs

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

## 实验一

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
