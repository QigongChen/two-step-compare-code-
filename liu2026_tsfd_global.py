"""Liu等(2026)，TSFD，全局诊断。

论文Algorithm 2；源码 https://github.com/LLWWFF/TSFD
核对提交：74957f482c6ca2ab543b0ab279f10722d62cf705。
source版本对应TSFD.py + tool.py的实际调用：候选频次>=n-3。
paper版本对应伪代码：所有至少被指控一次的节点均为候选。
输入sym是稀疏字典{测试者:[被报告故障的邻居,...]}，未出现的有向测试视为0。
不调用作者实验驱动：原驱动直接执行仿真，且评分实参与形参顺序不一致。
"""
from collections import Counter
from dataclasses import dataclass

SOURCE_COMMIT = '74957f482c6ca2ab543b0ab279f10722d62cf705'


@dataclass
class Result:
    predicted_healthy: set
    predicted_faulty: set
    initial_candidates: int
    removed_candidates: int


def diagnose(graph, sym, n, variant='source'):
    """保留作者的首次出现顺序及动态删除语义，不修改输入症状。

    成员检查用集合加速，删除只做一轮，遍历开始时的候选快照。
    不改成同步过滤、反复过滤或按频次排序。
    """
    if n < 4 or variant not in ('source', 'paper'):
        raise ValueError('TSFD requires n>=4 and variant source/paper')
    counts = Counter()
    reports = {}
    for tester, targets in sym.items():
        if tester not in graph:
            raise ValueError('Unknown tester')
        targets = tuple(targets)
        if len(targets) != len(set(targets)) or any(v not in graph[tester] for v in targets):
            raise ValueError('Reports must be distinct neighbors')
        counts.update(targets)
        reports[tester] = frozenset(targets)
    threshold = n-3 if variant == 'source' else 1
    ordered = [v for v, count in counts.items() if count >= threshold]
    suspected = set(ordered)
    removed = 0
    for node in ordered:
        ones = reports.get(node, frozenset())
        if ones <= suspected and all(v not in suspected for v in graph[node] if v not in ones):
            suspected.remove(node)
            removed += 1
    return Result(set(graph)-suspected, suspected, len(ordered), removed)


def diagnosability(n, h=1, r=2):
    """论文Theorem1/2的条件诊断度，不对其他h/r做无依据外推。"""
    if h == 1 and r == 2 and n >= 5:
        return 4*n-9
    if h == 1 and r == 3 and n >= 6:
        return 6*n-15
    raise ValueError('TSFD bound supports h=1,r=2,n>=5 or h=1,r=3,n>=6 only')
