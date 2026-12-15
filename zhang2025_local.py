"""Zhang et al. (2025), DOI 10.1109/TON.2024.3520303.

精确 MAPP：按 Theorem 2 / Eqs. (3),(4) 边缘化分支状态，
不将 Algorithm 3 的 O(1) 渐近余项设为零。星图用 a=n-1,b=0。
固定先验与固定数量故障压力测试的实际分布不同。
"""
from itertools import product
from math import log

from chen2025_onestep import build_star_structure, build_structure

PRIOR_P = 0.01
TEST_P1 = 0.5
TEST_P2 = 0.5


def _test_probability(outcome, tester, target, p1, p2):
    if tester == 0:
        return float(outcome == target)
    positive = p2 if target else p1
    return positive if outcome else 1 - positive


def _likelihood(outcomes, edges, root_state, size, p, p1, p2):
    """根位于索引0；仅枚举分支内2或4个节点，不枚举整个结构。"""
    total = 0.0
    for states in product((0, 1), repeat=size):
        probability = p ** sum(states) * (1-p) ** (size-sum(states))
        values = (root_state,) + states
        for outcome, (tester, target) in zip(outcomes, edges):
            probability *= _test_probability(outcome, values[tester], values[target], p1, p2)
        total += probability
    return total


def log_posterior_odds(structure, syndrome, p=PRIOR_P, p1=TEST_P1, p2=TEST_P2):
    """返回 ln(P(根正常|症状)/P(根故障|症状))；不接收实际故障标签。"""
    if any(not 0 < value < 1 for value in (p, p1, p2)):
        raise ValueError('p, p1 and p2 must be strictly between 0 and 1')
    if structure.type_c:
        raise ValueError('Zhang mixed structure has no Type c branches')
    for edge in structure.tests:
        if edge not in syndrome or syndrome[edge] not in (0, 1):
            raise ValueError(f'Missing or nonbinary syndrome: {edge!r}')
    delta = log(1-p) - log(p)
    u = structure.root
    # 同类分支同参数，按症状缓存，缓存构建也包含在诊断调用内。
    cache = {}
    for branches, edges, size in (
        (structure.type_a, ((1, 0), (2, 1)), 2),
        (structure.type_b, ((1, 0), (2, 0), (3, 1), (3, 2), (4, 3)), 4),
    ):
        for branch in branches:
            nodes = (u,) + branch
            outcomes = tuple(syndrome[nodes[x], nodes[y]] for x, y in edges)
            key = size, outcomes
            if key not in cache:
                healthy = _likelihood(outcomes, edges, 0, size, p, p1, p2)
                faulty = _likelihood(outcomes, edges, 1, size, p, p1, p2)
                cache[key] = log(healthy) - log(faulty)
            delta += cache[key]
    return delta


def diagnose(structure, syndrome, p=PRIOR_P, p1=TEST_P1, p2=TEST_P2):
    """后验平局判正常；无修复、重测或实际故障数查询。"""
    return int(log_posterior_odds(structure, syndrome, p, p1, p2) < 0)
