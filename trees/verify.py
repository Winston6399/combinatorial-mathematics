"""Reproduce all finite certificates in main.tex using Python 3.8+.
Run: python verify.py
No packages, randomness, or floating-point arithmetic are required.
"""
import argparse
import json
from math import comb, isqrt
from pathlib import Path


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return result


def add(a, b):
    result = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        result[i] += x
    for i, x in enumerate(b):
        result[i] += x
    return result


def coefficients(m, t):
    branch = [comb(t, k) * 2**k for k in range(t + 1)] + [0]
    for k in range(t + 1):
        branch[k + 1] += comb(t, k)
    result = [1]
    for _ in range(m):
        result = multiply(result, branch)
    return add(result, [0] + [comb(m*t, k) * 2**k for k in range(m*t + 1)])


def target_coefficients(m, t):
    result = []
    for j in (1, 2, 3):
        total = 0
        for s in range(j, m + 1):
            deficit = s - j
            edges = (m - s) * t
            isolated = s * t
            for ell in range(max(0, deficit - isolated), min(deficit, edges) + 1):
                total += (comb(m, s) * comb(edges, ell)
                          * comb(isolated, deficit - ell) * 2**(edges - ell))
        if j == 1:
            total += 2**(m*t)
        result.append(total)
    return result


def adjacency(m, t):
    result = [[] for _ in range(1 + m + 2*m*t)]
    def edge(a, b):
        result[a].append(b)
        result[b].append(a)
    next_vertex = 1 + m
    for w in range(1, m + 1):
        edge(0, w)
        for _ in range(t):
            edge(w, next_vertex)
            edge(next_vertex, next_vertex + 1)
            next_vertex += 2
    return result


def graph_coefficients(adj):
    def visit(v, parent):
        excluded, included = [1], [0, 1]
        for w in adj[v]:
            if w != parent:
                child_excluded, child_included = visit(w, v)
                excluded = multiply(excluded, add(child_excluded, child_included))
                included = multiply(included, child_excluded)
        return excluded, included
    result = add(*visit(0, -1))
    while result[-1] == 0:
        result.pop()
    return result


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def run(extended=False):
    report = {'arithmetic': 'exact integers', 'finite_cases': [], 'checks': {}}
    expected = {
        4: [106768, 2552, 80],
        5: [46769362, 573580, 14140],
        6: [83322125032, 422197785, 7296260],
        7: [622780374157748, 1107683426668, 12531394036],
        8: [19402534075902636352, 10952427197029024, 77304446872128],
    }
    for n in range(1, 9):
        polynomial = coefficients(n, n)
        graph = adjacency(n, n)
        require(sum(map(len, graph))//2 == len(graph)-1, 'wrong edge count')
        require(polynomial == graph_coefficients(graph), f'graph mismatch at {n}')
        if n >= 3:
            triple = target_coefficients(n, n)
            require(triple == polynomial[n*n+1:n*n+4], f'tail mismatch at {n}')
            if n >= 4:
                require(triple == expected[n], f'paper table mismatch at {n}')
                gap = triple[0]*triple[2] - triple[1]**2
                require(gap > 0, f'finite certificate failed at {n}')
                report['finite_cases'].append({'n': n, 'triple': triple, 'gap': gap})
    for n in range(4, 101):
        a, b, c = target_coefficients(n, n)
        require(a*c > b*b, f'diagonal failed at {n}')
    count = 0
    max_t, cap = (30, 100) if extended else (20, 25)
    for t in range(8, max_t + 1):
        for m in range(3, min(cap, isqrt(2**t // (2*t))) + 1):
            a, b, c = target_coefficients(m, t)
            require(a*c > b*b, f'region failed at {(m,t)}')
            count += 1
    report['checks'] = {
        'full_polynomial_vs_graph': 'n=1..8',
        'three_target_coefficients_vs_polynomial': 'n=3..8',
        'diagonal_exact_inequality': 'n=4..100',
        'explicit_region_t_max': max_t,
        'explicit_region_m_cap': cap,
        'explicit_region_cases': count,
        'all_passed': True,
    }
    output = Path(__file__).with_name('verification_results.json')
    output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(report['checks'], indent=2))
    print('Certificates saved to', output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--extended', action='store_true', help='also reproduce the 1458-pair check')
    run(parser.parse_args().extended)
