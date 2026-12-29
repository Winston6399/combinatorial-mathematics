"""Exact tests for the penultimate log-concavity classification.
Run with Python 3.8+, no dependencies. No floating-point arithmetic.
"""
import json
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path


def gap(a, b, c):
    s = a+b+c
    p, q, r = 2**a, 2**b, 2**c
    twice = (2*2**s - 2*(p*q+p*r+q*r) - 2*(p*p+q*q+r*r)
             - (2*s+a)*p - (2*s+b)*q - (2*s+c)*r - s*(s+1))
    if twice % 2:
        raise RuntimeError('Non-integral gap')
    return twice//2


def classified_break(a, b, c):
    if not 1 <= a <= b <= c:
        raise ValueError('Require sorted positive parameters')
    d = c-b
    if d >= a or a == 1:
        return False
    if a >= 4:
        return True
    if a == 3:
        return b >= 4
    return b >= (6 if d == 0 else 7)


def mul(p, q):
    result = [0]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            result[i+j] += x*y
    return result


def add(p, q):
    result = [0]*max(len(p),len(q))
    for i,x in enumerate(p):result[i]+=x
    for i,x in enumerate(q):result[i]+=x
    return result


def polynomial(a,b,c):
    result = [1]
    for t in (a,b,c):
        branch = [comb(t,k)*2**k for k in range(t+1)] + [0]
        for k in range(t+1):branch[k+1]+=comb(t,k)
        result=mul(result,branch)
    s=a+b+c
    return add(result,[0]+[comb(s,k)*2**k for k in range(s+1)])


def graph_polynomial(a,b,c):
    s=a+b+c
    adj=[[] for _ in range(4+2*s)]
    def edge(u,v):adj[u].append(v);adj[v].append(u)
    nxt=4
    for i,t in enumerate((a,b,c),1):
        edge(0,i)
        for j in range(t):
            edge(i,nxt);edge(nxt,nxt+1);nxt+=2
    def visit(v,parent):
        excluded,included=[1],[0,1]
        for w in adj[v]:
            if w==parent:continue
            p,q=visit(w,v)
            excluded=mul(excluded,add(p,q))
            included=mul(included,p)
        return excluded,included
    result=add(*visit(0,-1))
    while result[-1]==0:result.pop()
    return result


def require(ok,message):
    if not ok:raise RuntimeError(message)


def main():
    cross=0
    for a,b,c in combinations_with_replacement(range(1,9),3):
        p=polynomial(a,b,c)
        require(p==graph_polynomial(a,b,c),f'graph mismatch {(a,b,c)}')
        s=a+b+c
        require(p[-1]==1 and len(p)-1==s+3,'wrong independence number')
        require(p[s+1]*p[s+3]-p[s+2]**2==gap(a,b,c),'wrong gap formula')
        cross+=1
    count=breaks=equalities=0
    for a,b,c in combinations_with_replacement(range(1,101),3):
        value=gap(a,b,c)
        require((value>0)==classified_break(a,b,c),f'classification failed {(a,b,c)}')
        count+=1;breaks+=value>0;equalities+=value==0
    endpoints=[(2,5,5),(2,6,6),(2,6,7),(2,7,8),(3,3,3),(3,3,4),(3,3,5),(3,4,4),(3,4,5),(3,4,6)]
    report={
        'full_polynomial_and_explicit_graph_cross_checks':cross,
        'all_sorted_positive_triples_max_parameter':100,
        'classification_cases_checked':count,
        'penultimate_breaks':breaks,
        'zero_gaps':equalities,
        'finite_boundary_certificates':[{'triple':list(x),'gap':gap(*x)} for x in endpoints],
        'all_passed':True,
        'note':'Finite checks support implementation; the accompanying proof covers all parameters.'
    }
    Path(__file__).with_name('verification_results.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
