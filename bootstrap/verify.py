"""Exact independent checks for two-neighbour bootstrap percolation on ladders.
Python standard library only. No probabilistic sampling is used.
"""
from math import comb
from pathlib import Path
import json
import time


def closure(mask, n):
    full = (1 << (2*n))-1
    row = (1 << n)-1
    left_mask = full ^ ((1 << 0) | (1 << n))
    right_mask = full ^ ((1 << (n-1)) | (1 << (2*n-1)))
    while True:
        left = (mask << 1) & left_mask & full
        right = (mask >> 1) & right_mask
        vertical = ((mask & row) << n) | (mask >> n)
        new = mask | (left & right) | (left & vertical) | (right & vertical)
        if new == mask:
            return new
        mask = new


def word_test(mask, n):
    cols = [((mask >> j) & 1) + 2*((mask >> (n+j)) & 1) for j in range(n)]
    if not cols[0] or not cols[-1]:
        return False
    if any(cols[j] == cols[j+1] == 0 for j in range(n-1)):
        return False
    return 3 in cols or any({cols[j], cols[j+1]} == {1, 2} for j in range(n-1))


def formula(n):
    out = [0]*(2*n+1)
    for j in range((n-1)//2+1):
        t = n-j
        ways = comb(n-j-1, j)
        for h in range(t+1):
            out[t+h] += ways*comb(t,h)*(1 << (t-h))
        out[t] -= ways*(1 << (j+1))
    return out


def lc_failures(poly):
    return [k for k in range(1,len(poly)-1) if poly[k]**2 < poly[k-1]*poly[k+1]]


def add_shift(out, poly, shift, mult=1):
    for k, v in enumerate(poly):
        out[k+shift] += mult*v


def dynamic_rows(limit):
    # A_n = w(A_{n-1}+A_{n-2}), Q_n=x Q_{n-1}+2x Q_{n-2}.
    # B_n=A_n-Q_n; w=x(x+2). End columns must be nonempty.
    a0=q0=[0]
    a1=[0,2,1]
    q1=[0,2,0]
    yield 1,a1,q1
    for n in range(2,limit+1):
        an=[0]*(2*n+1)
        qn=[0]*(2*n+1)
        for prev in (a1,a0):
            add_shift(an,prev,1,2)
            add_shift(an,prev,2)
        add_shift(qn,q1,1)
        add_shift(qn,q0,1,2)
        yield n,an,qn
        a0,a1=a1,an
        q0,q1=q1,qn


def main():
    start=time.time()
    report={'model':'2-neighbour bootstrap percolation on P_2 square P_n',
            'exhaustive':[], 'dynamic_limit':1000, 'dynamic_failures':[],
            'normalised_log_concavity_failures':[], 'all_passed':True}
    for n in range(1,10):
        counts=[0]*(2*n+1)
        for mask in range(1 << (2*n)):
            spans=closure(mask,n)==(1 << (2*n))-1
            assert spans==word_test(mask,n),(n,mask)
            if spans:
                counts[mask.bit_count()]+=1
        assert counts==formula(n),(n,counts,formula(n))
        assert not lc_failures(counts)
        report['exhaustive'].append({'n':n,'subsets':1 << (2*n),'counts':counts})
        print('Exhaustive n=',n,'passed',flush=True)
    inequalities=0
    factorial_inequalities=0
    correction_bounds=0
    for n,an,qn in dynamic_rows(report['dynamic_limit']):
        bn=[x-y for x,y in zip(an,qn)]
        assert all(v>=0 for v in bn)
        if n<=100:
            assert bn==formula(n)
        failures=lc_failures(bn)
        if failures:
            report['dynamic_failures'].append({'n':n,'indices':failures})
        assert not lc_failures(an)
        h=(n+2)//2
        for j in range(1,2*n-h):
            k=h+j
            assert j*an[k]**2 >= (j+1)*an[k-1]*an[k+1]
            factorial_inequalities+=1
            if k<=n:
                assert qn[k]*(4**j)<=an[k]
                correction_bounds+=1
        support=[k for k,v in enumerate(bn) if v]
        assert support==list(range((n+3)//2,2*n+1))
        for k in range(support[0]+1,2*n):
            assert bn[k]**2>bn[k-1]*bn[k+1]
        inequalities+=len(bn)-2
        # ULC is a stronger exploratory property, not part of the target claim.
        if n<=100:
            bad=[k for k in range(1,2*n) if bn[k]**2*k*(2*n-k) < bn[k-1]*bn[k+1]*(k+1)*(2*n-k+1)]
            if bad:
                report['normalised_log_concavity_failures'].append({'n':n,'indices':bad})
    report['dynamic_inequalities']=inequalities
    report['factorial_inequalities']=factorial_inequalities
    report['correction_bounds']=correction_bounds
    report['all_passed']=not report['dynamic_failures']
    report['elapsed_seconds']=time.time()-start
    Path(__file__).with_name('verification_results.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k!='exhaustive'},indent=2))


if __name__=='__main__':
    main()
