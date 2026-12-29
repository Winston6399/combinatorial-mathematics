"""Independent exact-state checks for the subtraction-game reduction.
Python 3.10+, standard library only.
"""
from math import gcd
from itertools import combinations
from pathlib import Path
import json


def grundy(moves,limit):
    values=[]
    for n in range(limit):
        options={values[n-s] for s in moves if s<=n}
        v=0
        while v in options:v+=1
        values.append(v)
    return values


def cycle(moves,cap=50000):
    width=max(moves)
    values=grundy(moves,width)
    seen={bytes(values):0}
    for i in range(1,cap+1):
        n=width+i-1
        options={values[n-s] for s in moves}
        v=0
        while v in options:v+=1
        values.append(v)
        state=bytes(values[i:i+width])
        if state in seen:
            q=seen[state]
            return q,i-q,values
        seen[state]=i
    raise RuntimeError(('State cap reached',moves))


def theta0(a,b,c):
    # Independent interval formula for the two-move P-pattern.
    L=a+b
    zeros={n for n in range(b) if n%(2*a)<a}
    rho=c%L
    return not any((n+rho)%L in zeros for n in zeros)


def require(ok,message):
    if not ok:raise RuntimeError(message)


def main():
    generic=generic_pure=nontrivial=0
    for mask in range(1,1<<10):
        moves=tuple(i+1 for i in range(10) if mask>>i&1)
        q,p,word=cycle(moves)
        generic+=1
        if q==0:
            generic_pure+=1
            truncated=tuple(s for s in moves if s<p)
            require(truncated,'Empty truncation')
            if truncated!=moves:nontrivial+=1
            check=grundy(truncated,len(word)+3*p)
            source=grundy(moves,len(check))
            require(check==source,('Truncation mismatch',moves,p))
    triples=pure=small=0
    examples=[]
    for a in range(2,9):
        for b in range(a+1,21):
            for c in range(b+1,41):
                if gcd(gcd(a,b),c)!=1 or c==a+b:continue
                q,p,word=cycle((a,b,c))
                triples+=1
                predicted=theta0(a,b,c)
                require(predicted==(q==0 and p<c+a),('Small period iff failed',a,b,c,q,p))
                if q==0:
                    pure+=1
                    require(p>=a+b,('Lower bound failed',a,b,c,p))
                    if p<c+a:
                        small+=1
                        require(p==a+b,('Wrong inert period',a,b,c,p))
                        require(grundy((a,b),len(word))==word,('Base mismatch',a,b,c))
                        if c<2*(a+b) and len(examples)<5:examples.append({'moves':[a,b,c],'period':p})
    result={
        'generic_rulesets_max_move_10':generic,
        'generic_pure_rulesets':generic_pure,
        'nontrivial_truncations':nontrivial,
        'independent_three_move_cases':triples,
        'pure_three_move_cases':pure,
        'small_period_cases':small,
        'examples_below_old_c_bound':examples,
        'all_passed':True,
        'scope':'Finite cross-checks; the truncation lemma and small-period theorem have independent proofs.'
    }
    Path(__file__).with_name('verification_results.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
