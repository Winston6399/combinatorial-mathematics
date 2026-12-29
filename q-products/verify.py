"""Exact independent checks for the three-factor necessity theorem."""
from itertools import combinations_with_replacement
from pathlib import Path
import json,random
from search import product


def H(n,r):
    if n<0:return 0
    m=n//r
    return (m+1)*(n+1)-r*m*(m+1)//2


def difference_formula(aa,r,n):
    total=0
    for mask in range(8):
        offset=sum(aa[i] for i in range(3) if mask>>i&1)
        total+=(-1)**mask.bit_count()*H(n-offset,r)
    return total


def witness(aa,r):
    U=sum(a//r for a in aa)
    ss=sorted(a%r for a in aa)
    if not all(ss):raise ValueError('Residues must be nonzero')
    R=sum(ss)
    if R<=r:
        t=R-2;drop=-1;case=1
    elif R<2*r:
        t=r-1;x,y,z=ss
        drop=max(x+y-r,0)-min(r-z,x,y,R-r);case=2
    else:
        t=R-r;drop=-1;case=3
    return r*U+t,drop,case


def naive_product(aa,r,b):
    result=[1]
    for a in aa:
        nxt=[0]*(len(result)+a-1)
        for i,v in enumerate(result):
            for j in range(a):nxt[i+j]+=v
        result=nxt
    out=[0]*(len(result)+r*(b-1))
    for j in range(b):
        for i,v in enumerate(result):out[i+r*j]+=v
    return out


def require(ok,msg):
    if not ok:raise RuntimeError(msg)


def main():
    small=0
    for r in range(2,9):
        aa_values=[a for a in range(1,7) if a%r]
        for aa in combinations_with_replacement(aa_values,3):
            b=2+sum(a//r for a in aa)
            require(product(aa,r,b)==naive_product(aa,r,b),'independent expansion mismatch')
            small+=1
    checked=0;cases=[0,0,0]
    for r in range(2,25):
        allowed=[a for a in range(1,41) if a%r]
        for aa in combinations_with_replacement(allowed,3):
            U=sum(a//r for a in aa);b=U+2
            p=product(aa,r,b);n,drop,case=witness(aa,r)
            require(1<=n<=(len(p)-1)//2,'witness outside first half')
            require(p[n]-p[n-1]==drop<0,'wrong explicit descent')
            require(difference_formula(aa,r,n)==drop,'inclusion-exclusion mismatch')
            checked+=1;cases[case-1]+=1
    rng=random.Random(20261023)
    random_count=10000
    for _ in range(random_count):
        r=rng.randrange(2,10000)
        residues=[rng.randrange(1,r) for _ in range(3)]
        aa=[r*rng.randrange(0,10**9)+s for s in residues]
        U=sum(a//r for a in aa);b=U+2+rng.randrange(0,10**6)
        n,drop,case=witness(aa,r)
        degree=sum(aa)-3+r*(b-1)
        require(1<=n<=degree//2 and n<r*b,'large witness position failed')
        require(difference_formula(aa,r,n)==drop<0,'large exact certificate failed')
    example_a=[23,34,45];r=7;b=15
    p=product(example_a,r,b);n,drop,case=witness(example_a,r)
    report={
        'independent_naive_product_checks':small,
        'exhaustive_witness_cases':checked,
        'exhaustive_range':'r=2..24; sorted 1<=a_i<=40; r does not divide any a_i; b=2+sum floor(a_i/r)',
        'residue_case_counts':cases,
        'large_parameter_exact_formula_checks':random_count,
        'random_seed':20261023,
        'example':{'a':example_a,'r':r,'b':b,'degree':len(p)-1,'index':n,'previous':p[n-1],'current':p[n],'drop':drop,'case':case},
        'all_passed':True,
        'scope':'Proof covers all positive integer parameters; finite tests check implementations only.'
    }
    Path(__file__).with_name('verification_results.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()

