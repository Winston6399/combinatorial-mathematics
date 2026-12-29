from itertools import combinations_with_replacement
from math import comb
import json,time
from pathlib import Path

def ordinary_product(lengths):
 p=[1]
 for a in lengths:
  q=[0]*(len(p)+a-1);s=0
  for i in range(len(q)):
   if i<len(p):s+=p[i]
   if i>=a:s-=p[i-a]
   q[i]=s
  p=q
 return p

def product(lengths,r,b):
 p=ordinary_product(lengths)
 q=[0]*(len(p)+r*(b-1))
 for i in range(len(q)):
  q[i]=(q[i-r] if i>=r else 0)+(p[i] if i<len(p) else 0)-(p[i-r*b] if 0<=i-r*b<len(p) else 0)
 return q

def unimodal(p):
 return all(p[i]>=p[i-1] for i in range(1,(len(p)-1)//2+1))

if __name__=='__main__':
 start=time.time();count=0;bad=[]
 for r in range(2,21):
  allowed=[a for a in range(1,41) if a%r]
  for k in (1,2,3):
   for aa in combinations_with_replacement(allowed,k):
    boundary=1+sum(a//r for a in aa)
    for b in (boundary+1,boundary+2):
     p=product(aa,r,b);count+=1
     if unimodal(p):
      bad.append({'a':aa,'r':r,'b':b,'coefficients':p})
      print('COUNTEREXAMPLE',bad[-1],flush=True)
      break
    if bad:break
   if bad:break
  print('r',r,'checked',count,'elapsed',round(time.time()-start,1),flush=True)
  if bad:break
 result={'tested':count,'counterexamples':bad,'range':'2<=r<=20; 1<=k<=3; 1<=a_i<=40; no r divides a_i; b=2+sum floor(a_i/r) and b=3+sum floor(a_i/r)'}
 Path(__file__).with_name('search_results.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
 print('FINAL',count,len(bad),flush=True)
