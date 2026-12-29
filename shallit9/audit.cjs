'use strict';
// node audit.cjs 128
const assert=require('node:assert/strict');
const {check,limit:N}=require('./verify.cjs');
assert(process.argv[2] && N>=16 && N<=256,'run node audit.cjs 128');
const sub=s=>s.replace(/./g,c=>({1:'12',2:'23',3:'14',4:'32'})[c]);
const P=['12','14','21','22','23','31','32','41','42'];
// All factors of length r: close the language of factors of lengths <=r
// under applying the morphism and taking substrings.
function factors(r){
  const S=new Set(['1']);
  for(const s of S){
    const t=sub(s);
    for(let i=0;i<t.length;i++)for(let j=i+1;j<=Math.min(t.length,i+r);j++)
      S.add(t.slice(i,j));
  }
  return [...S].filter(s=>s.length===r).sort();
}
assert.deepEqual(factors(2),P);
const even=new Set,odd=new Set;
for(const t of factors(3)){
  const w=sub(t);
  even.add(w.slice(0,4));even.add(w.slice(2));odd.add(w.slice(1,5));
}
assert([...even].every(x=>!odd.has(x)));
console.log('Length-4 factors separated by parity:',[...even].sort(),[...odd].sort());
for(const m of [4,6]){
  const ctx=factors(2*m+2).filter(s=>s.slice(1,m)===s.slice(m+1,2*m));
  console.log('period',m,'contexts',ctx);
  assert.deepEqual(ctx,m===4?['2231423122','2231423141','2314231412','3231423141']:[]);
  let w='1';while(w.length<2*m)w=sub(w);
  assert.notEqual(w.slice(0,m-1),w.slice(m,2*m-1));
}
// Independent Laplace expansion, with memoization by remaining columns.
function det(s){
  const n=(s.length+1)/2, a=Array.from(s,BigInt), cache=new Map([[0,1n]]);
  function rec(i,mask){
    if(cache.has(mask))return cache.get(mask);
    let sum=0n,sign=1n;
    for(let j=0;j<n;j++)if(mask & (1<<j)){
      sum+=sign*a[i+j]*rec(i+1,mask^(1<<j));sign=-sign;
    }
    cache.set(mask,sum);return sum;
  }
  return rec(0,(1<<n)-1);
}
assert.equal(det('23231'),5n);
const primes=[];
for(let i=2;i<=100;i++)if(primes.every(p=>i%p))primes.push(i);
const first=new Map, rows=Array.from({length:N+1},()=>new Map);
let comparisons=0, direct=0;
for(const pair of P){
  let w=pair;while(w.length<4*N)w=sub(w);
  const p=94906249n;
  let a=Array(w.length).fill(1n),b=Array.from(w,BigInt);
  for(let i=0;i<w.length;i++)rows[1].set(w[i],b[i]);
  assert.equal(check(w,Number(p),(n,c,L)=>{
    const d=[];
    for(let k=0;k<L;k++){
      const num=b[k]*b[k+2]-b[k+1]*b[k+1];
      assert.equal(num%a[k+2],0n);
      const x=num/a[k+2];
      assert.notEqual(x,0n);
      assert.equal(Number((x%p+p)%p),c[k]); comparisons++;
      d.push(x);
      const s=w.slice(k,k+2*n-1);
      if(!rows[n].has(s)){
        if(n<=8){assert.equal(det(s),x);direct++;}
        rows[n].set(s,x);
      } else assert.equal(rows[n].get(s),x);
    }
    a=b;b=d;
  }),null);
}
let total=0,periodic=0;
for(let n=1;n<=N;n++){
  let matched=0;
  for(const [s,x] of rows[n]){
    total++;
    if(s.slice(0,n-1)===s.slice(n)){periodic++;matched++;}
    for(const p of primes)if(!first.has(p)&&x%BigInt(p)===0n)first.set(p,n);
    for(const m of [6,30,210,2310,30030,510510])if(!first.has(m)&&x%BigInt(m)===0n)
      first.set(m,{n,s,value:String(x)});
  }
  if(n>=4)assert.equal(matched,(n&(n-1))?0:2);
  if(n>=4 && !(n&(n-1))){
    let x='2';while(x.length<n)x=sub(x);
    const square=x+x;
    const d=rows[n].get(square.slice(0,-1));
    assert(d && rows[n].get(square.slice(1)));
    if(n<N)assert.equal(rows[n+1].get(square+'1'),-d);
  }
  if((n&(n-1))===0)console.log({n,matched,factors:rows[n].size});
}
console.log({comparisons,direct,total,periodic});
if(N===128){
  assert.deepEqual([comparisons,direct,total,periodic],[438912,393,113797,21]);
  assert(primes.every(p=>first.get(p)<=10));
  assert.equal(first.get(30030).n,112);
}
console.log('First divisible orders',primes.map(p=>[p,first.get(p)]));
for(const m of [6,30,210,2310,30030,510510])console.log(m,first.get(m)??'none');
