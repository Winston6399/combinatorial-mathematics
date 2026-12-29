// node kimberling13.js [number of terms]
// OEIS A131388 / A131389, positive landing convention.
'use strict';
const assert = require('node:assert/strict');
const N = Number(process.argv[2] ?? 1000000);
assert(Number.isInteger(N) && N >= 17 && N <= 10000000);
// At step k, a rise to y requires every point below y to be visited
// or blocked by a used difference. Thus y <= 2k. A fall only decreases x.
const cap = 2*N+64;
const make = () => new Uint32Array(Math.ceil((cap+64)/32));
const seen = make(), reversed = make(), pos = make(), neg = make();
function mark(a,i) { a[i>>>5] |= 1 << (i&31); }
function used(a,i) { return (a[i>>>5] & (1 << (i&31))) !== 0; }
function nextFree(a,i) {
  while (a[i>>>5] & (1 << (i&31))) ++i;
  return i;
}
// Return 32 consecutive occupancy bits, starting at bit i.
function word(a,i) {
  const j = i>>>5, s = i&31;
  return s ? (a[j]>>>s) | (a[j+1]<<(32-s)) : a[j];
}
function pick(steps,points,offset,first,last) {
  for(let i=first;i<=last;i+=32) {
    const ok = ~(word(steps,i) | word(points,offset+i));
    if(ok) {
      const h = i + 31 - Math.clz32(ok & -ok);
      return h<=last ? h : 0;
    }
  }
  return 0;
}
const prefix = [1,2,4,3,6,10,8,5,11,7,12,19,14,22,16,9,18];
let x=1, high=1, maxFall=0, missing=2, up=1, down=1;
let run=0, longestUp=0, longestDown=0, rises=0, falls=0;
let best=0, witness=null;
const records=[];
mark(seen,1); mark(reversed,cap-1);
for(let k=1;k<N;++k) {
  let h = -pick(neg,reversed,cap-x,down,x-missing);
  if(!h) h = pick(pos,seen,x,up,2*k-x);
  // Independent direct scan checks both the priority and minimality rules.
  if(k<=2000) {
    let t=-1;
    while(x+t>0 && (used(neg,-t) || used(seen,x+t))) --t;
    if(x+t<=0) {
      t=1;
      while(used(pos,t) || used(seen,x+t)) ++t;
    }
    assert.equal(h,t);
  }
  assert(h!==0 && x+h>=1 && x+h<=2*k);
  assert.equal(nextFree(seen,x+h),x+h);
  if(h>0) {
    if(x===high) records.push(k);
    // Certify both [1,L] in a and [1,L] in d by time k+1.
    let L=Math.min(x-maxFall-1,h);
    if(L>best) {
      for(let j=1;j<L;++j) {
        if(seen[(x+j)>>>5] & (1<<((x+j)&31))) {L=j-1;break;}
      }
      if(L>best) {
        best=L; witness={k,x,maxFall,h,L};
      }
    }
    mark(pos,h); up=nextFree(pos,up);
    run=Math.max(run+1,1); longestUp=Math.max(longestUp,run); ++rises;
  } else {
    mark(neg,-h); down=nextFree(neg,down);
    maxFall=Math.max(maxFall,-h);
    run=Math.min(run-1,-1); longestDown=Math.max(longestDown,-run); ++falls;
  }
  x+=h; high=Math.max(high,x);
  mark(seen,x); mark(reversed,cap-x);
  missing=nextFree(seen,missing);
  assert(best<missing && best<up);
  if(k<prefix.length) assert.equal(x,prefix[k]);
  if([1000,10000,100000,N].includes(k+1))
    console.log(JSON.stringify({n:k+1,x,high,missing,up,down,rises,falls,
      longestUp,longestDown,records,witness}));
}
