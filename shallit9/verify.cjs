'use strict';
// node verify.cjs 8192   (power of two)
const assert = require('node:assert/strict');
const limit = Number(process.argv[2] || 8192);
assert(Number.isInteger(limit) && limit >= 2 && limit <= 65536 && !(limit & (limit-1)));
const B = 2*limit;
const morph = s => Array.from(s, x=>['','12','23','14','32'][x]).join('');
const pairs = new Set(['12']);
for (const pair of pairs) {
  const t = morph(pair);
  for (let i=0;i<3;i++) pairs.add(t.slice(i,i+2));
}
assert.equal(pairs.size,9);
const blocks = ['1','2','3','4'].map(x=>{
  while (x.length<B) x=morph(x);
  return x;
});
function prime(p) {
  for(let d=2;d*d<=p;d++) if(p%d===0) return false;
  return true;
}
function check(word,p,inspect) {
  assert(Number.isSafeInteger(p*p) && prime(p));
  const M=word.length;
  let a=new Int32Array(M).fill(1),b=Int32Array.from(word,Number);
  let c=new Int32Array(M),prefix=new Int32Array(M);
  // x is an exact integer in [0,p^2). Correct an upward rounding
  // of the quotient if necessary.
  function red(x) {
    let r=x-((x/p)|0)*p;
    return r<0 ? r+p : r;
  }
  for (let n=2;n<=limit;n++) {
    const L=M-2*n+2;
    let prod=1;
    for(let i=0;i<L;i++) {
      prefix[i]=prod;
      prod=red(prod*a[i+2]);
    }
    let inv=1;
    for(let e=p-2,t=prod;e;e>>=1) {
      if(e&1) inv=red(inv*t);
      t=red(t*t);
    }
    assert.equal(inv*prod%p,1);
    for(let i=L-1;i>=0;i--) {
      const diff=red(b[i]*b[i+2])-red(b[i+1]*b[i+1]);
      c[i]=red((diff<0 ? diff+p : diff)*red(inv*prefix[i]));
      if(c[i]===0) return {n,i};
      inv=red(inv*a[i+2]);
    }
    if(inspect) inspect(n,c,L);
    [a,b,c]=[b,c,a];
  }
  return null;
}
module.exports={check,limit};
if(require.main===module) {
for(const pair of [...pairs].sort()) {
  const word=blocks[pair[0]-1]+blocks[pair[1]-1];
  let p=94906265;
  for(;;) {
    while(p>1000000 && !prime(p)) p-=2;
    assert(p>1000000);
    const zero=check(word,p);
    if(zero===null) {console.log('PASS',pair,p);break;}
    console.log('Modular zero, retry',pair,p,zero);
    p-=2;
  }
}
console.log('All shifts verified through order',limit);
}
