'use strict';
// node check.cjs   (Node.js, no dependencies)
// Shallit, BCTCS 2014, problem 9.  https://cs.uwaterloo.ca/~shallit/Talks/bc4.pdf
// Kimberling, problem 13.  https://oeis.org/A131388 (clarified rule)
const assert = require('node:assert/strict');
const morph = s => Array.from(s, c => ['', '12', '23', '14', '32'][+c]).join('');
const block = 8192; // image length after 13 substitutions
const order = block / 2;
function pairs() {
  // Every adjacent pair after substitution lies within the image of an old pair.
  // 12 occurs. Close under substitution to capture all pairs in every prefix.
  const set = new Set(['12']);
  for (const s of set) {
    const t = morph(s);
    for (let i = 0; i + 1 < t.length; ++i) set.add(t.slice(i, i+2));
  }
  return [...set].sort();
}
// A Hankel determinant of order n reads 2n-1 symbols. For n <= 4096 these
// lie in at most two consecutive 8192-letter blocks, regardless of the shift.
function checkPair(pair, p) {
  assert(Number.isSafeInteger(p*p) && p > 4);
  for (let d = 2; d*d <= p; d++) assert(p % d !== 0);
  let word = pair;
  while (word.length < 2*block) word = morph(word);
  const size = word.length;
  assert.equal(size, 2*block);
  let a = new Float64Array(size).fill(1), b = Float64Array.from(word, Number);
  let c = new Float64Array(size), prefix = new Float64Array(size);
  // a, b, c hold consecutive orders n-2, n-1, n. D_0 = 1, D_1 = letter.
  // Desnanot-Jacobi: c[k]*a[k+2] = b[k]*b[k+2] - b[k+1]^2.
  // Every product of residues is exact in JS because p^2 < 2^53.
  for (let n = 2; n <= order; n++) {
    const len = size-2*n+2;
    let product = 1;
    for (let k = 0; k < len; k++) {
      prefix[k] = product;
      product = product*a[k+2] % p;
    }
    // Batch inversion in the prime field. Never divide by a zero residue.
    assert(product !== 0);
    let inv = 1, base = product;
    for (let e = p-2; e; e >>= 1) {
      if (e & 1) inv = inv*base % p;
      base = base*base % p;
    }
    assert.equal(inv*product % p, 1);
    for (let k = len-1; k >= 0; k--) {
      const diff = (b[k]*b[k+2] - b[k+1]*b[k+1]) % p;
      c[k] = (diff < 0 ? diff+p : diff)*(inv*prefix[k] % p) % p;
      if (c[k] === 0) return {n,k}; // inconclusive, retry whole block
      inv = inv*a[k+2] % p;
    }
    [a,b,c] = [b,c,a];
  }
  return null;
}
function kimberling(N) {
  const used = new Uint8Array(3*N), pos = new Uint8Array(2*N), neg = new Uint8Array(2*N);
  let x = 1, minNeg = 1, minPos = 1, last = 0, run = 0;
  const longest = [0,0], initial = [1];
  used[1] = 1;
  for (let k = 2; k <= N; k++) {
    let h = minNeg;
    while (h < x-1 && (neg[h] || used[x-h])) h++;
    if (h < x-1) {
      neg[h] = 1;
      while (neg[minNeg]) minNeg++;
      h = -h;
    } else {
      h = minPos;
      while (pos[h] || used[x+h]) h++;
      pos[h] = 1;
      while (pos[minPos]) minPos++;
    }
    x += h;
    assert(x > 0 && x < used.length && Math.abs(h) < pos.length && !used[x]);
    used[x] = 1;
    if (k <= 16) initial.push(x);
    run = h*last > 0 ? run+1 : 1;
    last = h;
    const sign = Number(h>0);
    longest[sign] = Math.max(longest[sign],run);
    if (run >= 3) throw Error('Check sign run ending at '+k);
  }
  assert.deepEqual(initial,[1,2,4,3,6,10,8,5,11,7,12,19,14,22,16,9]);
  console.log('Kimberling', {N, lastTerm:x, longestNegative:longest[0], longestPositive:longest[1]});
}
kimberling(100000);
const all = pairs();
assert.deepEqual(all, ['12','14','21','22','23','31','32','41','42']);
for (const pair of all) {
  let passed = false;
  for (const p of [94906249,94906247,94906219,94906213,94906171,32452843,49979687,67108859,86028121,67867967,15485863]) {
    const zero = checkPair(pair,p);
    if (!zero) {
      console.log('PASS',pair,p);
      passed = true;
      break;
    }
    console.log('Retry (modular zero only)',pair,p,zero);
  }
  assert(passed,'Inconclusive for '+pair);
}
console.log('Shallit #9: nonzero for every shift, orders 1 to',order);
