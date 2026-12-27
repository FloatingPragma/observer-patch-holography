// Private Janus Normals operation for the pinned full-sphere Collider.
import { SIDE, OPP } from "./janus-tables.js";
const axes = Array.from({length: 12}, (_, i) => i).filter(i => i < OPP[i]);
const pairs = axes.flatMap((i, k) => axes.slice(k+1).map(j => [i,j]));
const dot = (i,j) => i === j ? 1 : i === OPP[j] ? -1 : SIDE[i][j]/Math.sqrt(5);
const sign = x => Math.abs(x) < 1e-8 ? 0 : Math.sign(x);
const triple = (i,j,k) => {
  const [a,b,c] = [i,j,k].map(t => [0,1,4].map(z => dot(t,z)));
  return a.reduce((r,x,l) => r+x*(b[(l+1)%3]*c[(l+2)%3]-b[(l+2)%3]*c[(l+1)%3]),0);
};
const volume = Math.sqrt(triple(0,1,4));
const projections = Array.from({length: 12}, (_, q) =>
  pairs.map(([i,j]) => triple(q,i,j)/(volume*2/Math.sqrt(5))));
const menu = projections.map(row => {
  const result = [[],[]];
  row.forEach((v,i) => {if (sign(v)) result[Number(Math.abs(v) > .7)].push(i);});
  if (result.some(group => group.length !== 5)) throw Error("Probe count");
  return result;
});

export function drawNormal(rng,q) {
  let size = 1n, ticket = 0n;
  const small = t => (3n*size-2n*t)**2n > 5n*size*size;
  do {
    rng.bits64();
    size <<= 64n;
    ticket = (ticket << 64n) + (BigInt(rng.high) << 32n) + BigInt(rng.low);
  } while (small(ticket) !== small(ticket+1n));
  let j;
  do j = rng.u32() >>> 29; while (j >= 5);
  return menu[q][Number(!small(ticket))][j] + 15*(rng.u32() >>> 30);
}

export function sideNormal(q, ticket) {
  return sign(projections[q][ticket%15])*(Math.floor(ticket/15)&1 ? 1 : -1);
}

export function answerNormal(p, ticket, previous, hand, paired) {
  const side = sideNormal(p,ticket);
  const tie = paired && previous >= 0 && !sideNormal(previous,ticket);
  if (side && !tie) return side;
  const [i,j] = pairs[ticket%15];
  const bits = Math.floor(ticket/15);
  const a = previous < 0 || (tie && !side) ? 0 :
    hand*sign(dot(p,i)*dot(previous,j)-dot(p,j)*dot(previous,i));
  return (a || (bits&2 ? 1 : -1))*(bits&1 ? 1 : -1);
}
