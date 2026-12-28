// Two unread turns take an oblique direction to its next port around u.
const heldPorts = Array.from({length:12}, (_,i) => i);
const heldNext = heldPorts.map(u => heldPorts.map(v => {
  if (v === u || v === OPP[u]) return v;
  const choices = heldPorts.filter(t => dot(u,t) === dot(u,v) &&
    dot(v,t) > 0 && sign(triple(v,u,t)) > 0);
  if (choices.length !== 1) throw Error("Ambiguous turn");
  return choices[0];
}));

export function held(u, r, q, pole, split, thin, rng, seed, index) {
  rng.seed(`held/${seed}/${index}`);
  const b = heldPorts.find(t => t !== u && dot(u,t) > 0);
  let turns = 0, closed = false, caps = 0, polls = 0;
  for (let j = 0; j < 2; j++) {
    let n = 0;
    for (; n < 512; n++) {
      polls++;
      const first = drawNormal(rng,b), second = drawNormal(rng,OPP[b]);
      const l = sideNormal(b,first), h = sideNormal(OPP[b],second);
      const a = answerNormal(u,first,-1,1,0) === l;
      const d = answerNormal(u,second,-1,1,0) === h;
      const gate = rng.u32() >>> 30;
      if (a && d && l < 0 && h < 0) break;
      if (l === h) continue;
      const open = split ? (j === 0 ? d && !a : a && !d) : j === 1 && !(a && d);
      if (!open) continue;
      if (h > 0) turns++;
      else if (!thin || gate === 0) closed = true;
    }
    if (n === 512) caps++;
  }

  // Change only the orientation bit so the latch is visible on the last page.
  const y = closed ? -1 : 1;
  const ticket = sideNormal(q,pole) === y ? pole : pole%15 + 15*(Math.floor(pole/15)^1);
  for (let k = turns%10; k >= 2; k -= 2) r = heldNext[u][r];
  const x = turns%2 && r !== u && r !== OPP[u]
    ? oddSign(u,r,ticket) : answerNormal(r,ticket,-1,1,0);
  return [x,y,ticket,caps,polls];
}
