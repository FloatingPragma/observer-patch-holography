// Select probes by fair coins, a stopped up/down walk and uniform ports.
function mark(rng) {
  let height = 1;
  while (height > 0) {
    let move;
    do move = rng.u32() >>> 30; while (move === 3);
    if (!move) return true;
    height += move === 1 ? -1 : 1;
  }
  return false;
}

export function probes(rng, opp) {
  return Array.from({ length: 6 }, () => {
    const q = rng.below12(), bits = rng.u32();
    const on = (rng.u32() >>> 31) === 1 && mark(rng);
    let probe;
    do probe = rng.below12(); while ((probe === q || probe === opp[q]) !== on);
    return { q, bits, probe };
  });
}
