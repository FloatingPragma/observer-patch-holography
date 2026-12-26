const sign = page => page & 2 ? 1 : -1;
function incoming(word, slot) {
  if (!word[0]) return sign(word[1+slot]);
  const i = (slot+word[0]+3)%3;
  return sign(word[2+2*i]) * sign(word[1+2*((i+1)%3)]) * sign(word[1+2*((i+2)%3)]);
}

export function sharing(rule, negatives) {
  return {
    opening(k, raw) {
      if (negatives === null) return raw;
      return negatives.includes(k) ? -1 : 1;
    },
    assign(heard, back, delta, signs) {
      const u = heard.map((word, i) => incoming(word, back[i]));
      const shift = rule === "fixed" ? 1 : Math.sign(u[0]+u[1]+u[2]);
      for (let i = 0; i < 3; i++) {
        const input = (i-delta-shift+3)%3;
        signs[2*i+1] = u[input] * signs[2*((i+1)%3)] * signs[2*((i+2)%3)];
      }
    },
  };
}
