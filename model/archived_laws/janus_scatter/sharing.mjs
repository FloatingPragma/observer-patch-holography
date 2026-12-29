const sign = page => page & 2 ? 1 : -1;
export function incoming(word, slot) {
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
      let shift = rule === "fixed" ? 1 : Math.sign(u[0]+u[1]+u[2]);
      if (rule === "alternating") {
        const tags = heard.map((word, i) => {
          if (u[i] > 0) return 0;
          if (!word[0]) return word[1+back[i]] & 1 ? 1 : -1;
          return sign(word[1+2*((back[i]+word[0]+3)%3)]);
        });
        const occupied = tags.filter(Boolean);
        shift = occupied.length === 1 ? occupied[0] : -1;
        tags.forEach((value, k) => {
          if (value) signs[2*((k+shift+delta+6)%3)] = -value;
        });
      }
      for (let i = 0; i < 3; i++) {
        const input = (i-delta-shift+3)%3;
        signs[2*i+1] = u[input] * signs[2*((i+1)%3)] * signs[2*((i+2)%3)];
      }
    },
  };
}
