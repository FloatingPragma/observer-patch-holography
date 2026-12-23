read(ask) {
    const signs = new Int8Array(this.n);
    let count = 0;
    for (const active of ask) if (active) count++;
    // One point and azimuth for each of two isotropic flags. The control
    // consumes both flags too, so both arms use the same proposals.
    const u = this.source.random(4*count);
    let at = 0;
    for (let i=0; i<this.n; i++) {
      if (!ask[i]) continue;
      const w = this.word.subarray(10*i,10*i+10);
      const odd = this.basis[i];
      const x = odd ? w[7] : w[6], y = odd ? -w[6] : w[7];
      const plus = Math.hypot(w[0]+x, w[1]+y)/Math.SQRT2;
      // Negative line of the reflection in this plane, up to scale.
      const a = (w[0]-x)/2, b = (w[1]-y)/2;
      w[0] = a;
      w[1] = b;
      w[6] = odd ? b : -a;
      w[7] = odd ? -a : -b;
      const minus = Math.hypot(...w);
      if (Math.abs(Math.hypot(plus,minus)-1)>1e-9) throw Error("non-unit input");
      let answer = 0;
      if (minus===0 || plus===0) {
        answer = minus===0 ? 1 : -1;
      } else {
        let best = -1;
        for (let j=0; j<PAIRS; j++) {
          const t = u[at+2*j], theta = 2*Math.PI*u[at+2*j+1];
          const c = Math.sqrt(t), s = Math.sqrt(1-t);
          // Coordinates of the incoming hand in the proposed orthonormal pair.
          const X = minus*Math.cos(theta), Y = minus*Math.sin(theta);
          const first = Math.hypot(c*plus+s*X, s*Y);
          const other = Math.hypot(s*plus-c*X, c*Y);
          const score = Math.max(first,other);
          if (t===0.5 || first===other || score===best) throw Error("unresolved bid");
          if (score>best) {
            best = score;
            answer = (first>other)===(c>s) ? 1 : -1;
          }
        }
      }
      at+=4;
      signs[i]=answer;
      if (answer===1) w.set(TEST[odd]);
      else for (let k=0; k<10; k++) w[k]/=minus;
    }
    return signs;
  }
