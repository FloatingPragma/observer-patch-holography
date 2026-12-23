// Insert inside Weave.read after the sign draw, in place of its reset.
      const odd = this.basis[i];
      if (signs[i] === 1) {
        this.word.set(TEST[odd], 10*i);
      } else {
        const w = this.word.subarray(10*i, 10*i+10);
        // Keep the 0,3 component along (1,-i^odd) and the other three modes.
        const a = (w[0] - (odd ? w[7] : w[6])) / 2;
        const b = (w[1] - (odd ? -w[6] : w[7])) / 2;
        w[0] = a;
        w[1] = b;
        w[6] = odd ? b : -a;
        w[7] = odd ? -a : -b;
        let square = 0;
        for (const x of w) square += x*x;
        if (!(square > 0) || !Number.isFinite(square)) throw Error("null branch");
        const norm = Math.sqrt(square);
        for (let k=0; k<10; k++) w[k] /= norm;
      }
