# Can a larger screen save the directional memory?

**Janus Scatter · Routed control · 2a · Observer measurements.** Even on all 80 homes together, less than 0.009 bit about the opening directions can reach newly authored words from entry 3 onward through the directional comparisons alone. This holds for arbitrary collective encodings at opening. It excludes forwarded copies, old pages and putting the message in the sign labels. These distinctions matter. The [date experiment](README.md) succeeds precisely because it uses the signs.

The result concerns this finite communication channel. It gives no bound on a different repair, matter stored in other records or the lifetime of an excitation continually refreshed by a source. The final law remains open.

[Plan](MEMORY_PLAN.md) · [Reader and bounds](memory.py) · [Counts and full-book digests](memory.json) · [Tests](test_memory.py)

## What the decoder gets

Give the observers all $M$ paths, three per home. Encode a message in an arbitrary joint distribution of the opening signed directions. Keep the same independent sign preparation under every message. Use the ordinary fresh masks, probes and requests of the Routed service. Disclose the whole sign transport including every route, even routes from before the chosen entry. This extra information is independent of the message. Keep all newly authored words starting at active entry $r$. Omit older words even if they arrive later.

Given the signs, each comparison sends its second answer to a single next slot and the routing is a permutation. The [single-path calculation](../AXIS.md#what-this-costs-in-memory) gives the channel from an opening direction $p$ to the first signed answer $j$ at entry $r$ on its path,
$$
K_t(j\mid p)=\frac{1+t\,p\cdot j}{12},\qquad t=9^{1-r}.
$$
Given all initial directions the paths are independent. The fresh requests' orientations are fair conditional on the signed answers. The second answers, other sign data and later words can then be generated without knowing the opening directions. Thus the array of first signed answers, in path order, is sufficient even for this enlarged decoder.

## How many bits can pass?

Every input gives the same row entropy. No output has entropy greater than $M\ln12$ in natural units, and independent uniform inputs attain that value. Subtract the conditional entropy and convert to bits. The maximum mutual information for one use of the whole screen is exactly
$$
C_r=\frac{M}{6\ln2}\left[f(t)+5f(t/\sqrt5)\right],\qquad
f(x)=\tfrac12\left((1+x)\ln(1+x)+(1-x)\ln(1-x)\right).
$$
A random encoder cannot increase it. An observer with fewer records has at most this information. For $r>1$ evaluate $f$ by its positive series $\sum_{k\ge1}x^{2k}/(2k(2k-1))$. After 20 terms its remainder is at most $x^{42}/(1-x^2)$. At $r=1$ use $f(1)=\ln2$ and the series for the oblique term.

## Which encoding gives the best chance to recover one bit?

Use equally likely alternatives. The optimal success probability is $(1+\mathrm{TV})/2$, summing the larger of the two probabilities at each output and dividing by two. By convexity it suffices to compare two deterministic arrays. For one coordinate fix the other outputs. The two arrays give likelihoods $aP_j$ and $bQ_j$ with nonnegative constants $a,b$. The two rows $P,Q$ are permutations of the same list. Opposite ordering maximizes $\sum_j|aP_j-bQ_j|$ since for $x\le y$ and $u\le v$
$$
|x-u|+|y-v|\le |x-v|+|y-u|.
$$
Taking the second input antipodal to the first attains this ordering for every $a,b$. Repeat on all coordinates. So reversing every single input together is optimal, including against codes with arbitrary correlations.

For the two opposite arrays the affinity of the output distributions is $A^M$, where
$$
A=\frac{\sqrt{1-t^2}+5\sqrt{1-t^2/5}}6 .
$$
Cauchy–Schwarz on the difference and sum of the square roots gives $\mathrm{TV}\le\sqrt{1-A^{2M}}$. The implementation computes $1-A$ by rationalizing each difference before using logarithms. This avoids rounding $A$ to one for very small contrasts.

| Homes | First retained entry | Capacity in bits | Upper bound on total variation |
| ---: | ---: | ---: | ---: |
| 20 | 2 | 0.17834 | 0.46835 |
| 20 | 5 | $3.36\times10^{-7}$ | 0.000682 |
| 80 | 2 | 0.71333 | 0.79286 |
| 80 | 3 | 0.00880 | 0.11009 |
| 80 | 11 | $4.75\times10^{-18}$ | $2.57\times10^{-9}$ |

Values are rounded up. On a hypothetical extension with the [Level 202 count](../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L20), $M=60\cdot4^{202}$. If every path undergoes the same independent comparisons and permutations, the capacity falls from about 4.288 bits at entry 65 to 0.05294 bit at entry 66. At entry 72 even the optimal bit has total variation below $5.10\times10^{-7}$, giving success below $0.500000255$. This is an implication of the channel and path count. No such sphere was run. The estimate does not depend on distances, an age or a conversion from receipts to physical time.

## A test on the complete releases

The [reader](memory.py) takes the delivered openings of home 0. If its first signed direction has a larger number than its opposite, it reverses the entire array. Only this normalized array goes to the decoder. On ordinary openings the discarded sign is a fair bit independent of the disclosed array. The decoder takes one entry's first answers and the contact permutations before that entry. It predicts the discarded bit. No other directional reading is admitted.

Let $i$ and $j$ be the excess counts favouring the disclosed array on aligned and oblique readings. At $t<1$ the log likelihood ratio is
$$
i\ln\frac{1+t}{1-t}+j\ln\frac{1+t/\sqrt5}{1-t/\sqrt5}.
$$
Only $i=j=0$ gives a tie. The first ratio is rational and conjugating $\sqrt5$ to $-\sqrt5$ inverts the second. An equality of integer powers would therefore force both exponents to vanish. At $t=1$ any aligned reading identifies the alternative. If none occurs use the oblique count. The predicted success comes from the [specified binomial sum](MEMORY_PLAN.md), evaluated numerically.

| Homes | Entry | Correct | Tied | Wrong | Score | Predicted |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 1 | 768 | 0 | 0 | 1 | ≈1 |
| 20 | 2 | 527 | 3 | 238 | 0.68815 | 0.69075 |
| 20 | 3 | 397 | 8 | 363 | 0.52214 | 0.52203 |
| 20 | 5 | 377 | 6 | 385 | 0.49479 | 0.50027 |
| 80 | 1 | 256 | 0 | 0 | 1 | ≈1 |
| 80 | 2 | 213 | 0 | 43 | 0.83203 | 0.84024 |
| 80 | 3 | 136 | 0 | 120 | 0.53125 | 0.54397 |
| 80 | 11 | 112 | 0 | 144 | 0.43750 | ≈0.5 |

Give ties half credit. The simultaneous 95 percent radii are 0.06486 and 0.11234 under ideal bookings. All sixteen [recorded scores](memory.json) lie within their allowances. These samples cannot resolve the last-entry advantages. The small upper bounds come from the finite channel calculation.

A larger preparation can delay loss. To sustain directional information beyond the bound, some assumption must change. Possibilities include a continuing source, retention of a comparison through more than one word, or transmission in another channel. The subcase ruled out is passive transmission solely by these fresh directional comparisons.

## Replay

Set `KERNEL` as in the [replay guide](README.md#replay). From the repository root run

~~~sh
m=model.candidate_laws.janus_scatter.repair
python -m "$m.memory" "$KERNEL"
python -m "$m.memory" --report
~~~

Both complete series matched independent Python settlements and the [original digests](results.json). Rows of the memory archive give correct, tied and wrong counts per active entry. The report also evaluates the bounds.
