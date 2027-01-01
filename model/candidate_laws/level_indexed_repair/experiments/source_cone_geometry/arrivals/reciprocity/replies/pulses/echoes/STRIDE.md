# Can a clock recover the marks between two samples?

**774 recovers every omitted position from two coarser records. At 197 the same procedure loses a phase.** The comparison selects a way to interpolate the sampled words if a quantum description must preserve their sharp positions. There is no measurement between successive ordinary dispatches.

These are readings of level-indexed repair v0.1. The final law remains open. [Plan](STRIDE_PLAN.md) · [Books and fingerprints](WINDING.md) · [Reader](stride.py) · [Two possible modular clocks](MODULAR.md)

## 2a · Separate what predicts from what scores

Take the 560 gaps in each of four openings and 720 in each of two others, starting after dispatch 120. At 774 keep only the two input bits at marks \(m,2m,\ldots,110m\). Use stride \(m=2\), then 4. Each stream has 110 letters. The shortest repeating words with two complete copies have periods 3 and 55. Their joint phase has period \(n=165\).

Forecast every later pair of bits and the total receipt increment, including one regular payer. For scoring a hidden position read the two trailing windows on its own residue class modulo \(m\). Look up this pair in the table made from the retained samples. This dates the hidden mark without its ordinal in the ordinary sequence. The reader needs the dividers and which samples to keep. This is a retrospective test on books whose periods were known. The two samplings overlap.

| Observer | Stride | Phase advance per ordinary gap | Omitted positions recovered | Later retained positions recovered |
|---|---:|---:|---:|---:|
| 774 | 2 | 83 | 1,180 of 1,180 | 1,180 of 1,180 |
| 774 | 4 | 124 | 780 of 780 | 260 of 260 |
| 197 | 2 | No root on the sampled cycle | 0 of 1,180 | 1,180 of 1,180 |

All the predicted bits and totals at 774 agree. These comparisons reuse overlapping windows. They test phase registration and continuation on these preparations.

## 1 · Why the two outcomes differ

The retained shift is one step on a single cycle. Any deterministic \(m\)-th root commutes with the shift and is fixed by where it sends phase zero. It must translate by a constant \(\ell\) satisfying \(m\ell=1\bmod n\). At 774 this gives the two advances in the table. The calculation uses no fit to the omitted readings.

At 197 the sampled period is 84. No translation on this even cycle is a square root of the shift. The eight-gap word from 770 contains three omissions. Splitting the word in two by parity gives unequal omission counts, so the two four-letter windows cannot be rotations. Every omitted position lies outside the retained table. The full clock with 168 phases can keep this information.

## 2a · What the intermediate marks require of a modular model

Suppose a model of 774 uses one sharp memory position per sampled phase. Give a retained step duration \(m\tau\) and assume the intervening marks divide it equally, as in the [local clock comparison](README.md). Use the [controlled dial construction](MODULAR.md), grouping the receipts of each \(m\) successive ordinary gaps. The controlled change of basis is diagonal in memory position and leaves all its probabilities unchanged.

In the Fourier basis of the sampled memory, write the phases accumulated at one retained step as
\[
  2\pi(a+n b_a)/n,\qquad 0\le a<n,\quad b_a\in\mathbb Z.
\]
We omit a common phase. All these branches implement the same sampled shift. From a sharp memory position, the probability of displacement \(\ell\) after one ordinary gap is
\[
 \left|\frac{1}{n}\sum_a
       \exp\left[\frac{2\pi i}{mn}(a+n b_a-m\ell a)\right]\right|^2 .
\]
For \(b_a=0\) the terms repeat in groups of \(m\) roots of unity. Both strides divide \(n-1\), and \((m\ell-1)/n\) is coprime to \(m\). One term survives the sum and the probability is \(1/165^2\). This choice cannot implement the required deterministic root.

For probability one all terms must have the same phase. Subtract a common integer from the \(b_a\) to set \(b_0=0\). Then
\[
 a+n b_a\equiv m\ell a\pmod{mn}.
\]
Thus all lifted indices must be distinct multiples of \(m\). Their span is at least \(m(n-1)\), attained by \(a+n b_a=m(\ell a\bmod n)\). This choice gives the correct shift at every omitted mark. It has exactly the log-weight span of the ordinary construction, since the sampled time increment is \(m\) times larger. Choosing the narrowest spectrum from the retained readings alone would shrink that span by \(m\).

This is a constraint on an exact representation of the recorded shift. The observed histories are not independent samples of a quantum position measurement. A classical translation also predicts the recorded positions. Adding whole multiples of \(mn\) to any lifted indices preserves all ordinary samples. The test leaves the intervening motion below that resolution undetermined.

Run `python -IBS stride.py` here to replay the comparison.
