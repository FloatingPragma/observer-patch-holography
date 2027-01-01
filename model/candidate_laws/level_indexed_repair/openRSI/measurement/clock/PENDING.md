# One payment changes the calibration

**2a and 2b · bounded Level 202.** At F 663005, a payment at group 83 distinguishes [two openings that still agree on the aligned record at group 84](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/README.md#a-decision-on-group-84). What if an observer also receives that kind of payment bit alongside each [binary comparison](DIAGONAL.md)? With just that bit and one sign, three sharp settings rule out **every density matrix model that identifies equal public mixtures**, in any finite dimension. This happens even when equality is required only for mixtures agreeing on the enlarged reports.

## Which observer sees the bit?

Keep the [six distinct comparisons](EXPOSURE.md#which-records-give-the-transition-counts) in U's and V's books, once at their first eligible occurrences. For index $j$ the aligned pair becomes available at group $t=j+\ell$. F knows whether U was paid at group $t-1$. For lag two this is a pending payment. For lag one it belongs to the current pair. At each sampled endpoint release that bit $b$ together with one scored sign. It is a reading on the same endpoint. There is no resampling of dates. This is a retrospective test on F 663005 and 1727667, distinct from choosing a sample online.

Use just settings $Z,L,R$ (0,1,2) and their complements as preparations. Each entry has mass $1/4$ when $c_i=c_3$ and $1/8$ otherwise. The signed answer to column $g$ is $c_i g$ on the positive preparation and its negative on the complement. Either preparation has the same bit distribution. The [receipt replay](exposure.py) gives the following counts. The two entries at 7 are interchangeable for this table.

| Bit at 1, 2, 5, 6 and the two 7s | Lag one | Lag two | $8P(b=0)$ for Z, L, R |
|---|---:|---:|---|
| 1 1 1 0 and 0 1 | 128 | 48 | 3, 2, 3 |
| 1 1 1 0 and 1 1 | 0 | 80 | 1, 1, 2 |

On the equal mixture of the two signs of any one preparation the reported sign is fair even conditional on the bit and question. Two of these mixtures therefore agree on **every** public report. The third differs by one count in eight.

Another equality survives. Pool the three positive preparations with equal weights, or pool their three complements. At each entry the three signed masses sum to zero, since one has mass $1/4$ and the other two have the opposite sign with mass $1/8$. This works for every column and for both values of the bit separately. Hence these two pools give identical joint probabilities. Finally ignoring the bit gives signed expectations 1 on the matching test and $-1/2$ on each other test of the positive trine.

## Why no calibration of this kind can retain the bit

Let $\Omega_i$ and $D_i$ be the half sum and half difference of the two densities for preparation $i$. Sum over the bit to obtain the signed measurement $S_i$, a Hermitian contraction. Perfect prediction of the two opposite signs puts the two densities on its $+1$ and $-1$ eigenspaces. Thus

$$
 D_i=\Omega_i S_i=S_i\Omega_i,\qquad |D_i|=\Omega_i,\qquad
 \mathrm{tr}(D_i S_j)=-1/2\quad(i\ne j).
$$

Identifying equal public mixtures gives $D_1+D_2+D_3=0$. Relabel so $\Omega_1=\Omega_2=\Omega$ by the first equality of reports. Then $\Omega_3=|D_3|=\Omega|S_1+S_2|$. The positive observable $|S_1+S_2|$ has mean one in $\Omega$ by normalization and second moment $2-1/2-1/2=1$. Its variance vanishes. It equals the identity on the support of $\Omega$, forcing $\Omega_3=\Omega$. That would give the very same bit frequency, contradicting the books.

## Can common pooling remove the obstruction?

Take the same fixed mix of the two rows for all six preparations. The L and R bit frequencies still differ by $1/8$. If two frequencies coincide the preceding proof applies. Otherwise the three centers lie on one affine line, because each public center is specified by its bit probability alone and the middle report is a convex mixture of the extremes.

For each pair $i,j$, the real part of $\mathrm{tr}(\Omega S_i S_j)$ equals $-1/2$ at both corresponding centers, hence at every point on that line. Evaluate $\mathrm{tr}(\Omega(S_1+S_2+S_3)^2)$ at the middle center. The three squares contribute at most three in total, the cross terms minus three. Equality forces each square to act as the identity and the sum to vanish on the combined support. The same statements hold for the compressions to this support, taking the contractions there from the outset.

Write $\Omega_i=A+p_i B$ for bit probabilities $p_i$. The relation among the differences now gives $B\sum_i p_i S_i=0$. On this support the reflections sum to zero, so each pair has anticommutator $-I$. The square of the weighted sum is $\frac12\sum_{i<j}(p_i-p_j)^2 I$, which is invertible. Hence $B=0$, again impossible.

## What if F chooses dates as the payments arrive?

Use [the live instrument](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/README.md#choose-now-compare-later) instead. It accepts eight dates per setting, with a check on U before accepting the first 7. At any chosen delay from zero through four groups, release the original payment bit and the product of the original preparation sign with a queried column on the delayed code. On the complementary preparation keep the dates and negate the product. The caller gets one sign per question. F retains the original receipts.

This time the positive pool and its complement **can** be distinguished on individual openings. Compare the two pools of 24 answers for the question whose column is constant +1. The difference in probability of “bit zero and positive answer” is $s/24$.

| Missing payments per eight on Z, L, R | $s$ | Releases | Example at F 663005 |
|---|---:|---:|---|
| 2, 1, 2 | +1 | 208 | `01leaf` |
| 2, 2, 3 | −1 | 48 | `07four` |

In fact on all moving codes the three signed counts cancel even when separated by bit and by the full sequence of five codes. On the constant sequence of 7s the signed sum is $s$ for bit zero and $-s$ for bit one. The [live replay](exposure.py) checks these integers on every opening. The 32 free controls fail to complete the eight dates. Delay alone never separates these pools under this rule.

Now mix `01leaf` and `07four` equally for each preparation, keeping the opening label private. F and lag two are the same. The two residuals cancel for **every** delayed question, even jointly with the bit. The three centers have bit frequencies $2/8, 1.5/8, 2.5/8$. Each center again has a conditionally fair sign, so the middle center must be the average of the extremes. The affine-line proof applies with the immediate trine measurements. Thus one calibration identifying equal public mixtures cannot cover even these two live openings and their equal pool. The single-opening difference alone would not prove this. Releasing dates or an opening label could destroy the equality again.

## A second test that survives a different delayed question

Instead of a column of the delayed code, F can compare the retained sign to **U's individual payment at index $j+4$**, scoring payment as positive. This is available after $t$ on every admitted date. In the three positive lists together the number of agreements is **11 of 24**, versus **13 of 24** for their complements on every completed book. The equality of the signed pools fails even for the previous equal blend. The preceding proof using that equality no longer applies.

Nevertheless the live instrument still fails a different necessary condition. Keep the bit at $t-1$ public along with one sign. Allow **any** additional single-sign questions for which complementing the preparation keeps the dates and reverses the sign. Each center still reports a fair sign conditional on the bit. One additional raw bit, an opening label or two jointly released signs would require a fresh check.

Take any common blend of the live books, including a single opening. Let $x$ be the fraction with $s=-1$. The bit-zero counts per eight are $2,1+x,2+x$. On the immediate Z question, the corresponding **signed** counts at bit zero on the positive preparations are $2,1-x,-2-x$. These follow from the [selected dates](exposure.py). At 6 the Z,L,R preparation signs are $+,+,-$ and at 7 they are $+,-,-$.

Equality of just **one** pair of mixtures now requires

$$
 \Omega_Z=x\Omega_L+(1-x)\Omega_R .
$$

Compress all observables and effects to the support of $\Omega_Z$. This preserves all tests used on Z and on each preparation with nonzero coefficient. Write $Z,L,R$ for the three signed observables ignoring the bit. The real part of each pair product in $\Omega_Z$ is $-1/2$. For the pairs containing Z this follows from the sharp Z preparation. For $LR$ it follows by averaging the sharp L and R tests with the displayed weights, omitting a zero weight. Consequently the mean square of $Z+L+R$ is at most $3-3=0$. As before all three are reflections summing to zero on that support. Hence $X=(L-R)/\sqrt3$ anticommutes with Z.

Let $E$ be the effect for **bit zero and positive Z answer**. It satisfies $0\le E\le (I+Z)/2$, so it acts only on the positive Z eigenspace. For $i=L,R$ define the measurable number

$$
 d_i=\mathrm{tr}(D_i E)+\tfrac12\mathrm{tr}(\Omega_i E).
$$

Using $D_i=\Omega_i S_i$ and $ZE=E$ gives the required identity

$$
 x d_L-(1-x)d_R=\tfrac{\sqrt3}2\mathrm{tr}(\Omega_Z X E)=0.
$$

Indeed $\Omega_Z$ commutes with Z and $X$ exchanges the two eigenspaces. This uses only terms with nonzero coefficient. But the signed and unsigned counts give

$$
 d_L=\frac{1-x+(1+x)/2}{16},\qquad
 d_R=\frac{-2-x+(2+x)/2}{16},\qquad
 x d_L-(1-x)d_R=\frac{1+x-x^2}{16}\ge\frac1{16}.
$$

The denominator 16 comes from half the difference or half the sum of the two event frequencies per eight. This discrepancy holds for every single opening and common pool. It assumes exact sharp outcomes and exact mixture identification. It is not a noise tolerance for approximate sharpness.

## When can two raw payments restore a calibration?

Now also let F release U's payment at $j+4$ separately alongside the first bit and one scored sign. Keep the [individual payment question](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/live/WITNESS.md#a-single-delayed-question-about-the-three-preparations). Allow the six trine preparations and all their mixtures at **one fixed blend of openings**. The criterion above now has a sharp converse. A positive matrix model identifying all equal public mixtures exists **exactly when $x>0$**.

Here are the eight-date counts of the two raw bits in order 00, 01, 10, 11 from the [same replay](exposure.py). The sign of the preparation does not affect these counts.

| Lag, residual | Z | L | R | Books |
|---|---|---|---|---:|
| 1, positive | 2 0 0 6 | 1 0 0 7 | 2 0 0 6 | 128 |
| 2, positive | 0 2 2 4 | 0 1 1 6 | 0 2 2 4 | 80 |
| 2, negative | 0 2 2 4 | 0 2 1 5 | 0 3 2 3 | 48 |

For $x=0$, Z and R have identical centers even on both bits jointly, because the sign is conditionally fair there. The preceding proof still applies. For $x>0$ the two missing-payment counts are $(2,2),(1+x,1),(2+x,2)$ at Z,L,R respectively. The determinant of the two differences from Z is $x$. Thus these two measured rates and normalization determine the **total** weight of each antipodal pair.

To find the positive minus negative weight of each pair, use the three immediate trine expectations. Their response matrix has diagonal one and off-diagonal $-1/2$. Only the direction $(1,1,1)$ is invisible. The later agreement question sees precisely this missing distinction, since its positive-preparation expectations sum to $(2\cdot11-24)/8=-1/4$. All six mixture weights are therefore determined. Take those weights as a diagonal density in dimension six. Use the observed joint probabilities of each report on the six preparations as the diagonal entries of its effect. This realizes every mixture and identifies all equal public reports. It already works with classical labels.

In particular, at fixed lag two, the equal blend of `01leaf` and `07four` switches from exclusion to existence when the second raw payment becomes public. The result is exact. Small $x$ makes the inversion ill-conditioned. A calibration covering the whole family of individually selectable openings still fails on the first two rows. The model supplies no dynamics for coherent superpositions.

**Scope.** On the original six entries, restricting access to one scored comparison recovers the [sharp bound](DIAGONAL.md). Keeping it in F's own audit log is compatible with that restricted result. Making it part of the endpoint report changes the physical question. A record model that keeps additional labels and distinguishes some equal public mixtures can implement this census directly. The result excludes the joint assumptions of sharpness, ordinary mixing, positive matrix probabilities and identification of all equal reports on the given interface. It leaves open a different instrument, preparation-dependent sampling and an account with additional accessible comparisons. It does not exclude quantum mechanics.

Run `python3 -IBS exposure.py` for the two strata, the signed masses and the three measured columns on each mount. The 32 free controls have only four entries. They cannot supply this preparation.
