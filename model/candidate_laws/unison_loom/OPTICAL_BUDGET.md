# Can uneven clock intervals rescue the direct conversion?

**On four Loom histories, the first signs turn too far for
the electric response left after them.** This challenges
the [direct modular conversion](MODULAR_CLOCK.md) even with
unequal later periods, different starting dates and moving
hands. It assumes that the same expanding chart times both
readings and that a corner's response per unit optical time
cannot increase above its initial value.

[Reader](optical_budget.py) · [Separate checks](test_optical_budget.py)
· [Finite inequalities](OpticalBudget.lean)
· [Equal periods](LOCAL_OPTICAL.md) · [Exchanged hands](EXCHANGE.md)

## 1 · What is available to the two observers?

Homes 0 and 319 compare the same four complete level 2
[deliveries](manifest.json), SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
Use the paired electric readings through 165, 87, 66 and
44 active writes respectively. Count each pair once.
Use only the first hand signs. This avoids any estimate
of later link rotations or of the clock rate on level 1.

Keep the [electric calibration](BALANCE.md). At each seam
the opening average o and closing c read the incoming and
outgoing central electric values with independent Gaussian
errors of variance three. Condition on the preparation,
differences of opening pulses, transfer record J and stopping
decisions. The errors of the opening averages must retain
their stated law given those records and the closings.
Assume the conditional sign law below still holds given the
electrical panel. The calibration and these independence
assumptions enter the comparison.

## 2a · Bound the total remaining interaction

Let C be signed ring incidence and \(B=C\,\mathrm{diag}(6/\deg)\).
Take the first incoming electric value to be zero. At each
write i from zero, its change is \(J_i-B(b_i z_i)\), with
products inside the parentheses taken corner by corner.
Allow a separate nonnegative weight \(b_{if}\) at every
write and corner. Only the initial comparison uses the
signed force from the [prepared links](local_optical.py).
At every later write allow any
\[
 |z_{if}|=|2\Im\operatorname{tr}_3 W-3\Im\operatorname{tr}_2 W|/5
 \le 12/5
\]
by unitarity. Ask how small R can be if at every corner
\(\sum_{i\ge1} b_{if}\le R b_{0f}\).
The last active change has no following opening. Dropping
its nonnegative cost preserves this necessary condition.

Write \(Y_i=\sum_{j\le i}J_j-o_{i+1}\).
Choose one seam vector V and later vectors \(W_i\) with
\[
 (V^\top C)_f z_{0f}\ \ge\ \max_{i\ge1}|(W_i^\top C)_f|.
\]
Set \(A=V^\top Y_0\) and
\(N=\sum_{i\ge1}W_i^\top(Y_i-Y_{i-1})\).
The conditional mean of A is nonnegative. At each corner,
the mean contribution to N is bounded by the maximum on
the right times \(12R b_{0f}/5\) times the same positive
column scale \(6/\deg f\). Hence
\[
 \mu_N\le(12/5)R\mu_A .
\]
This covers arbitrary allocation of the later interaction
among writes, even a different allocation at each corner.

### How to choose the vectors before scoring

Orient the rings with signs s such that \(Cs=0\). Put
\(M=C\,\mathrm{diag}(s)\), \(P=M(M^\top M)^+\).
Centre the signs of \(s_f z_{0f}\) by subtracting their
mean to obtain v. Propose \(V=Pv\). To choose later weights
replace the openings in Y by the corresponding closings,
project with \(P^\top\), smooth in time with a reflected
Gaussian of width two writes and take the signs of successive
differences. At each time subtract their weighted mean with
weights \(|v_f z_{0f}|\). Divide by the larger of one and
the maximum absolute entry. Multiply each component by
\(0.9999|v_f z_{0f}|\) and apply P.

Round the coefficients before applying M, to multiples
of \(2^{-32}\). Both filters thus lie exactly in the
loop space.
Check the displayed inequality at all 648 corners by integer
arithmetic using signed lower magnitudes from the 224-bit
initial loop enclosures. Only this inequality and the
separation of guide from scoring errors matter for validity.
The remaining statistics use floating point. The tests
rebuild the score using the opposite transfer reports, time
differences of the openings and independent matrix traces.

The standard deviations are \(\sqrt3\|V\|_2\) and
\(\sqrt3\|\mathrm{diff}(0,W_1,\ldots,W_n,0)\|_2\) over all
entries. Raise A and lower N by four standard deviations
each plus \(10^{-7}\). If both adjusted values are positive,
\(R\ge R_* = N_\mathrm{low}/(2.4 A_\mathrm{high})\).
Otherwise give no duration bound. A constant residual or the
reversed guide on L2-9093 gives no bound.

## 2b · From the remaining interaction to the first signs

Use the expanding flat chart of the
[paired clock proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010).
Let \(G=HT_0>0\) be expansion over the first comoving
interval. It can differ between settlements. Measure dates
in units of \(1/H\) from a corner's start, so \(g_0=0\),
\(g_1=G\). A fixed optical standard gives interval weight
\(b_{if}=m_f(e^{-g_i}-e^{-g_{i+1}})\).
Allow any initial multiplier and any later reduction in it.
The sum after the first interval is at most \(m_f e^{-G}\)
by cancellation at all intermediate dates, however uneven
the intervals. Thus \(R=1/(\exp G-1)\) suffices and
\(G\le\log(1+1/R_*)\). Add \(10^{-8}\) to the upper limit.

| History | First A ± one standard deviation | Later N ± one standard deviation | Lower R | Upper G |
| --- | ---: | ---: | ---: | ---: |
| L2-6093 | 41.48 ± 10.08 | 1504.68 ± 115.83 | 5.304 | 0.17271 |
| L2-7093 | 25.86 ± 10.76 | 799.04 ± 80.30 | 2.890 | 0.29715 |
| L2-8093 | 44.92 ± 11.31 | 562.94 ± 75.51 | 1.205 | 0.60405 |
| L2-9093 | 36.09 ± 11.36 | 607.25 ± 62.96 | 1.816 | 0.43864 |

Give each home a first comoving span at most \(T_0\).
With common starts, any timelike trip within that span
has proper duration at most \(T_0\). With independent starts
\(t_i\), a trip from i to j has at most \(T_0+t_j-t_i\).
The first exchanged hands permute the measured homes. Sum
around each cycle of length L. Offsets cancel and every
duration is nonnegative, so each trip lasts at most
\(L T_0\). Count the entire cycle even when scoring only
the signs retaining charge.

For the supplied reference with triplet to doublet odds
three, direct conversion gives phase \(H\tau\log(3)/(2\pi)\).
Hence the unwrapped phase is between zero and
\(K L G_\mathrm{upper}\log(3)/(2\pi)\) with K equal to one.
Set L to one for common starts. Larger K tests faster clocks.
We never choose the number of completed turns.

### Test the bound on measured signs

For each first sign the [calibrated probability](clock_fit.py)
is \(b+\Re(c e^{-i\phi})\). The forecast p uses the supplied
pulse \(\pi/6\). Project p onto the probability interval for
the allowed phases to obtain q. Include internal extrema and
widen by \(10^{-9}\) on each side. Once the interval reaches
the supplied pulse, q equals p and that sign scores zero.
For an allowed probability r, the expected factor from
\(p/q\) on plus and \((1-p)/(1-q)\) on minus differs from
one by \((r-q)(p-q)/(q(1-q))\le0\).
Multiplication therefore gives a test of mean at most one
for the sign restriction given the electrical readings.
Subtract \(10^{-7}\) per history from the log score.

| Pooled signs | K = 1 | K = 2 | K = 4 | K = 8 |
| --- | ---: | ---: | ---: | ---: |
| 623, common starts | 28.51 | 22.28 | 12.84 | 4.32 |
| 207 retaining charge, common starts | 9.44 | 7.40 | 4.25 | 0.96 |
| 623, independent starts | 16.64 | 8.52 | 2.26 | 0.68 |
| 207 retaining charge, independent starts | 6.18 | 3.54 | 0.95 | 0.08 |

The last subset retains the same nonzero deviation from
one at departure and arrival. With common starts and one
percentage point of extra probability error, K equal to one
scores 23.32 and 7.94. These signs overlap the other panels.

### Does the result depend on the declared electric noise?

The [angular comparison](MOMENTS.md#check-the-whole-forecast)
shows extra scatter in a set of outward sums. If D takes
outward sums, \(DC=0\). The guide uses the closings only
through loop combinations and the dyadic scoring weights
annihilate every gradient \(D^\top h\). An additive change
of that form cannot affect these comparisons with the
contrasts and transfers fixed. This does not exclude other
noise changes.

Repeat the two direct tests with independent starts. Allow
an unknown common standard deviation \(\sqrt3\,s\) for the
two meters within the loop space of each history, keeping
independent isotropic Gaussian errors there. The closing
and next opening measure the same value. Project their
difference into the 161 orthonormal loop directions and
sum the squares over directions and pairs, divided by six.
The result divided by \(s^2\) has a chi-square distribution.
Use the lower 0.0005 quantile to give an upper limit on s
and add \(10^{-8}\). The tests recover the same squares by
removing the separate 319 home gradient directions.

| L2 | Sum divided by six | Degrees of freedom | Upper s | Upper G |
| --- | ---: | ---: | ---: | ---: |
| 6093 | 25767.79 | 26404 | 1.00221 | 0.17304 |
| 7093 | 13997.13 | 13846 | 1.02569 | 0.30583 |
| 8093 | 10721.54 | 10465 | 1.03569 | 0.63167 |
| 9093 | 6923.77 | 6923 | 1.02874 | 0.45174 |

The 623 signs score **16.32**. The 207 retaining charge
score **6.05**, below the threshold. Only the broader
comparison clears it under both noise assumptions.
The variance estimate can depend on the same errors.
On the event that it bounds the true scale, each meter
margin is at least the margin with the true scale.
Use a union bound for failures of this event.

Use \(\log 450=6.10925\ldots\) as threshold. The 20 pooled
tests cost at most \(20/450\) by Markov's inequality and a
union bound. For the electric comparisons allow 64 one-sided
four-sigma tails, covering the six smoothing widths in the
reader on four settlements for both statistics. Add 0.002
for the four noise estimates. The combined
allowance is below 0.05 for this family. The exploration is
retrospective. Other filters, thresholds and earlier uses of
the archive lie outside that allowance. The declared-noise
score of 6.18 clears the threshold by only 0.067.

The test challenges a joint interpretation. Increased
conversion per unit optical time, a different odds ratio,
longer first home spans than the field interval, or a hand
that measures an internal response can change the answer.
A steady chart with an independently specified hand rate
remains possible. No absolute duration or mass is calibrated.

~~~sh
python -B -m model.candidate_laws.unison_loom.optical_budget
~~~
