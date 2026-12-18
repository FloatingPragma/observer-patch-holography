# Does a growing survey show expansion?

**2a · Observer measurements.** In Unison Loom, suppose adjacent
writes mark equal intervals of optical time. If the hand has a
fixed proper frequency and a common de Sitter clock conversion,
the signs constrain the factor by which the separation of fixed
neighbours changes over 24 writes. A conditional 95% outer interval
is **0.7868 to 1.1546**. It includes no change. This precision needs
the calibrated link transport. The signs requiring no evolved links
leave the entire tested range within the outer interval.

**2b · Agreement.** Receivers 0 and 79 on level 1, or 0 and 319 on
level 2, compare the same [eight deliveries](manifest.json) after
settlement. A growing record reaches more homes. The calculation
below measures a possible change of clock rate while keeping the
homes fixed. No outward motion or common optical sampling has been
established. Loom is a candidate. The final law remains open.

[Calculation](expansion.py) · [Bounds and controls](expansion.json)
· [Checks](test_expansion.py) · [Clock calibration](CLOCK_FIT.md)
· [Electric calibration](STEP.md)

## What a comoving observer would record

The [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2009),
**prop:pair-history-clock**, gives the expanding branch if matched
signals determine a balanced optical chart, comoving clocks follow
the limiting current's modular flow, their rates agree at three
labels or the observers fall freely there, and the growth condition
holds. Here is a test of a consequence with two extra identifications.

1. Each home supplies a fixed comoving address. Its active writes
   (three local appointments apiece) sample the same optical step.
   Align the first openings for this comparison only and give that
   opening the local label 0. The endpoint is \(T=24\).
2. The incoming hand at each home accumulates phase at the same
   constant rate in proper time. The instrument and transport are
   as in the [sign test](HAND_CLOCK.md).

Write \(W=dt/d\tau\) for the optical rate of a comoving clock.
On the expanding branch \(W\) is affine and decreasing. For fixed
comoving separation the proper distance is proportional to \(1/W\).
Define
\[
 G=D(T)/D(0),\qquad \gamma=1-1/G,\qquad
 W(t)=W(0)(1-\gamma t/T).
\]
Thus a hand with opening phase rate \(\theta\) per optical write
records an integrated phase between reset \(u\) and read \(v\)
of
\[
 \theta F_{uv}(\gamma)=
 \theta\int_u^v \frac{dt}{1-\gamma t/T}
 =\theta\frac{T}{\gamma}\log\frac{1-\gamma u/T}{1-\gamma v/T}.
\]
Use \(F_{uv}(0)=v-u\). The rivals include contraction and constant
scale. Allow \(1/4\le G\le4\) and \(0\le\theta\le2\pi\).
This bound is on the initial rate. Longer spans may wind repeatedly.

## The measured signs

Keep every level 2 sign through local write 24. Every crossing causes
a measurement and reset in that write. Each hand's phase increments
therefore come from one origin. Its final analyser can be elsewhere.
Use the actual sign, the opening differences and the transaction
history. Under the stated detector law, conditioning on those
differences and transactions leaves independent sign draws. The
nonlinear link calculation predicts transport without using the
sign outcomes. Vary only the phase conversion. As a separate control,
keep first-write signs and the later signs of hands that stayed home.
This subset needs no evolved links. Both tests are retrospective.

| Level 2 readings | Signs | 95% outer interval for G | Gain against halving | Gain against doubling |
|---|---:|---:|---:|---:|
| Calibrated transport | 5,272 | 0.7868–1.1546 | ≥35.74 | ≥44.50 |
| Omit longest settlement 6093 | 3,919 | 0.7768–1.1963 | ≥28.44 | ≥33.84 |
| No evolved links | 736 | 0.25–4 | ≥−0.34 | ≥0.09 |
| No evolved links, omit 6093 | 549 | 0.25–4 | ≥−0.37 | ≥−0.07 |

Gains in nats compare a constant-rate prediction fitted on level 1
with each alternative at its most favourable normalization. The
references are 0.52534 and 0.58119 radians per write, respectively.
The large gains test a change in the phase clock with the link
response fixed. Assigning the same time variation to the link
dynamics as well would require a different calculation.

### Continuous comparison

For observed signs use the probabilities
\(p_i=A_i+\operatorname{Re}(B_i e^{-i\theta F_i})\), taking
\(A\mapsto1-A, B\mapsto-B\) for a minus outcome. See the
[origin convention and likelihood](CLOCK_FIT.md). If Q is the frozen
reference probability of the outcome vector and L is a proposed
probability, \(E_L[Q/L]\le1\). Invert \(L\ge0.05Q\) for a set of
coverage at least 95% under that proposal. Report its outer extent
in G. The four panels overlap and have separate coverage.

For a parameter rectangle centred at \((\theta,\gamma)\), with
half widths r and s, put \(w=v/T\) and
\(m=\min(1,1-(\gamma+s)w)\). The phase has linear part
\(F\,\delta\theta+\theta F'\,\delta\gamma\) and remainder at most
\[
 E=(v-u)(rsw/m^2+\theta s^2 w^2/m^3).
\]
This follows by differentiating the integrand twice. Let
\(h=rF+s\theta F'+E\), and \(b=p'/p\) at the centre, with
the derivative taken in phase. The log tangent bounds the increase
in joint log likelihood by
\[
 r|\textstyle\sum bF|+s\theta|\textstyle\sum bF'|
 +\sum (|b|E+|B|h^2/(2p)).
\]
Also cap each probability by \(\min(A+|B|,p+|B|h)\). Discard a
box only when an upper bound misses the acceptance threshold, with
\(10^{-7}\) nats of numerical slack. Bisect both coordinates through
depth 12, visiting the extreme boxes first. For fixed G use 7,200
opening-rate cells, include the upper endpoint and subdivide loose
cells up to eight times. Computations use floating point.

## An electric comparison without link replay

A separate proposed standard is the amount of electric change per
unit of force. Test whether this gain follows the same conversion,
allowing its own arbitrary nonnegative opening gain \(k\). This is
an extra physical hypothesis. A conformal wave equation could retain
a constant gain in optical time even in an expanding description.

Use the [paired electric and loop reports](STEP.md) on level 2
through the same window. Let \(o\) be the opening average, \(c\)
the closing report, J the recorded transfer and \(z\) the measured
loop combination with orientation matrix B as in that test. Use
writes \(i=1,\ldots,23\), each with a next opening. Let L be the
running sum matrix and \(D=L^{-1}\). Choose weights from the
independent closings
\[
 U=L^T(I+LL^T/4)^{-1}(c-LJ).
\]
Form, by taking dot products over seams at each write,
\[
 a_i=U_i\cdot(D o_{2:24}-J)_i,\qquad b_i=-(U_i B)\cdot z_i.
\]
The first difference uses the preparation's zero initial electric
mean. The tested gain is \(k f_i\), with
\(f_i=F_{i-1,i}(\gamma)\). Under that hypothesis the mean of
\(a-k\operatorname{diag}(f)b\) vanishes conditional on the
contrasts, transactions and closings. Its covariance is
\[
 V+k^2\operatorname{diag}(f_i^2 P_i),\quad
 V_{ij}=(U_i\cdot U_j)(DD^T)_{ij}/s,\qquad
 P_i=13\|U_iB\|^2/(25s),\qquad s=1/3.
\]
Here s denotes meter precision. The paired Gaussian errors make
the result exact for the specified mean model. In particular the
opening average error is independent of the difference used in
repair. No sign values weight this test.

Sum independent settlements, then project onto the constant and a
linear ramp from −1 to 1. At fixed k and G the squared length in
the inverse projected covariance has a chi-square law with two
degrees of freedom. Minimize it over k, including zero and the
limit at infinity. The quotient of two quartics has finitely many
stationary points here. The chi-square upper tail at this minimum
is a conservative p value for each fixed G.

| G | 0.25 | 0.5 | 1 | 2 | 4 |
|---|---:|---:|---:|---:|---:|
| All four | 5.39×10⁻⁸ | 0.00070 | 0.357 | 0.564 | 0.00386 |
| Omit 6093 | 0.000020 | 0.0126 | 0.653 | 0.477 | 0.00717 |

On the four settlements the force reader rejects halving and a
fourfold increase even at 0.01 per entry for this five-value menu.
It allows constant gain and doubling. The larger p value at doubling
does not select expansion.

## A remaining ambiguity and a return test

For every \(G>1\) one can place equal proper ticks \(j=0,\ldots,T\)
at optical labels
\[
 t_j=T(1-G^{-j/T})/(1-1/G).
\]
Then \(F_{t_j,t_{j+1}}\) is constant. Without independent optical
labels, both a steady hand and a steady force gain per proper tick
can describe all their original readings unchanged. Even with fixed
labels a time-dependent frequency can cancel the proposed lapse.

A useful check is a repeated light return to home 0 from the **same**
comoving relay. In flat expanding slicing with constant positive H,
equal comoving round trips with negligible turnaround require
\(e^{-H\tau_{\rm send}}-e^{-H\tau_{\rm receive}}\) to repeat.
Two equal positive proper durations at different send times fail
this equality for every \(H>0\). The [matched ancestry paths](RELATIVISTIC_CLOCK.md)
through home 119 on L2-6093 yield equal 18-write spans starting at
2 and 3. Using them as exact light returns and equal writes as exact
proper durations would exclude expansion under these assumptions.
They trace commitments. [Distant loop reports](FIELD_TAG.md) supply
a dependence check, leaving an independently timed light reply open.
Thus neither the growth of the surveyed set nor these clock bounds
establishes the positive growth premise of the paper.

~~~sh
python -B -m model.candidate_laws.unison_loom.expansion
python -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_expansion.py
~~~
