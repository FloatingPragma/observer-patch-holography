# What entropy follows from the same loop measurement?

**2a · Observer measurements and 2b · agreement.** Use the existing
[settlements](manifest.json), the [plan](RULER_PLAN.md) and active
origin writes 1 through 24 or settlement. Homes 0 and 79 or 319 can
repeat the calculation on their matched records. A new coarse receiver
can make entropy stationary against an independently defined *statistical*
area. The instruments and their calibrations matter. No independently
matched physical volumes or stresses were recorded.

[Restricted](rim.py) · [Expanded](aperture.py) · [Checks](test_rim.py)
· [Exact bound](Rim.lean) · [Volume](volume.py) · [Checks](test_volume.py)

## Which reports pass the gate?

In a [four-home row](CUT.md), use the hexagon at the corner of A
opposite the central contact AB. Take the first eligible row for
that corner. The input charges of A and B sum to \(2+\delta\) with
\(\delta=\pm1\). F is one if the discrepancy is at A immediately after
AB. D can read F at its first contact.

[Only 90 L2 admissions](rim.json) survived this restriction. In a
[second, wider analysis](aperture.json), assign one seam leaving each
hexagonal ring to AB, with A on the ring, plus two seams on the ring
as auxiliaries. All three roles have six choices. Each seam is an
option for at most six roles. Counting incidences gives Hall's
condition. The [matching](aperture.py) uses incidence before any
answers and never reuses a seam in two roles. Take all matched contacts
with odd incoming sum, using A's outgoing load for F. This wider
reader was chosen after the small sample. The panels overlap.

Use A's opening report minus the preceding closing report on AB,
or zero as the baseline on write one. Multiply by \(\sqrt s\)
to obtain d. Conditional on earlier load and contrast history and
eligibility before this encounter,
\[
 d=Z+\sqrt m\,N,\qquad F=1_{\delta Z>0},\qquad
 q=\Pr(F=1\mid d,\delta)=\Phi_{\rm N}\left(
 \frac{\delta d}{\sqrt{m(m+1)}}\right).
\]
Here m is 1 at opening and 2 thereafter. Z is the standardized
contrast from A's side. N is the standardized difference of the
opening mean and preceding close, independent of Z. Both are
standard normal. The formula follows by completing the square.
The receiver keeps d alone. Revealing the other side, the prior
close separately, other rings' complete settings or future
eligibility can change this conditional law.

At opening AB lies outside the six-edge product. At later writes
the incoming loop is already fixed by earlier comparisons. Thus
this ring can be specified before the split. Joint support of
the [opening questions](AXES.md) survives the wider gate. Put a
double at B, a nonadjacent vacancy outside the ring and singles
elsewhere. Each can remain in place until AB with positive probability
using only nonring contacts. All earlier ring contacts are between
singles. The unrestricted six contrasts and the one-sided setting
can vary independently there. This argument uses the family of
possible openings. Later coupled trajectories are checked at the
settings that occurred.

The reader counts every offer and releases the magnitude only on F.
Hence at fixed q the [single-question information](BLIND.md) per
offer gains a factor q. The full archives contain all reports. The
gate is a chosen reduction of the records. Fix a central direction
n, write \(v=r^2=1-(n\cdot x)^2\), and use other possible questions
for the [ruler](RULER.md). Different actual n give trials in their
own rotated frames. The statistical area is
\(A=\alpha qv,\ \alpha=4\pi C L^2\). Later v comes from the
[conditional loop forecast](READER.md) by taking one minus a quarter
of the squared mean trace. Observed loop values never set this radius.

## A finite entropy bound

For an admitted complex report b use \(H=\exp(-s|b|^2/2)\).
The two independent Gaussian errors of variance \(1/s\) give
\[
 E H^j=(1+j)^{-1}e^{-2sj(1-v)/(1+j)},\quad h(v)=E H .
\]
Use \(q_0=1/2,\ v_0=9/16,\ h_0=h(v_0),\
 c=h_0(1-sv_0),\ \lambda=1/2\). On each auxiliary seam use its
independent N as above. The signs give two fair bits. The first
magnitude gives \(U=2\Phi_{\rm N}(|N|)-1\), uniform independently
of the signs and the contrasted pulses. Using the AB noise would
leak information about F.

Show a blank inside and send the two bits outside if
\[
 U<\tfrac12+\lambda[F(H-c)-q_0 v_0 s h_0].
\]
Otherwise show the bits inside. This routing is an analysis of
accessible messages. It adds no write to the law. The blank probability
p replaces F by q and H by h in the threshold. At the reference p
equals one half. Inside entropy S and mean log multiplicity K outside
obey
\[
 S=-p\ln p-(1-p)\ln((1-p)/4),\quad K=p\ln4,\quad S+K\le\ln 8 .
\]
For \(\eta=\lambda s h_0\ln4/\alpha\), convexity gives
\[
 K-K_0-\eta(A-A_0)
 =\lambda q\ln4\,[h(v)-h_0-sh_0(v-v_0)]\ge0 .
\]
[Rim.lean](Rim.lean) proves the maximum of \(S+\eta(A-A_0)\)
is \(\ln8-K_0\), reached only at the reference on the closed unit
square. Every differentiable variation there satisfies \(S'+\eta A'=0\).
This uses the specified gate, conditional moments and bit routing.
It differs from the globally linear example of **prop:full-surface**
in the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex).
Changing the gain changes the coefficient. [D's native report](ROW.md)
alone has derivative \(\ln2\) per unit increase in inner probability
at its fair point. That derivative is independent of the loop radius.

## Measurements and sensitivity

In 2,057 eligible L2 comparisons, F was one 986 times. The one-sided
probabilities sum to 1,015.39 and gain 263.08 nats over half and
1,221.36 over reversal. These are sums of individual forecast scores,
without a claim of joint independence across disclosures. Given the
splits, there were 1,035 blanks against 1,022.33 ± 22.65 predicted,
and 249, 253, 258 and 262 of the four visible answers. Balanced pooled
counts do not show saturation at a single preparation.

On admitted reports regress \(H-h_0\) on \(h(v)-h_0\) through zero,
using inverse conditional variance. The reference predicts one and a
frozen radius predicts zero. The restricted L2 estimate is 0.73 ± 0.68.
The expanded one is 1.153 ± 0.212, or 1.167 ± 0.241 without L2-6093.
The blank bit alone gains just 0.76 nats over the frozen forecast
and 0.004 over half, falling to −0.43 over half without L2-6093.
The [tick counter](TICK.md) on precisely the 986 admissions gives
693 ticks. Conditional 95% bounds are 576–819 under the reference,
786–986 at unit magnitude and 434–711 for squared magnitude. The
last alternative still fits. These are pooled detector diagnostics.

## What changes at fixed volume?

In **prop:fisher-contraction**, let \(u=1-q,\ \chi=\arcsin\sqrt v\)
and \(B=\chi-\sin\chi\cos\chi\). In units \((C L^2)^{3/2}\) the
statistical volume is \(2\pi q^{3/2}B\). At fixed volume
\[
 -(qv)'_u=\Phi=v-\tfrac32 B\cot\chi=0.0968693
\]
at the reference. Keeping r fixed instead gives 0.5625.
The [calculation](volume.json) solves the matched volumes on each
side and differentiates both readers. For a data check fit the mean
of H to \(a+\beta(h(v)-h_0)\) allowing an intercept. Then
\(-K'_u=\lambda\ln4[a-c-\beta s h_0(v_0-\Phi)]\).
At nominal calibration this equals the entropy derivative. The
estimate concerns the exterior slope, without imposing saturation
on the fitted intercept.

| Variation | Predicted −K′ | Inferred on 986 admissions | Without longest |
|---|---:|---:|---:|
| Fixed statistical volume | 0.00967 | 0.00300 ± 0.01091 | 0.00031 ± 0.01236 |
| Fixed radius | 0.05616 | 0.05678 ± 0.00662 | 0.05380 ± 0.00768 |
| Fixed radius minus fixed volume | 0.04649 | 0.05378 ± 0.01007 | 0.05349 ± 0.01145 |

All entries are nats per unit u. Standard errors propagate the
two-parameter covariance at the reference model. Conditional on
contrasts and transactions, H errors in the panel are independent,
bounded and have the variances above. For each linear estimate with
weights w the JSON also gives a conservative 95% deviation radius
from Bernstein's inequality under the nominal model. With variance
V, \(b=\max_i|w_i|\max(h_i,1-h_i)\ln(40)/3\), this radius is
\(b+\sqrt{b^2+2V\ln(40)}\). It is 0.03139 for the fixed-volume slope.
There are only 101 opening admissions, giving 0.02850 ± 0.04405.

The raw detector distinguishes sensitivity to radius. The smaller
inferred slope still includes zero. The mathematical stationarity
result applies on this constructed statistical family. An independent
volume survey on physical clocks and a stress comparison on the same
regional events remain open in **thm:regional-einstein-bound**.
