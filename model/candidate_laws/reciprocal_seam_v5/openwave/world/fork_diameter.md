# Two clocks work where a single diameter fails

**2a · What the observers can calibrate.** Use the [five-home opening](fork_audit.md),
guard and isolated release. The negative probe at E and the neutral moving
single both come from the strict comparison. The positive probe is a separate
prepared control. Each new frequency uses fresh copies. Write $a,b,c,d$
for the neutral placement probabilities in A,B,C,D order. D's record
distinguishes AC, B, D. Its entropy at the uniform reference therefore has
differential $\log(2)\,d(b+d)$ for every probability transfer. Away from
that reference the entropy is nonlinear.

## Calibrate without measuring the entropy

Let $p$ be the first probability of the charge leaving E, $s=1-p$.
At completion of AB, before either outer contact, ask if the EA field is
still zero and if the AB field is nonzero. The events are disjoint.
Their probabilities are $s,p^2$ respectively, **for each placement**.
An outward charged hop at either contact has the same unit depth cost.
The first layer gives $p$, and only its hopped arm can cross AB.

Use two counters at the **uniform reference**. Each counts fresh attempts
through its first success, including that success.

* When the charge stayed home, count a success for the side to which
  the primary sent the neutral. B's incoming load at BD identifies that
  side before release.
* When the probe crossed AB, count a success for the side it exited, AC.
  If the probe reached A but stayed there, neither counter succeeds.

The reference side is fair. The two success probabilities are
$d_L=s/2+p^2$ and $d_R=s/2$. For each counter the renewal equation
$T=1+(1-d)T$ gives its mean $1/d$. On the strict probe these means
are **2.000604 and 3.997586** attempts. The clock rule is supplied. The
means can also be obtained directly from the two field frequencies.
Freeze these means before changing the mixture.

On other copies measure the frequencies $Y,X$ of any occupation on
AC, BD respectively just after their first turns. These are the incoming
expectations of the corresponding exchange terms divided by $g=\pi/4$.
Indeed the far end was fixed for each placement before that turn, so a
swap of unequal labels has zero overlap. Both labels can agree only at
two vacancies, and the turn preserves that event. The same argument
applies to AB, whose frequency we denote by $J$.

The independently calibrated score $F=Y/d_L+X/d_R$ obeys

$$
 F-F_A=\frac{2p(1+2p^2)}{s+2p^2}(b+d).
$$

The coefficient is 1.498943 on the strict probe. Multiplying changes
of the score by $\log(2)$ divided by this coefficient gives the first
entropy variation at the reference. This predicts the
contrast on all four pure inputs before observing either end.
Omitting the bridge event makes the two clocks equal and produces a
false C minus A contrast above .99. Recalibrating the side frequencies
on the changing mixtures would also change the question.

## Why these weights are forced

A neutral beside a vacancy hops with probability 1/2. Following the
distinct first-pass branches gives the entries below. For example, with
the neutral at A, BD is occupied if the probe crosses AB or if it stays
at E and the neutral crosses AB.

| Placement | $J$ | $Y$ | $X$ |
|---|---:|---:|---:|
| A | 1 | $ps+s/2$ | $p^2+s/2$ |
| B | 1 | $p+s/2$ | $p+s/2$ |
| C | $p$ | 1 | $p^2$ |
| D | $p$ | $ps$ | 1 |

EA exchange is constant. Each link's squared field at every matched
stop has constant mean across placements because each possible outward
charged path has a fixed hop probability independent of the neutral.
Neither contribution can repair a placement contrast.

For $H=L Y+M J+R X$ the identity
$(H_A+H_B-H_C-H_D)/2=sM$ forces $M=0$.
Then $H_C=H_A$ forces $Ld_L=Rd_R$, since the
two measured changes are exactly $(d_L,-d_R)$.
The B to D change gives the same equation with reversed signs.
For $0<p<1$ these weights are unique up to scale, including among
signed scores. At $p=0$, A and B agree on every row. At $p=1$,
B and C agree. Neither limit resolves the desired reading.

## 2b · A restriction on the geometric interpretation

On a straight contact line index AC, AB, BD by 5,6,7. A diameter with
endpoint contacts $i<j$ assigns
$K(k)=\max(0,(k-i)(j-k)/(j-i))$.


**Sum over all three layers.** If all active exchanges are priced at
their own first visits, $L,M,R$ are the three values of $K$ at 5,6,7.
No single diameter can supply both positive wings with a zero middle.
No nonnegative sum of diameters containing both wings can do so either.
On the eleven-contact grid 0 through 10, for every window with both
wings positive, $2M=L+R+2/(j-i)$ and
$23M\ge12(L+R)$ since $(6-i)(j-6)\le24$.
For $0<p\le1/2$ the unwanted average contrast $sM$ is therefore at
least $12/(23p)$ times the desired $H_B-H_A$ for any such sum.

If separate windows are allowed in this sum, each contributing one must keep
AB out of its interior. The only possibilities are $[i,6]$ and $[6,j]$.
One each at equal gain gives $R/L\le 3/2$ on this grid, below the
strict probe's 1.998190. The equal-width windows [4,6] and [6,8] with
**different** gains given by the two measured waiting means reproduce
the score up to a common factor. The positive pilot instead requires
1.999978.

**Only the common arm layer.** At the third layer AC and BD are active
together. AB has no exchange term there. Its electric term is still
present but has no variation between placements. The effective $M$ is
therefore zero for *any* geometric value $K(6)$. Test only the ratio
$r=R/L=d_L/d_R=1+2p^2/(1-p)$.

Of the 55 endpoint pairs on the grid, 15 have both wings positive.
The other 40 miss at least one necessary term. For the registered
positions the possible ratios are

$$
  K(7)/K(5)=(7-i)(j-7)/((5-i)(j-5)),\qquad i=0,\ldots,4,\quad j=8,9,10 .
$$

Both factors increase with the respective endpoint. The nearest
window is [4,10] with ratio $9/5$. It falls short by **0.198189915**
on the strict probe and **0.199977630** on the positive control.
Even a nonnegative mixture of windows each covering both wings has
ratio at most $9/5$. On the strict probe the [4,10] score changes by
+0.0413145 from A to C, where the entropy slope vanishes.

Reversing the axis together with its labels, or changing an overall
sign, leaves this test unchanged. Even granting the extra freedom to
exchange the two weights on fixed sites, the closest then is [1,8]
with inverted ratio $2$. It overshoots by 0.001810085 and 0.000022370
respectively. The neutral hop approximation $p=1/2$ would miss this
distinction. A relative minus between the arms cannot satisfy
$Ld_L=Rd_R$ for nonzero gains.

A continuous centre at fixed width five can interpolate the strict
ratio as $i$ goes from 4 to 4.5 with $j=i+5$. Alternatively add a
BD-only [6,8] window to [4,10] with coefficient $5(r-9/5)/3$.
Choosing either parameter from the desired ratio fits it. The
independent renewal rule above instead predicts the held contrasts
from the earlier readings, with a specified extra detector protocol.

Thus the comparison supplies an operational exposure and a
first-order entropy conversion. A universal conformal diameter, a lapse
and an area response do not follow. The counts refer to release attempts,
without a claim about proper time.

[Independent tests](test_fork_diameter.py) read the primary branches,
evolve the full words and links, check the held contrasts on both probes
and verify the grid inequalities over the rationals.
