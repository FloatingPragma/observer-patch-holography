# A long wait tests the proposed centre and wall

**A gate on write 257 separates two models that agree on the early
times.** Under one clock and signal calibration a uniform fluid ball
with compactness 0.01 fits the first three gates and misses the last.
A flat ball and a uniform ball with compactness 0.001 still fit all
four. These examples concern the arrival times. Their matter profiles
are hypotheses. No total mass was inferred from the six currents.

[First calibration](delay.py) · [First results](delay.json) ·
[Late prediction](WAIT_PLAN.md) · [Late reader](wait.py) ·
[Late results](wait.json) · [Independent checks](test_belt.py)

## 1 · Repeat the earlier question after another 224 writes

Keep the [same source, stations and ballot](PLAN.md). The first gain
at contact 0 sends either polarity. At home 11 an earlier close ranks
two possible exits. Force one, force the other or leave both available.
For each source setting and pulse sign the forced pair isolates the
change the exit can make at home 1. In the actual two-exit case the
sender receives the waveform of the selected one. This uses controlled
histories with identical meter errors. A [separate local experiment](MAIL.md)
tests received timing with independent errors.

The two outgoing polarities first change the difference of closes at
11 on write 4 in the long runs. The forced exits first change close 0
at 1 on $g+3$ at gates 5, 6, 33 and 257, to a comparison threshold
of $10^{-8}$. The [new 18 settlements](wait_receipts.json) with
$g=257$ used 4,823 writes. They held through 260 and released every
restriction on 261. All station clocks advance by the local reference
period $\pi/(6\ln3)$ per active write.

| Pulse | Two exits, early gates 5 and 6 | Measured priority difference at 256 | Choice at 257 | Forced A minus B at 260 |
|---|---|---:|---|---:|
| Negative | B | +0.1883466244 | A | −0.0139652867 |
| Positive | A | −0.1903466244 | B | −0.0139077569 |

These values were predicted before the runs. Each repeats at all
three $q$. The first difference was zero at the preceding sender
closes. The selected exit reverses as the incident waveform evolves.
The gate availability, earlier error settings and paired noise are
controlled parts of this test.

## 2a · A deadline that needs no lower arrival bin

Propose an affine comparison clock, in units of one period at 1.
One period at 11 takes $Z>0$ such units. Let $D$ be a lower bound for
either trip between these stations in those units. Allow the outbound
information to leave up to $a$ periods before the first close at 1,
and the reply up to $b$ **local** periods before the gate close at 11.
These bounds concern the availability of the information that
distinguishes alternatives. Prearranged signals can violate them.

If $x$ is the fourth close at 11 and $t$ the return launch, then

$$
 1-a+D\le x,\qquad x+(g-4-b)Z\le t,\qquad t+D\le g+3.
$$

Eliminating both times gives
$2D+(g-4-b)Z\le g+2+a$.
The [gate 33](Delay.lean) and [general gate](Wait.lean)
implications are proved in Lean. No earlier silence needs to
represent a lower limit on a transit time. With $g=257$, $D\ge0$
and at most one early period each way, $Z\le65/63$. Localization of
the launch, the station clock rates and the assumption of causal
propagation all enter this implication.

## 2b · A conditional radial speed and compactness

To test a stronger model, place 1 at a wall of areal radius $R$
and 11 at the centre. Supply equal proper periods and a static
metric. Write $u=cP/R$ where $P$ is the wall period. A proposed
calibration for $u$ comes from the two lowest nonconstant angular
bands. Here is what the paired data actually determine.

Let $B$ be the signed edge by ring incidence, $L=B^\top B$.
Difference the imaginary triplet readings of opposite launches on
writes 2 and 3. The principal small-angle branch of $3\arcsin(\Delta/6)$
gives two ring columns $y,z$. Fit
$y=h B^\top e_0$ and
$z=2y-\alpha L[\sin(y/3)+\sin(y/2)]$.
The measured $h=1/3$, $\alpha=0.16$ predict the next triplet
difference and the held-out doublet differences within
$2\times10^{-15}$ on the gate 33 panel. This precision reflects
shared noise. For the linearized recurrence take the two eigenvalues
$\lambda=5-\sqrt5,6$ and use
$\omega=2\arcsin\sqrt{\alpha(1/3+1/2)\lambda/4}$.
A round angular fit gives $u=\sqrt{(\omega_2^2-\omega_1^2)/4}
\simeq0.346209$. Identifying this with a causal speed is an extra
premise. An [earlier support comparison](../radar/SUPPORT.md)
already excludes that identification for some station placements
and launch assumptions. Include 0.4 as a sensitivity check.

Use the [static comparisons and derivations](CLOCK_BOUND.md).
Write $C=2Gm(R)/(Rc^2)$, $x=r/R$, $M=2Gm(r)/(rc^2)$ and normalize
the lapse to one at the wall. Radial null travel takes $D=J/u$ with
$J=\int_0^1 [N(x)\sqrt{1-M(x)}]^{-1}dx$.

* For nonnegative radial pressure and $M\ge Cx^2$ the lapse
  comparison gives $Z\ge(1-C)^{-1/4}$ and
  $J\ge\int_0^1[(1-C)(1-Cx^2)]^{-1/4}dx$.
* For the regular uniform isotropic fluid put $y=\sqrt{1-C}$,
  $f=\sqrt{1-Cx^2}$. Then $Z=2y/(3y-1)$ and
  $J=\int_0^1 2y/[(3y-f)f]\,dx$.
* For a hollow shell at $b_s=1/2$ in units of wall radius,
  $Z=\sqrt{(1-C)/(1-C/b_s)}$. Integrating the interior and exterior
  separately gives $J=b_s Z+\sqrt{1-C}\,[1-b_s+
  C\log((1-C)/(b_s-C))]$.

The table gives **numerical ceilings**, rounded, from the deadline.
The $Z$ column uses only $J\ge1$. The last three columns use $J$
and $Z$ together. Both increase with $C$ in these comparisons.
For example the fluid integrand is $2/[(3-f/y)f]$ and $f/y$
increases. In the shell exterior $\sqrt{1-C}/(1-C/x)$ increases
at each radius. These roots are numerical. The Lean implications
use the weaker explicit travel floor.

| Gate | Speed $u$ | Early periods each way | $Z$ | Profile bound on $C$ | Fluid $C$ | Shell $C$ |
|---:|---:|---:|---:|---:|---:|---:|
| 33 | 0.346209 | 0 | 1.007695 | 0.02395 | 0.02377 | 0.01182 |
| 257 | 0.346209 | 0 | 1.000882 | 0.00342 | 0.00341 | 0.00170 |
| 257 | 0.346209 | 1 | 1.008822 | 0.03352 | 0.03311 | 0.01661 |
| 257 | 0.4 | 0 | 1.003953 | 0.01526 | 0.01517 | 0.00759 |
| 257 | 0.4 | 1 | 1.011905 | 0.04508 | 0.04434 | 0.02226 |

**Examples of the remaining ambiguity.** Add prompt first-arrival
sampling and zero advance. Let the $k$th close at 11 be $o+kZ$.
For the first outgoing difference to fall on 4 and the replies on
$g+3$, require

$$
 o+3Z<1+D\le o+4Z,\qquad g+2<o+gZ+D\le g+3.
$$

At the band speed the single offset $o=-0.09$ works for flat
space and for both the fluid and the shell with $C=0.001$ on all
these bins. It even works at $C=0.01$ through gate 33, when the
[late gate](wait.json) is withheld. With gate 257 the latter two
offset intervals are empty. These retrospective checks concern only
these bins. The examples supply neither a full embedding of all
contacts nor a physical source for $C$.

## What changes if both stations can send independently?

The [separate one-offer experiment](LATE_PROOF.md) makes two-way
signals possible at any finite chosen wait in the ideal preparation.
For the two waits tested, one-period advances and nonnegative travel
give $31/32\le Z\le32/31$. The [converse](TwoWay.lean) constructs
a common offset for every ratio in that interval. The records still
allow unequal rates. Requiring a single stationary interpretation
of **all** the finite interventions forces $Z=1$. Even varying
clocks with periods bounded by $P$ and advances bounded by $H$
in common units can drift apart at the tested gates by at most
$3P+H$. This argument needs no angular speed.

Thus a permanent centre-to-wall redshift cannot be imposed on these
two write clocks with those signal assumptions throughout that
protocol. Both stations could be on an equal-lapse surface. Their
physical clocks could be different observables. The supplied source
could lack the required relation to gravitating stress. No conclusion
about gravity in a general reconstruction follows from this restriction.
