# What a single repair must distinguish

**A change in how an observer reads a finished journal cannot change
a physical clock that has already ticked.** This gives a constraint
on any entropy proposed as its gravitational source. It also separates
a minimum for inferring one preparation from the memory needed to
predict future observations.

[Observer 8's records](STATIONARITY.md) · [Exact entropy identities](Refinement.lean)
· [OPH entropy convention](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean)
· [Requirements E5, G1–G4](../../../REQUIREMENTS.md#gravity)

## 2a · One bit suffices for one question

Take the first contact of 8 and 11 on opening 202612929. The
experiment varies the probability $q$ that 9 started vacant.
Read three quantities from the same sealed histories.

* $X$ says whether 11 brought a vacancy to the contact.
* $Y$ is the sign of the offer difference at that contact.
* $W$ is 8's load word. It is 40 if $X=0$. Otherwise $Y$
  distinguishes 28 from 30.

The earlier split at 9–11 gives $\Pr(X=1)=x=q/2$. The offer sign
at 8–11 is fair independently of $X$ on these preparations.
The visit order was fixed before either sign. The [40 actual
settlements](registers.json) realize the conditional reference.
No assertion about all experiments on Latch is needed.

**Deduction.** To infer $q$ from this contact alone, $X$, $W$ and
$(W,Y)$ are equally informative. Each determines $X$. Given $X$,
the conditional distribution of the remaining symbols has no $q$
dependence. An observer can generate their conditional distribution
with an independent fair coin. Conversely the likelihood ratio of
a quiet to an incident reading depends on $q$, so a statistic
merging one of each loses information about $q$. Thus $X$ is the
coarsest deterministic sufficient statistic of this comparison.
For example, for any two interior preparations $q,r$ all three
relative entropies equal the binary divergence of $q/2$ from $r/2$.

**The entropy slopes differ.** By splitting just one branch,

$$
 H(W)=H(X)+x\ln 2,\qquad H(W,Y)=H(X)+\ln 2.
$$

At $q=4/5$ the slopes for $X,W,(W,Y)$ are respectively
$\tfrac12\ln(3/2),\ \tfrac12\ln3,\ \tfrac12\ln(3/2)$.
Their discrepancy comes entirely from whether the offer sign is
retained even when two singles meet. These are retrospective
readings. Rewriting a copy cannot cause a different rim area.
Adding an actual detector with an energy cost would be a different
physical preparation.

There is an exact compensation in the [40 reports](registers.json).
While the exterior keeps the location and signs, the quiet word
admits 24 completions. Keeping $Y$ at 8 splits these into two
groups of 12. Each other word still has eight. Thus the inside
entropy gains $(1-x)\ln2$ and the mean log completion count loses
precisely that amount. Their **sum** survives this change of
description. Their projected changes do not. Identifying both
completion counts separately with the same geometric area would
be inconsistent.

## 2b · A restriction on every candidate

Let a reported outcome of probability $p(t)$ be split by a fixed
conditional distribution $\pi$. Leave every other outcome alone.
The [finite theorem](Refinement.lean) gives

$$
 H_{\rm fine}'-H_{\rm coarse}'=p'(t)H(\pi).
$$

Whenever $H(\pi)>0$, the two derivatives coincide exactly when
$p'=0$. If a proposed universal entropy source used ordinary
Shannon entropy for **every** such reading of the same physical
ball, stationarity at the same area would force every splittable
branch probability to be stationary. Allow a private coin in the
analysis of each branch and the entire first-order signal vanishes.
For the measured example a common area term leaves at least one
absolute residual of $\ln 2/4$ nats per unit $q$ or more.
[Error bound](Survey.lean)

This excludes a rule for choosing a source. The [OPH theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2360)
concerns the entropy of a specified ball. It does not entitle every
statistic of the observer's records to stand for that entropy.

## What can be shared under changes of description?

One possibility on a finite classical algebra is to transport a
positive reference measure $m$ along with the probabilities. The
following is a conditional uniqueness statement. Assume the
contribution per outcome is a continuous function $f(p,m)$,
additive for independent outcomes under products, invariant under
splitting both weights by the same positive factor, and normalized
by $f(e^{-1},1)=1$.

Splitting gives dependence only on $p/m$ by scaling any two pairs
of the same ratio to a common smaller pair. Products then give
$g(ab)=g(a)+g(b)$ for that ratio. Continuity and the normalization
give $g(a)=-\ln a$. Averaging gives

$$
 S_m(p)=-\sum_i p_i\ln(p_i/m_i).
$$

A common rescaling of $m$ adds a constant. To keep all slopes on
a full simplex, the aggregate branch weights matter only up to
that constant. In particular, for $m_X=(a,b)$, the same reference
on $W$ has weights $(a,b/2,b/2)$ and on $(W,Y)$ has weights
$(a/2,a/2,b/2,b/2)$. All three give the same $S_m$ and slope

$$
 S'_m(q_*)=\tfrac12\ln\!\frac{3b}{2a}.
$$

Setting $b=a$ and $b=2a$ recovers the two previous answers. Setting
$m$ proportional to the equilibrium probabilities gives **zero**
slope. Relative entropy to the quiet distribution has zero first
variation there. It cannot by itself provide a nonzero first-order
source. A3's [weighted relative entropy](../../../../../Lean/InformationProjection/GlobalObjective.lean)
selects relative to inputs. It does not on its own convert a
reference into a physical area or a stress observable.

In the existing OPH convention the Shannon term belongs to the
bulk and the edge term has its own multiplicities. Assigning
$m_i$ as edge dimensions would already include that term in $S_m$.
It must not be counted a second time in the area. These classical
identities do not change the convention or identify a quantum
field entropy. They expose the missing choice of physical algebra.

## A second restriction from the clock

Interpreting the number of available reports as the complete
spectrum of a clock has two problems.

1. The journal's commuting event algebra has trivial modular
   automorphisms, as noted in the [earlier Unison analysis](../../../unison/round_screen/INTERVAL.md).
   Even on a full matrix algebra a reference with weights
   $p_i=d_i/Z$ and uniform conditional blocks of dimension $d_i$
   gives the same eigenvalue $1/Z$ throughout. Its modular flow
   is trivial. Saturation of a report budget alone says nothing
   about a separate noncommuting conditional block.
2. Suppose one finite faithful modular reference has only algebraic
   eigenvalue ratios, as it would for rational counting weights.
   An eigenoperator between reference levels has phase
   $t\ln r$ up to sign, with $r$ the ratio of their weights.
   Could two such gaps generate both exact [Spindle hand](../../../unison_spindle/law.py#L13)
   phases $\pi/6$ and $\gamma\pi/6$ at one time,
   $\gamma=(3+\sqrt5)/2$? Even allowing arbitrary full turns,
   the required ratios would obey

$$
 \frac{\ln s}{\ln r}=\frac{\gamma+12m}{1+12n}
$$

for integers $m,n$, inverting a ratio if needed. The right
side is algebraic irrational. Since $r>0$ and $r\ne1$, the
[Gelfond–Schneider theorem](https://people.maths.ox.ac.uk/pila/Nex.pdf#page=10)
implies $s$ is transcendental, a contradiction.

This is a condition on an exact identification of two relative
phases with eigenoperator phases. The [two-frequency theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean)
assumes the clock gaps. It does not derive them from counts. A
nonalgebraic reference such as a Gibbs weight of a suitable
generator escapes the argument. Observing approximate signs
cannot establish an exact frequency ratio. There is no exclusion
of clocks built on a different algebra or of effective approximate
clocks.

## Which distinction must the law keep?

The sufficient bit $X$ cannot be the whole memory. The [quiet
reversal at 8](EXCHANGE.md) changes the measured corner reading
and a later sign despite agreement of every load word through
two writes. A predictive account must preserve the association
with the offer or an equivalent distinction. For $X=1$
the two values of $Y$ leave a vacancy at different homes.
The next neighbour sees a different incoming load. Even when
$X=0$ an unchanged load can accompany a later measurable phase
difference, as the [earlier comparison at 16](../../aperture/README.md)
shows on another opening.

The simplest general constraint is to merge two histories only
when no permitted continuation distinguishes their joint future
readings. For a fixed family of operations closed under continuation,
this is necessary for any exact deterministic predictive summary.
It also suffices at the level of probability laws. Equal future
laws give equal probabilities for the next result. After any result
of positive probability they give the same future law by
conditioning. This defines the update on equivalence classes.
It gives no finite size bound or efficient implementation.

For gravity the next deduction is narrower. Fix the same observable
operations on a region and its overlap. Determine which reference
weights they force and which independent measurement weighs the
transfer. For an unknown fixed-volume rim contrast $B$, the entropy
of the incident bit would require $b/a=(2/3)\exp(-2\eta B)$.
Using the desired $B$ to select the weights consumes that test.
Derive the weights from the operations before predicting a
[clock comparison](CONTRACTION.md). This is the first question
to answer before adding another repair rule.

## Combining the clock and entropy arguments

**A varying incoming hand can defeat an identification with either
word entropy, even before measuring any area.** Use the [exchange
calculation](EXCHANGE.md) for the same two contacts and the
[actual update](../../law.py#L124). Keep the same local visit order
and single-location mixture. At 63 fix the nonzero mean $a$ of the
two first offers and vary their unsigned half-difference $d>0$.
The two orientations still have equal conditional weight. This is
an analytic variation of a permitted input. No new ensemble has
been run.

Both the incident probability and 8's first word depend on signs,
so their entropy slopes in $q$ are independent of $d$. Now ask
whether the entire bulk pairing could be one constant times the
change of the [Spindle generator](../../../unison_spindle/law.py#L13)
$G$ carried into 8. Take the local change across its first contact
before any later encounter or reset.

At contact 61, port 1, both turns and the link commute with $G$.
Without an exchange the local change is zero. A transfer occurs
in this preparation exactly on word 28, of probability $q/4$.
In that branch the hand arriving at 8 came from 9 through contact
63, port 5. There the lower address gains one, the incoming
electric reading is zero and the outward [half-difference](../../../unison_clasp/law.py#L26)
equals $d$. The opening link and the local pulse at 9 therefore
combine into the port-5 angle

$$
 \phi(d)=\frac{d}{\sqrt3}
 \left(1+\sqrt{1+\frac1{a^2+d^2}}\right).
$$

Write $n=N_1$, $c=n\cdot e_0$ and $P=P_5$ for the
[triplet directions and projector](../../../chime/ports.py).
After the common free turn the normalized triplet part is
$\psi=e^{-i\pi/6}e_0+(1-e^{-i\pi/6})cn$. Set
$b=\langle n,P\psi\rangle$. The triplet has weight one half.
The doublet part of $G$ is scalar. Hence the local expectation
change conditional on word 28 and the derivative of its
unconditional mean are

$$
 D(d)=\tfrac12\left[c^2-|c+(e^{i\phi(d)}-1)b|^2\right],
 \qquad \partial_q \mathbb E[\Delta G_8]=D(d)/4 .
$$

This is a consequence of the specified hand model. There is no
claim of an independent energy measurement here.

The dependence is strict near zero. With $g=(1+\sqrt5)/2$,
$R=\sqrt{1+g^2}$, the two axes are $(1,g,0)/R$ and $(g,0,1)/R$.
Then $c=1/R$, $\langle n,Pn\rangle=2/5$ and
$z=\langle n,Pe_0\rangle=(R^{-3}-i/\sqrt5)/2$. Thus
$\Im b=-\sqrt3/(4\sqrt5)+(2c/5-\Re z)/2<0$.
As $d$ tends to zero from above, $D(d)\to0$ but its right
derivative is $c\Im b\,\phi'(0)<0$. The tied input itself is
excluded. All comparisons use strictly positive contrasts.

**Conclusion.** On this family a fixed conversion from the local
change of $G$ alone cannot reproduce a constant nonzero entropy
slope. This conclusion assumes a common calibration, ball and
weight for the contact as $d$ changes. It survives any choice of
an overall unit. It leaves open an independently weighed link or
apparatus contribution, a different ball algebra sensitive to the
incoming phase, or a change of geometry or reference that can be
derived independently. In particular, conserving the sum on 61
does not make its local transfer the full regional stress.

This gives a concrete constraint on a simple rule. If a proposed
bulk reading is $k\,\partial_q\mathbb E[\Delta G_8]+L(d)$ and the
admitted entropy slope stays fixed, it must predict
$L(d_2)-L(d_1)=-k[D(d_2)-D(d_1)]/4$. Derive that difference from
the other recorded outputs of the same encounter, or show which
identification fails. Defining $L$ by this equation would remove
the test.
