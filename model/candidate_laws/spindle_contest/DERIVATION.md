# From a competition of directions to a sharp instrument

**Question 1.** Here is an exact statement about a proposed
local operation. Its inputs are a finite complex inner product
space, a unit ray $x$ and a marked reflection $R=R^*=R^{-1}$.
These are architecture choices. The probabilities below apply
to independent isotropic proposals. The final OPH law is open.

## Why restrict the proposals to a plane?

Require a linear space of proposals containing the incoming
ray and invariant under the comparison $R$. Every such space
contains $Rx$ as well. Conversely $R^2=I$, so
$L=\mathrm{span}_{\mathbb C}\{x,Rx\}$ suffices. This is the least
space under those two requirements. It has at most two complex
dimensions even for a highly degenerate outcome.

In one dimension the sign is certain and the ray stays put.
In two dimensions $L$ meets each eigenspace in one line.
For the proof put $P_s=(I+sR)/2$. The vectors $P_s x$ are
orthogonal, nonzero and span $L$. In particular the two lines
are fixed by the input and comparison even when the negative
eigenspace in the full register has dimension four.

Use two independent isotropic orthonormal pairs in $L$, ignoring
individual phases and order. The proposal nearest to $x$ wins.
Of the two eigenlines within $L$, retain the one nearest to
that winner. Its sign is the record. Distance can be any strictly
decreasing function of absolute overlap. The normalization of
each input component enters the choice of coordinates only.
The [executable](contest.js) compares distances, without a draw
against the desired outcome probability.

## 2a · Probability and memory

Identify the rays in $L$ with a unit two-sphere. For a normalized
column $z$ in a basis of the two eigenlines write

$$
n(z)=(2\Re(\bar z_1z_2),2\Im(\bar z_1z_2),|z_1|^2-|z_2|^2).
$$

Direct expansion gives $2|z^*w|^2-1=n(z)\cdot n(w)$.
Every orthonormal pair gives antipodes. A uniform height and
uniform azimuth give an isotropic point. Thus the squared
first coordinate of a proposed ray is uniform on $[0,1]$.
This uses geometry of proposals. There is no assumption here
about the outcome statistics of the detector.

Let $a=n(x)$ and let $b$ be the positive pole. For the two
independent proposed axes $u$, $|a\cdot u|$ is uniform on
$[0,1]$. The larger absolute component has density $2t$.
Orienting the winning axis toward $x$ and reading the nearer
eigenline gives the product of the signs of its projections on
$a$ and $b$. With uniform sphere probability $\sigma$, the
[Rays integral](../../archived_laws/rays/A3.md) gives

$$
\mathbb E s=2\int (a\cdot u)\,\mathrm{sgn}(b\cdot u)\,d\sigma(u)
=a\cdot b .
$$

Indeed the vector integral of $u\,\mathrm{sgn}(b\cdot u)$
points along $b$ and has component $1/2$ there. Consequently
$\Pr(s)=\|P_sx\|^2$. The only possible retained ray at sign
$s$ is the line of $P_s x$. Multiplying its normalized projector
by this probability gives

$$
\Pr(s)\,\rho_{\rm out|s}=P_sxx^*P_s .
$$

Both conclusions also hold for a one-dimensional span, with
zero contribution from the absent sign. Averaging the last
identity over any ensemble gives $P_s\rho P_s$, independent
of the decomposition. This is a completely positive branch
with effect $P_s$. It fixes every state certain of that sign,
including all coherences inside a degenerate range. These
are the algebraic hypotheses of
[sharp selection](../../../Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean#L430).
Here the comparison derives both the conditional action and
its probability from a single competition. It leaves the
complex carrier, reflection and isotropic choices supplied.

## Why two proposals?

Restrict to a fixed positive integer $k$ of independent
isotropic pairs in the same plane, the closest proposal
and the closest eigenline. The winning axis has density
$k|a\cdot u|^{k-1}$ relative to $\sigma$ before orientation.
The probability of disagreement with the positive pole at
angle $\theta$ is of order $\theta^k$ as $\theta$ decreases
to zero. To see both bounds, orient the winner toward $a$.
Its height $t$ has distribution $\Pr(t\le z)=z^k$,
with independent uniform azimuth $\varphi$. An error requires

$$
t\cos\theta+\sqrt{1-t^2}\sin\theta\cos\varphi <0 .
$$

This implies $t<\sin\theta$. Conversely $t<\sin\theta/4$ and
$\cos\varphi<-1/2$ suffice for $0<\theta<\pi/2$. Thus the
probability lies between $(\sin\theta/4)^k/3$ and
$(\sin\theta)^k$. The sharp law needs $\sin^2(\theta/2)$.
Only $k=2$ can have that exponent for all angles. This
uniqueness concerns that class and all input directions.
One pair gives the spherical lune probability $\theta/\pi$
of a negative. This yields the predeclared control.

## 2b · Scope for observers

A simultaneous unitary change of frame maps the two-dimensional
span, proposals and two candidate lines covariantly. With the
same transformed proposals it preserves each comparison.
Fresh independent proposals at every use therefore give the
same ideal joint sign law as [Spindle Projection](../spindle_projection/README.md)
at fixed ordinary records, by induction. The signs alone cannot
identify which of these equivalent mechanisms produced them. The one-pair control has a
different distribution. Identically numbered simulator seeds
need not give matching records between the older sampler and
the competition. Finite pseudorandom numbers and roundoff
are checked separately by replay.

The proof takes place on one register. The ideal rule would
apply to any supplied reflection, but the executed hand uses
two detector settings. For two accessible orthogonal projections
one could ask the second after a first negative and obtain its
unconditional weight, since $Q(I-P)=Q$. That would require
the corresponding tests without intervening transport. It
also says nothing about preserving coherence after erasing
which outcome occurred. Neither the full effect domain nor its
required joint implementations follow on this interface. The
[Rays obstruction](../../archived_laws/rays/EFFECTS.md) concerns a different
single-use protocol. No A3 minimization, joint quantum
preparation, proper clock or physical metric is inferred.
