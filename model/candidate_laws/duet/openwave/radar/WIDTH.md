# Two ready answers and the width of a released pair

**2a · What the two holders can compare.** If two holders count a
shared ready answer as a stationary step, the radial coefficient of
their centred spread is .74908045 at one edge and .80484960 at two.
The [local angle fit](../frames/CHART.md) of .75 belongs to a separate
experiment with a moving sign. Equality at both distances fails even
with exact calibration. The calculation below enumerates Duet branches
and addresses. It gives finite predictions for a supplied preparation.
Duet remains a candidate. The final law is open.

Use [Duet L0](../../SPEC.md)
with the ten accepted [AA comparisons](../energy_clock/PREPARE.md).
The strict repair writes on 0–1. Each home has one load and an upper
hand. Only 0 and 1 have a spare half. To test separation $d=1,\ldots,5$,
extend the supplied preparation by moving 1's half along the first
$d-1$ edges of $1,2,9,18,13$. The two holders $i=0$ and $j$ at the
new endpoint count questions from their respective last preparation
contacts. Release under ordinary offers. Replacing the writer by 12–13
(BA) leaves the predictions unchanged.

Score either a successful reserve payment from a holder, or a shared load
or face question with **both** holders ready. Count the latter even if
another face participant waits. The mark has zero displacement. The
joint answers are matched by the question. The choice of mark is
supplied. At three or more edges no load or face question touches
both holders. The shared clock is absent there and the rule scores
payments alone.

## Certifying the first question without a common clock

Select trials in which a scored question is the first touching either
holder. To witness this, start at the sender for a payment, or 0 for a
mark. Require this question to be first locally and, if shared, first
at both homes. Then follow the path $0,1,2,9,18,13$ from this starting
holder to the other. Require each next leg to be the next question at
the home just reached, starting immediately after the scored contact.
It must be a load question on the specified edge. Its orientation and
all answers are free. Require the final leg to be the other holder's
first question after preparation, or its next question after a shared
start. Accept or reject retrospectively from participant records alone.
Each leg shares a home with its predecessor, so it is later by that
home's question count. By induction the start precedes the last leg.
The endpoint's own count places that leg before every further question
at the endpoint. Together with the sender's first question this fixes
which event came first at the two holders, in every ordering compatible
with their records. Contacts elsewhere can interleave freely.

The [check](width.py) gives the timing test just the local question
lists and equality of event names across participants. For each
eligible shared setting it tries a joint mark with both holders ready
and everyone else waiting. It accepts the prescribed chain. Inserting
an earlier question at the far holder while leaving 0's record
untouched defeats the certificate.

In [1,200 lottery slots](../face_signal/rates.py),
165 touch a given home and $w_d=(80,25,0,0,0)_d$ touch both.
At remaining distance $\ell$, the next contact at the current home
or the destination must be the chosen load edge. Its probability
is $26/(330-w_\ell)$. The address lottery is independent
of outcomes. Summing over intervening questions that avoid both
homes at each leg gives the same factor
$\prod_{\ell=1}^d\left[26/(330-w_\ell)\right]$ for every starting event at that
distance. Thus conditioning on the links preserves their proportions.
At $d=2$ the disjoint payments $0\to4$ and $2\to9$ give identical
participant records in either order but different apparent first
radial projections, $-.063661$ and $-.230328$. Both fail the witness.

At $d=1$ the **radial** comparison alone can use every trial. Read
until the first scored event, skipping unscored offers. A joint mark
or reunion touches both homes and can be ordered against all initial
outgoing payments. If two first payments compete, both are outward
and give $P\cdot\Delta P=-1/6$. A joint mark or reunion gives zero.
The ready rates stay fixed until a score because all hands remain in
the upper doublet, loads are equal and faces stable. Summing unscored
prefixes therefore gives the same proportions as the certified sample.
At $d=2$ the same shortcut identifies the movement fraction because a
shared mark still touches both. The two possible first movements in
the control show why the shortcut fails for the radial component.

## Width and sensitivity

Use the [contact bearings](../../geometry/ball.py)
and set $P=(n_i+n_j)/2$, $H=(n_i-n_j)/2$. A payment $a\to c$
gives $\delta=(n_c-n_a)/2$. Put $\lambda=3-\sqrt5$, $p=e^{-\lambda/32}$,
$z=e^{-1/32}$, $q=pz$. Readiness at labels 6 and 7 is $p,q$.
Each possible payment has mass $2pq$, reduced to $2q^2$ for reunion.
Apply the [closing correction](../../geometry/CLOCK.md)
$1/z$ to reunions only, then normalize. Marks have mass $M q^2$
for $M$ eligible joint address slots. Load and face settings supply
26 and 50 slots at one edge. Only 25 face slots remain at two.
The six equally weighted moves together have corrected probability
$\alpha=12/(12+Mz)$. Their conditional mean is $-\lambda P/6$.
Summing their six outer products and subtracting the square of the
**unconditional** mean gives, for $b=1-\lambda^2/2$,

$$
\frac{18}{\alpha}E[\delta\delta^T]=I-bHH^T-bPP^T,\qquad
\frac{18}{\alpha}\operatorname{Cov}\delta=I-bHH^T-KPP^T,\qquad
K=b+(1-b)\alpha .
$$

Since $P\cdot H=0$, the centred radial reading is
$18\operatorname{Var}(P\cdot\delta)/(\alpha|P|^2)=1-K|P|^2$.
The [receipt](width.json) also gives the acceptance probability before
reweighting, including the load witnesses.

| $d$ | $M$ | $\alpha$ | $K$ |
| --- | --- | --- | --- |
| 1 | 76 | .140086 | .7490804474 |
| 2 | 25 | .331210 | .8048495994 |
| 3, 4 | 0 | 1 | 1 |
| 5 | 0 | 1 | unobservable at $P=0$ |

At one edge, counting shared loads alone gives .802332, faces alone
.766118 and payments alone 1. Dropping the centring gives .708204
at every informative separation. A common multiplier on the tensor
leaves the radial to perpendicular ratio unchanged.

For $K=3/4$ the movement fraction would have to be
$\alpha_*=(3/4-b)/(1-b)=.1432372542$. With 76 slots this requires
$z=.94443536$ versus .96923323. Even $z>31/32$ and
$\sqrt5<2.23607$ give $K<.75$ by rational arithmetic. A movement
fraction error of .00315135 would exhaust the predicted difference.
For an estimate with fixed exact weights $u=1/z$ at reunion and 1
otherwise, $u(1_{\rm move}-\alpha_*)$ has range width at most $1/z$.
Under $\alpha\ge\alpha_*$ its expectation is nonnegative. A weighted
fraction at least $\Delta$ below target forces its sample mean to
be at most $-\Delta$ because all weights are at least one. Hoeffding
gives a one-sided bound $\exp(-2Nz^2\Delta^2)$ for $N$ independent
retained trials. At the
predicted gap, 246,812 such trials suffice for a 1% bound. This is a
sensitivity calculation conditional on exact calibration.

**Conditional 2b.** Identifying this ratio with a round inverse metric
after separating the $HH^T$ term, and tying its unit rim to the sign's
turn axes, are both extra hypotheses. The upper pair experiment
measures no sign angle. The angle interpretation also
fails its loop test. These comparisons exclude one way of sharing
a ruler. The pair walk, other clock choices and other geometries remain
available. No proper time, gravitational source or row follows.

Run from the repository root with
~~~sh
python -m model.candidate_laws.duet.openwave.radar.width
~~~
