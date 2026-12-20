# Can a longer round trip double the entropy response?

**Neither home sees a doubling in the load records.** On Thread
L2-1552002, home 105 finds that the magnitude of the entropy
slope rises from 1 to 1.12242 bits per unit change in the
equal-input fraction. Home 107 finds a drop from 1 to 0.98442.
Both agree on every comparison they share.

A doubled physical radius would require at least 2 under the
[flat-ball first law](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2569)
for the same compact source of one sign. Here the duration of
a round trip of **record copies** doubles. Whether that measures
a physical radius is a separate question. A controlled pulse can
change what 105 reads before its earlier versions carry any trace
of the pulse.

[Plan](PLAN.md) · [Census](results.json) · [All contact subsets](aperture.json)
· [Pulse comparison](INFLUENCE.md) · [Reproduce](#reproduce)

## 1 · Which comparisons reach the observer?

Use the [105–107 contact](../seat_joint/README.md) on active write 3.
The incoming loads a,b are 0 or 1. For outgoing loads x,y, home
105 records $W=27a+9b+3x+y$. Home 107 sees the same contact
in reverse. Three binary offer preferences on seams 168, 308 and
310 give eight preparations, called masks. Four masks have equal
inputs and four have unequal inputs. Within each group use uniform
weights. Write $f$ for the total weight of equal inputs. Varying
$f$ mixes complete executions on the chosen opening.

At either anchor compare its own write $3-k$ with its own write
$3+k$, for $k=1,2$. At each commit a home incorporates the
preceding versions of itself and its neighbours. A report at home
i on label t belongs to the window if the earlier tip can reach
it and it can reach the later tip. Thus its hop count to the
anchor is at most $k-|t-3|$. Keep the sides and omit the tips.
Each anchor counts $\pi/(6\ln 3)$ per active interval on its
modular reference. The reports are compared at seal.

* The two-interval window contains four origin reports on 3.
  Their partner identities and load words distinguish exactly
  the six values of W.
* The four-interval window contains 18 reports. Ten are on 3
  and four each on 2 and 4. The reports through 3 in this
  register are fixed given W. The last four origins, the anchor
  and its three neighbours, give nine distinct contacts on 4.
  Keep each comparison once. Call the resulting ordered words Z.

### Why every branch reaches write 5

On each preparation write 4 starts with 33 vacancies and 15 doubles.
Track the possible paths of the doubles at 215 and 292. At each
appointment the [reader](read.py) allows either incoming origin
to continue at either end. Even with this allowance, each double
can meet only the vacancy originating at 138. One vacancy can
cancel at most one double. At least one double survives. The excess
of vacancies over doubles stays 18, so a vacancy survives too.
The [consent rule](../../chime/sphere.py#L126) therefore requires
another write. There is no selection on successful returns.

### How the fresh decisions were counted

The [runner](settle.py) recovers all eight original histories by
full replay. The two masks for each of words 0 and 40 have matching
load histories, appointments and closing meters. Their different
hand preparations cannot affect the orders or loads on 4.
Use one representative per word for the load comparison.

For each anchor, trace the nine contacts backwards through all
their appointment predecessors on 4. The schedule is fixed by the
previous closes. Traverse the resulting list in legal order.
An odd incoming total has two equally likely load outcomes before
the fresh offers are disclosed. An even total has one. To witness
each alternative the runner exchanges the two actual offers on
the specified seams and runs the entire sphere from initialization
to consent. The [reader](read.py) checks the incoming pairs at
every common prefix, both children of every fork and absence of
a branch extending a completed leaf. A leaf with n odd decisions
has weight $2^{-n}$. The weights sum to one on each tree.

| Anchor | Predecessors including observed contacts, per word | Leaves across six words | Distinct (W,Z) |
|---|---:|---:|---:|
| 105 | 25–31 | 1,692 | 614 |
| 107 | 15–31 | 1,236 | 822 |

The trees share executions. There are 1,762 distinct census runs
and 144 separate fresh tests, 1,906 full settlements with 42,880
active writes in all. They span 14 to 104 writes. The exact
probabilities concern the finite load decision trees. The offer
magnitudes, field and hand outcomes have no such enumeration.

## 2a · How much uncertainty crosses the boundary?

Use bits throughout this comparison. The equal words 0 and 40
have mass $f/2$ each. The four unequal words 10, 12, 28, 30
have mass $(1-f)/4$ each. Let $H_e,H_u$ be the means of
$H(Z\mid W=w)$ over equal and unequal words. The conditional
laws stay fixed in this mixture. With binary entropy $h_2$,

$$
 H(W,Z)=h_2(f)+f+2(1-f)+fH_e+(1-f)H_u,\qquad
 \left.\frac{dH(W,Z)}{df}\right|_{1/2}=-1-(H_u-H_e).
$$

At contact j, let $A_j$ be its incoming pair and $Y_j$ its
outgoing pair. With $Z_{<j}$ the earlier observed contacts,
the chain rule gives, for each W,

$$
 H(Z\mid W=w)=\sum_j H(A_j\mid W=w,Z_{<j})
   +\sum_j P(A_j\text{ has odd total}\mid W=w).
$$

The first sum counts uncertainty in arrivals left by the earlier
observations. The second counts fresh decisions. The reader checks
this split contact by contact. The two terms depend on which
comparisons the observer keeps.

| Anchor | $H_e$ | $H_u$ | Fresh decisions, unequal minus equal | Arrivals, unequal minus equal | $H_u-H_e$ |
|---|---:|---:|---:|---:|---:|
| 105 | 5.42001 | 5.54243 | +0.38135 | −0.25893 | +0.12242 |
| 107 | 6.00581 | 5.99023 | +0.02002 | −0.03560 | −0.01558 |

At 105 the arrival term cancels most of the fresh response. At
107 it reverses the sign of the extra response. Seam 310 alone
contributes +0.48047 fresh decisions at either home. Other seams
offset it differently in the two windows.

### Controls on what is counted

| Extra bits $H_u-H_e$ with each reader | 105 | 107 |
|---|---:|---:|
| Nine observed contacts, joint distribution | +0.12242 | −0.01558 |
| Only the anchor's three contacts on 4 | +0.02293 | +0.01739 |
| Every decision in the predecessor tree | −0.34521 | −0.34326 |
| Sum of nine marginal entropies | +0.75652 | +0.06097 |
| Freeze exterior offer preferences | +0.14063 | +0.03125 |
| Condition on the original incoming sequence at the boundary | +0.14567 | +0.03758 |

Counting the whole tree includes choices the reports never resolve.
Adding marginal entropies counts shared information repeatedly.
The last two controls answer different questions.

* **Freeze the exterior preferences.** Keep every unobserved
  comparison's original winner bit and redraw the observed ones.
  Arrivals can change if an earlier observed result reaches an
  exterior contact. Each path has weight two to the negative
  number of observed odd decisions. This model gives zero
  probability to 43 of 144 fresh reports at 105 and 119 at 107.
* **Condition on the boundary inputs.** Start from the full tree.
  Each time an endpoint enters from outside the observed list,
  require its arriving load to match the original history. Retain
  and renormalize those paths. This event has probability
  0.234375 to 0.9375 at 105 and 0.125 to 0.25 at 107, depending
  on W. It can select among earlier outcomes. The fair-choice
  decomposition above was checked on the unconditioned trees.

### Independent meter comparison

For a measured gain $J=x-a$, put $m=(b-a)/2$ and $r=J-m$.
Each odd contact contributes $4r^2=1$. An even contact contributes
zero. The [electric reader](../seat_stress/innovation.py) estimates
J on write 4 from the closing meter minus the mean of the opening
offers, corrected by the two incident loop readings. For that
estimate D the [projection](../seat_stress/Innovation.lean) gives

$$
 4\sum_j r_j(D_j-m_j)=4\sum_j r_j^2+4\sum_j r_j(D_j-J_j).
$$

In the census, paired draws keep the error on each edge fixed.
The weighted mean of r vanishes there. The projection consequently
recovers the mean number of fresh decisions to $10^{-12}$.
It measures neither arrival uncertainty nor the full entropy slope.

The [separate check](aperture.py) uses 24 fresh histories per word,
with new offers and field-meter errors from 4 onward. They share
the prepared past and hand stream. All fresh Z fall within the
predicted support. The total surprise $-\log_2 P(Z\mid W)$ differs
from its prediction by −0.65 standard deviations at 105 and +0.10
at 107, using the conditional variances of the six distributions.

For the projection, let $C_{\ell j}$ be oriented loop incidence,
$d_\ell$ the loop length and $B_{\ell j}=2C_{\ell j}/d_\ell$.
The calibrated variance conditional on the observed r in one trial
is $16(6\|r\|^2+3(13/25)\|Br\|^2)$. Combining coefficients
before squaring handles shared loop errors. Sum the projection and
divide by the total observed odd count for the coefficient. Use
weights $-2/96$ for each equal trial and $1/96$ for each unequal
trial for the contrast. Uncertainties below are one standard error
from the meter noise, conditional on those trials.

| Anchor | Odd count | Projected total | Coefficient ± SE | z from 1 | Odd-count contrast | Projected contrast ± SE |
|---|---:|---:|---:|---:|---:|---:|
| 105 | 686 | 735.23 | 1.072 ± 0.192 | +0.37 | −0.073 | −2.279 ± 1.949 |
| 107 | 568 | 812.57 | 1.431 ± 0.211 | +2.04 | −0.646 | −2.122 ± 1.814 |

At 107 the total lies just over two standard errors above the unit
prediction. Neither fresh contrast resolves the small difference
in the census. The observed odd counts also vary under fresh
draws. The two anchors share errors and cannot serve as independent
replications.

## 2b · Which growth rates could fit?

Suppose a common, single-sign variation of energy occupies the
smaller physical ball, measured in the same frame and units at
both radii. Orient it positively. Any added contributions have the
same sign. For radius ratio $\lambda>1$, the flat conformal
weight obeys

$$
 W_R(r)=\frac{R^2-r^2}{2R},\qquad
 W_{\lambda R}(r)-\lambda W_R(r)
 =\frac{(\lambda^2-1)r^2}{2\lambda R}\ge0 .
$$

With inner magnitude one and outer signed magnitude
$s=1+H_u-H_e$, [Scale.lean](Scale.lean) proves the necessary
error budget and upper bound for $\epsilon_i<1$,

$$
 \lambda-s\le\lambda\epsilon_i+\epsilon_o,\qquad
 \lambda\le\frac{s+\epsilon_o}{1-\epsilon_i}.
$$

With zero errors the upper bound for the full register at 105
is about 1.12242. At 107 it excludes every ratio above one.
For doubling the lower bounds on $2\epsilon_i+\epsilon_o$ are
about 0.87758 bits at 105 and 1.01558 bits at 107 per unit f.
These are conditional limits
on this proposed reading. A different spatial profile, opposing
signs or another regional observable can change the comparison.

### Could a smaller selection of contacts work?

The [follow-up](APERTURE_PLAN.md) keeps the same subset across all
words, including a test of the empty set. For each of 512 subsets
at each anchor the [reader](aperture.py) projects the complete
distribution onto the chosen contacts. The dyadic weights have
common denominator 65,536. Integer prime exponents and bounded
logarithms, with exact integer comparison for close cases, decide
the signs, thresholds and extrema. Displayed decimals are rounded.

| Anchor | Positive extra | Zero | At least one bit | Minimum extra | Maximum extra | Maximizing seams |
|---|---:|---:|---:|---:|---:|---|
| 105 | 459 | 4 | 0 | −0.04557 | +0.51796 | 170, 173, 309, 310, 314 |
| 107 | 208 | 4 | 0 | −0.32948 | +0.44603 | 24, 168, 314 |

The anchors agree exactly on the joint distributions for all 32
subsets of their five common seams, separately for every word.
Even choosing a subset after inspecting the results gives a
zero-error ratio at most 1.51796 at 105 or 1.44603 at 107.
Selecting the best subset supplies no physical reason to use it.

### What if the observer asks about the original mask?

Let M be the three mask bits. For any finite stochastic continuation
with its law fixed given M, a register retaining W leaves at most
one bit of mask uncertainty. An unequal word determines M, and
an equal word leaves only the winner bit. Let D be the mean
posterior entropy of this bit on equal inputs, in bits. Then

$$
 I(M;(W,Z))=h_2(f)+2-fD,\qquad I'(1/2)=-D,\qquad 0\le D\le1 .
$$

[Mark.lean](Mark.lean) uses concavity of binary entropy to prove
that including more records can only reduce D. This holds even if
the smaller register includes additional observations alongside W.
The magnitude of a nonzero slope cannot double. A zero slope
gives no such constraint. The proof uses nats, divided here by
$\ln2$. Mutual information with the mask measures what an observer
learns about that preparation. Using it for the entropy of a ball
would require a physical argument.

### What the return clock leaves out

The [pulse comparison](INFLUENCE.md) uses a separate set of matched
controls. In 88 eligible pairs the earlier versions available at
105 on write 4 agree exactly, while a loop reading changes. The
first differing earlier payload enters on 5. The changed opening
enters on 9 and a nested copy returns on 17. The tested version
order therefore misses a dependency of the field readings.
Paired errors make this a controlled comparison. A single noisy
trace need not resolve the change.

These windows select load records by shared imports. A physical
interpretation requires independent evidence for the radius,
the accessible observables of that region and the common energy
profile. The experiment establishes no physical expansion rate
or gravity response and changes no score.

## Reproduce

Run from the repository root in the [Thread environment](../REPLAY.md)
with the [project dependencies](../../../../requirements.txt),
including NumPy 2.3.5 and python-flint 0.9.0. For a local
environment under `.venv`, run `source .venv/bin/activate`. The
[compact archive](deliveries.json.gz) contains the write-4
load words and winner directions on all 480 seams, selected
meter projections, settings and digests. Its SHA-256 is
`e725ce62ace2481ab0d3b19615b9fb88b71fdd297cbff5fe525b13424adcfc59`.
The archive pins the law, Collider kernel, NumPy version,
plan and [original manifest](../seat_joint/view/manifest.json).

Generation verifies the complete log, meter arrays and book
against a second legal replay. It checks the active deliveries
at 0, 319, 105 and 107 and retains separate local seal hashes.
The reader matches the unmodified continuations to their original
digests and checks each fourth-write input, split and next slot.
Two legal executions establish agreement on this comparison.

~~~sh
set -e
d=model/candidate_laws/unison_thread/seat_diamond
p=model.candidate_laws.unison_thread.seat_diamond
python -m "$p.read" | cmp - "$d/results.json"
python -m "$p.aperture" | cmp - "$d/aperture.json"
python -m "$p.influence" | cmp - "$d/influence.json"
python -m pytest -q "$d"
(cd Lean && for t in Mark Scale
do
  lake env lean "../$d/$t.lean" || exit 1
done)
~~~

To recompute every packet from initialization in the Python
implementation, run the first command below. For independent
regeneration with the pinned [Collider](../caps/repeat.py),
use Node and the sibling checkout. Keep the run cache in a
temporary directory. Compare the decompressed payloads so gzip
headers have no effect.

~~~sh
python -m "$p.read" --replay | cmp - "$d/results.json"
w=$(mktemp -d)
python -m "$p.settle" ../large-defect-collider "$w/cache" "$w/deliveries.json.gz"
gzip -dc "$w/deliveries.json.gz" > "$w/generated.json"
gzip -dc "$d/deliveries.json.gz" | cmp - "$w/generated.json"
~~~
