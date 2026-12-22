# A returning single reads the change of an edge

**Homes 0 and 4 can tell whether face 0 cleared their edge between
two crossings.** At nine ready answers the mean tag product on matched
histories is .28653 for a direct refund and .41453 after the face
rewrites the edge. Both histories leave the same balances. Reversing
the initial circulation gives the same pair of readings.

[Calculation](release_link.py) · [Receipt](release_link.json) ·
[Repeated releases](REPEATED_RELEASE.md). From the repository root run
`python -B -m model.candidate_laws.duet.openwave.release_link`.
These are conditional probabilities computed with the native detectors.

## 1 · A repeatable reference

Use the twenty-home preparation with vacancies 0 and 3, doubles 1
and 10, blank edges, half a spare unit at each of 3 and 4, and
$e_4$ everywhere. Leave the lottery free. Compare the five lists
at face 0, requiring the following consecutive questions involving
any of its members. Skip disjoint offers. No other home can move
the remaining double while the spare reserve and all live edges
are on the ring.

Start at a release of sign $s$. The vacancy is at $i=0$ for
$s=+1$ and $i=4$ for $s=-1$. Write $j=4-i$. Require that $i$
receives the unit and sends half to $j$. On the next 04 load
question let the vacancy move $i\to j$, spending one unit.
The displaced single at $i$ supplies the reference. Mark its
native phase tag 0 or 3 by $\sigma=+1$ or $-1$. The detector
itself prepares $(e_0+\sigma e_3)/\sqrt2$. No coherent input is
required. Both tags occur on the checked direct paths.

Also admit one ready quiet load contact of $j$ with either other
neighbour in either setting just before this crossing. As in the
[return test](RETURN_LINK.md), stack rows 0 and 3 of $UMV$ for
$V=I$ and these four quiet turns with their ready filters. Here
$M$ is readiness at 3.5 and $U$ the single's port 5 turn by
$-\pi/6$. Both directions have the same stack since the other two
ports are 0 and 1. Interval elimination certifies full rank. The
sum of the two tag probabilities over work labels uses exactly
these rows because their projector commutes with the work filters.
Compactness thus bounds the chance of some mark away from zero
uniformly in the incoming hand. All required offers and readiness
outcomes have positive lower probabilities. By recurrence of both
release signs, disjoint attempts supply infinitely many trials
almost surely, without a practical waiting-time guarantee.

## 2a · Two local clocks, one comparison

After the mark both endpoints are at price 3 and the incoming
face sum is $-3s$. Each counts $n=3,6,9$ of its own ready answers
through the return, excluding the mark. Begin with $n-3$ questions
on face 0 on which only home 1 waits. Then require the following
records. All participants answer ready unless indicated. The face
payee choice is $j$ throughout.

| Question | Refund | Rewrite |
|---|---|---|
| Face 0 | Only home 1 waits | Pays one to $j$ |
| Reserve $j\to i$ | Empty | Sends half |
| Vacancy $j\to i$ | Refunds one | Spends one |
| Face 0 | Stable | Pays one to $j$ |
| Final comparison | Face 0 stable | $j\to i$ sends half |

At the third row the single returns to $j$. Score its native phase
tag by $\sigma$ for 0, $-\sigma$ for 3, and zero otherwise. First
read this score **before** requiring the last two rows. Sum all
work labels. For the matched comparison require those last two
rows and tags in $\{0,3\}$ at return. Their two signs give identical
future acceptance probabilities because only diagonal filters
remain and the two rays have equal populations. This also holds
at fixed return work label. Each path has positive chance given
either mark. The two paths can have very different frequencies.

| Ready answers | Refund mean before follow-up | Rewrite mean before follow-up | Matched refund | Matched rewrite |
|---:|---:|---:|---:|---:|
| 3 | .703774 | .691200 | .729981 | .716939 |
| 6 | .546743 | .620908 | .564231 | .640769 |
| 9 | .278778 | .403315 | .286530 | .414531 |

## 2b · What the records fix

Both paths restore the loads, signed edges and prices just before
the marked displacement. Each endpoint has $n+2$ ready answers
since the mark. Counting both crossings and all intervening and
follow-up releases, the net work is zero. The intermediate price
histories differ. Matching even the noisy return work label 1 gives
contrasts .37765 and .54635 at nine ready answers.

To derive the signal let $g=\beta\gamma$, $a=U_{00}$,
$b=U_{33}e^{(1/2-i)ng}$ and $\eta=\sum_l(K_l)_{00}(K_l)_{33}$
for the work filters. Each ready answer contributes a scalar
depending on price and a relative multiplier independent of price.
The return turn preserves the two blocks. The probability of
tag 0 or 3 given the ready return and the mean score are

$$
 P_n=\frac{|a|^2+|b|^2}{1+e^{ng}},\qquad
 m_n=\frac{2\eta\,\Re(\bar a b\,e^{i\delta})}{1+e^{ng}}.
$$

The matched contrast is $m_n/P_n$. On refund the incoming edge
in the 04 convention is $s$ and the lower load changes by $-s$.
The link phase on the returning single is therefore
$\delta=-5/18$ for **either** orientation. On rewrite the edge
was cleared and $\delta=0$.

Recover the difference without supplying the turn phase. For each
path set $x_n=m_n\cosh(ng/2)$, $d=3g$ and
$z=x_3+i(x_6-x_3\cos d)/\sin d$. Then
$\arg(z_{\rm refund}/z_{\rm rewrite})=-.27777778$ radians in
the law's clock convention. Advancing the rewrite reference by
two more intervals from three ticks and applying the recovered
offset predicts the held refund mean .27877754 at nine ticks.
The calculation agrees to $10^{-12}$. This tolerance checks
arithmetic, with no claim about sampling errors.

Deleting only the returning single's link phase on the refund
path preserves its full price history and yields the rewrite
distribution for every work and phase label. Reversing that phase
predicts .51075 on the nine-tick matched comparison. The program
implements these counterfactuals by commuting the compensating
block rotation through the turn and ready filter.

The reference tag and the written edge arise during the run.
The block charges, readiness clock and analyser are supplied by
Duet. A local rule applying a phase on an edge refund predicts
the same records, since on these returns the work change fixes
the phase. This test resolves the local phase response. It leaves
open a detector that distinguishes opposite net circulations
from phase alone and a freely propagating field reading elsewhere.
