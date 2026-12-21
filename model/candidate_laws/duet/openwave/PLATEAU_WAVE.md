# Can the signed edges themselves follow a free Maxwell step?

**After a release, the five members of face 0 can read the same
signed edges three times and check them by subsequent work.** A
Maxwell update per interval can reproduce the first two readings.
It must change the third on at least one edge, even with arbitrary
initial magnetic values and positive gains. This tests two specific
ways of assigning fields to Duet's records.

[Calculation](plateau_wave.py) · [Receipt](plateau_wave.json) ·
[Repeated releases](REPEATED_RELEASE.md). Run
`python -B -m model.candidate_laws.duet.openwave.plateau_wave`
from the repository root.

## 2b · The three records

Start on the twenty-home sphere with vacancies 0 and 3, doubles 1
and 10, singles elsewhere, blank edges, $e_4$ everywhere and prices
3 with an extra half each at 3 and 4. Let all proposals run freely.
Observe a release on face 0. The [two possible incoming
words](REPEATED_RELEASE.md) have sum $3s$, where $s=\pm1$.

Match the next three questions on the lists of homes 0 through 4.
Require that each question is shared by all five on this face and
everyone answers ready. Any other intervening contact with a member
breaks the match. Each observer counts three questions and three
ready ticks. These events give two intervals. They supply no
calibration in seconds.

The five observers report unchanged loads, prices and signed edges
at all three questions. The face sum is $-2s$, so every payee choice
gives the same stable response. Only home 10 outside the ring has
a double. All outside prices are at the floor and all edges outside
the ring are blank. In particular no disjoint question can move that
double or change any price or edge. The program checks every such
offer. Quiet turns and local readiness can still change hands.

A proposal touches the five lists with probability $3/8$, and
face 0 alone has probability $1/48$. The prices of the five sum
to 16. The all-ready probability is at least $e^{-16\beta}=e^{-1}$
since every hand score is nonnegative. Thus conditional on either
release and any payee the chance of three matches is at least
$(1/(18e))^3>8.53\times10^{-6}$. This bound ends at the third
question. The longer price check below requires further matches.

## 2a · Recover the edges independently from payments

After the third record keep the following continuations with all
participants ready. Each vacancy walk visits every ring edge once.
Use only the listed crossings and half payments on the ring. Sum
over all work and phase detector labels. No further release is
needed. The checker finds positive branches for both signs and
all five payees.

| $s$ | Vacancy walk | Debits in walk order | Edges in order 01, 12, 23, 34, 40 |
|---|---|---|---|
| $+$ | 0 1 2 3 4 0 | $1,-1,-1,1,1$ | $0,-1,-1,0,0$ |
| $-$ | 4 3 2 1 0 4 | $-1,1,1,-1,1$ | $1,0,0,1,0$ |

First send the two halves to the starting vacancy along the chain
0–1–2–3–4. On the positive walk send $0\to1$ before crossing 1,
$3\to4$ before crossing 4, and $1\to0$ and $2\to3\to4$ before
crossing 5. On the negative walk send $3\to2$ before crossing 2,
$4\to0\to1$ before crossing 3 and $1\to0\to4$ before crossing 5.
Each arrow sends half a unit. The steps are numbered from one.

Read $W$ as the loss of the two endpoints' **summed reserve**
and $f=\pm1$ as the load gain at the lower numbered end. The
[load rule](../SPEC.md) gives
$$W=(e+f)^2-e^2=1+2ef,\qquad e=(W-1)f/2.$$
Only a first crossing is used on each edge. Earlier crossings on
other edges and reserve payments preserve its value. Orient the
last edge as 40 by negating the lower-first report. The recovered
words agree with all three face reports. Their squared cost is two,
which exhausts the entire edge budget. Of five units above the
floors, two pay for the remaining load deviations and one is in
reserve. This also fixes every unvisited edge at zero. The inference
uses the price and load records with Duet's work rule. It supplies
no physical electric unit.

**Matched occupancy control.** For a release to the vacancy, compare
a fresh blank opening with exactly the same twenty loads and prices
and three stable face questions. The opening reference and total
work change, with two fewer units in the blank trial. For $+$ send
half from 0 to 1 and move the vacancy to 1. The next move to 2
refunds one on the release history and is refused on the blank.
For $-$ send half from 4 to 3. The move to 3 refunds one on the
release history and costs one on the blank. A blank electric record
can remain static with zero magnetic field.

## 1 · A forced change at the third question

Test the step from the paper's [One action and one
motion](../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1509)
and Lean's [scaled Ampère and Faraday
laws](../../../../Lean/Screen/ScaledMaxwellStability.lean#L271).
Use either $C=$ `cycles.T` for Duet's twelve pentagons or
$C=$ `divergence` for the [dual cell](QUIET_WAVE.md) with twenty
triangular faces. Only the latter uses the paper's cell. The first
is a separate comparison with the same form of update. Both have
thirty edges. Identifying the signed edge reading with $E$ and
taking one field step per interval are hypotheses.

Allow fixed independent positive multipliers at every nonzero
incidence, $A_{fe}=a_{fe}C_{fe}$ and $D_{ef}=d_{ef}C_{fe}$.
Allow two arbitrary positive step factors on each interval $k$.
Test
$$
 B_{k+1}=B_k-u_k A E_k,\qquad
 E_{k+1}=E_k+v_k(D B_{k+1}-J_k).
$$
The ordinary scaled law takes $A=C$, $D=C^T$ and $u_k=v_k=h$.
Test zero current since no loads move. Even an unknown current
constant across these two steps works for the exclusion.

For $E_0=E_1=E_2=X$, Ampère requires
$D B_1=J_0$ and $D B_2=J_1$. Hence
$$J_1-J_0=-u_1 D A X.$$
There is an edge $g$ incident to two faces, one containing exactly
one nonzero input edge $e$ and the other none. On that edge
$(D A X)_g=d_{gf}C_{fg}a_{fe}C_{fe}X_e\ne0$ with $f$ the first
face. No cancellation is possible. The following witnesses list
the changed edge and its sole input. The last column uses the
difference of the two words.

| Faces | $+$ | $-$ | Difference |
|---|---|---|---|
| Pentagons | 1–5 from 1–2 | 1–5 from 0–1 | 9–19 from 1–2 |
| Triangles | 0–1 from 1–2 | 1–2 from 0–1 | 0–6 from 0–1 |

The first two columns allow arbitrary fixed edge scales preserving
zero. For **unknown offsets** allow even a separate fixed injective
conversion of each edge reading. If both histories fit, each
converted word satisfies $D A X=0$. Their difference has precisely
the four changed edges 01, 12, 23, 34, so the last column contradicts
that equality. The conversions and incidence gains must be common
across histories. Initial magnetic values, static currents and step
sizes can differ.

**Sharpness.** For $J_0=0$, choose $B_0=u_0 A X$. Then $B_1=0$
and the first interval fits exactly. For every initialization that
fits it, the second change with constant current is
$-v_1u_1 D A X$. The receipt checks the unit-gain arithmetic as
well as a rival with $J_1-J_0=-u_1 D A X$ that fits both intervals.
The contradiction uses exact records. Arbitrarily small gains
preclude a uniform experimental resolution bound.

## What stays open for OW-29

A motionless load list need not imply zero physical current. A
changing polarization current, field steps hidden between questions,
or fields inferred from other records remain possible. The test
excludes the stated step and electric reading on this clock. It
leaves open the identification of a signal at separated listeners,
both transverse polarizations, their propagation law and an
independently calibrated limiting speed.
