# What happens when more neighbours read the same source?

**The entropy gained per unit of added local edge energy decreases
as the record expands.** The sign of this change survives giving
both groups every edge reading in their own fresh face reports.
It conflicts with identifying these entropy changes with the
positive energy response of nested proper balls in one common
calibration.

## A stationary comparison on the written edges

As in the [two-edge preparation](PREPARE.md), write a single edge
by cancelling a vacancy at its lower endpoint with a double at its
higher endpoint. Start with blank edges and upper hands, and keep
phase tag 4 at each new single. The source is the same signed
reading whose unit squared cost is paid at cancellation. Every
face stays stable. Take a supplied mixture over the 30 writer
addresses and perturb its weights by adding $t$ at $A=(0,1)$ and
subtracting $t$ at $B=(12,13)$. Select these as weights **after**
successful preparation. Keep the same orientation convention in
each arm. The [active probe](WEIGH.md) tests this same unit at A
or B by comparing bills with reversed probe signs. It adds a pair
and four units of energy in a separate trial. The [passive clock
comparison](THEORY.md) and these entropy readings use no added matter.

Use the stationary distribution of the two spare halves conditional
on each writer. This is a comparison after mixing. Immediately after
strict the writer's endpoints still hold the halves. With every hand
in the upper doublet the readiness probability at price $Q$ is
$\exp[(\gamma-Q)/16]$ irrespective of direction. The quiet turns
preserve this doublet. A half payment and its reverse have the same
proposal weight and the same joint readiness because the two prices
have unchanged sum. Hence the uniform distribution on the 210
unordered allocations, including coincident halves, is stationary.
Connected contacts and positive payments give irreducibility.
Waits give aperiodicity. See the [stationary comparison](../PAID_DECAY.md)
and [reserve rule](../../SPEC.md).

This statement concerns the price process sampled at proposal
cuts. It does not assign a time to a proposal or imply uniform
allocation at a ready tick. Take a fresh common start in this
stationary comparison and count questions on each home's own clock,
including waits. The proposal, readiness, price and transfer process
has the same law conditional on every writer. Previous receipts,
references into preparation, and imported outside records are excluded.

[Enumeration](stationary.py) · [Records and bounds](stationary.json)

One can also prepare this distribution at a finite mark. Choose a
target allocation uniformly, independently of the writer. From the
two released halves, route through approved reserve transfers only.
The checker finds paths for all 6,300 combinations, of length at most
nine, and replays every directed transition on a common writer.
The 1,200 ordered moves have the same rates as their reverses.
The marginal numbers of allocations with zero, one or two halves at
a home are 190, 19 and 1. The ready probability on a fresh local
question is .97341013 at equilibrium. A [calibrated writer](PREPARE.md)
allows retries through refusal without selecting hand outcomes.
The [fixed-contact control](FIXED.md) tests the entropy argument
without stationary sampling.

## What the two groups can read

Take $D_1=\{0,1\}$ and $D_2=\{0,1,2,4,5,6\}$. For each rule below
pool the named homes' reports. The visible set consists of $k$ edges.
The answer is the written edge if visible, and one common empty
answer otherwise. For example take the first question at each
designated address, with a face question reporting all five of
its incoming signed edges. These addresses occur almost surely.
The two active endpoints of $A$ lie inside both groups. Both
endpoints of $B$ are outside both groups and its edge is hidden
even by the largest reader.

| Which signed edges count? | $k_1$ | $k_2$ | Inner slope | Outer slope |
|---|---:|---:|---:|---:|
| Both ends belong to the group | 1 | 5 | $\ln29$ | $\ln25$ |
| At least one end belongs | 5 | 13 | $\ln25$ | $\ln17$ |
| Every edge on any face witnessed by the group | 15 | 25 | $\ln15$ | $\ln5$ |

The face sets in the last comparison are $\{0,1,5,11\}$ and
$\{0,1,4,5,7,9,10,11\}$. The latter leaves only 11–12, 12–17,
12–13, 13–14 and 13–18 hidden. Keeping the entire fresh price,
question and readiness records through the designated readings
adds the same entropy at every mixture weight. Indeed these
additional readings are independent of the writer and, given the
visible answer and these readings, the included edge reports can
be reconstructed. A finite set of required addresses has a
geometric tail bound on the number of questions needed, so the
stopped discrete entropy is finite.

The table uses nats and the uniform reference. More generally
let $p_e$ be any strictly positive writer prior, and $p_H$ the
total prior on edges hidden by one group. The entropy is

$$
S=-\sum_{e\ {\rm visible}}p_e\ln p_e-p_H\ln p_H .
$$

The two-sided variation changes $p_A$ at rate one and $p_H$ at
rate minus one. Thus $dS/dt=\ln(p_H/p_A)$. The expected squared
cost summed on internal edges changes at rate one in each group.
The same derivative holds when each home takes half the incident
edge cost. The equilibrium reserve has zero derivative.
For nested readers resolving $A$ individually and still hiding
$B$, the slope is nonincreasing for every such prior. It decreases
strictly whenever an additional edge of positive probability
is resolved. Its sign at either one size can depend on the prior.

## Comparison to the proper-ball prediction

The [entropy and energy lemma](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2569)
uses a two-sided variation through a quiet reference of the
reconstructed field. In flat space it weights a local rest-energy
increment by $2\pi W_R(r)$ with
$W_R(r)=\max(0,(R^2-r^2)/(2R))$.
Suppose the two records are assigned to nested proper balls of
radii $R<S$ on a common rest slice, with one positive conversion
of the same source energy to that stress. Assume its variation
inside is nonnegative, the compensating loss is outside the larger
ball, and there are no other stress changes in either ball.

For concentric balls $W_S(r)\ge (S/R)W_R(r)$.
[Lean's doubling bound](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceApertures.lean#L40)
gives the case $S=2R$ for any nonnegative shell distribution.
Even if the centres differ, containment in flat space gives
$r'\le r+S-R$ for a point at inner distance $r<R$. Hence

$$
W_S(r')-W_R(r)\ \ge\
\frac{(R-r)^2}{2}\left(\frac1R-\frac1S\right)>0 .
$$

The [static de Sitter weight](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2603)
also increases at fixed source distance $r<R$ on its proper-radius
domain. For $W=(\cos Hr-\cos HR)/(H\sin HR)$ even
$(\partial_R+\partial_r)W=(1-\cos H(R-r))/\sin^2 HR$ is nonnegative.

Thus if the measured slopes are $a>b$, approximating them both
by a nondecreasing prediction requires an absolute error of at
least $(a-b)/2$ at one size. This is 0.074210 nats per edge unit
for the internal reader and 0.549306 for all witnessed faces.
For concentric flat radii with ratio $\lambda>1$ the stronger
bound is $(\lambda a-b)/(1+\lambda)$, or 1.171905 for the internal
reader at doubling. No ratio of proper radii follows from the two
contact sets alone.

This tests a proposed identification of the entropy and energy
on these records. The preparations do not establish proper balls,
a quiet conformal reference, the spatial support of the stress,
or equality between this discrete record entropy and the ball
entropy. An independently measured area response at fixed volume
is a further premise of the [Einstein comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2627).
No inference about the strength of gravity follows from this
exclusion alone.

## Fixed volume with a clock-based area

Suppose both area and proper volume are inferred by one fixed procedure
using only the later passive clock, price and payment survey, including
any signal identified from that survey alone. Its entire law stays
fixed. The derivatives of those inferred quantities vanish. The
observed edge entropy has a nonzero derivative in every row of the
uniform table. Thus $S'+\eta A'=0$ fails for this identification,
for every finite $\eta$. The [stationarity implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L35)
requires a two-sided admitted variation, saturation and an entropy
ceiling at the same fixed proper volume. These assumptions cannot
all hold for this choice of readings. The [fixed-participant](FIXED.md)
internal readings give the same conflict. Geometry that uses additional
records, or a region entropy different from the selected edge record,
requires its own comparison.
