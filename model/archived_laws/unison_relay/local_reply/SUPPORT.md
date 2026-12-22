# Can one local word carry a reply when the middle is uncontrolled?

**Yes, under the endpoint preparation below.** With a uniform
random ballot, changing the reply bit increases the probability
of a vacancy at 1 on its third close by more than
$2.8777\times10^{-11}$. This lower bound is small because the proof
counts only one pair of routes. It establishes positive information.
It supplies no estimate of a typical success rate.

[Apparatus](PLAN.md) · [Rule](../law.py) ·
[Finite implications](Support.lean) · [Counts and tails](support.py)
· [Numerical certificate](support.json) · [Checks](test_support.py)

## 1 · Domain and hypotheses

Take the complete level-zero graph. Start with 1 vacant, 9 double
and all others single. Use a uniform random permutation of the 20
ballots or the [fixed comparison ballot](../watch/round_runs.py).
In the random case the ballot is independent of the noise.
Use the mathematical Relay law with independent standard normal
inputs for offers and meters, fresh detector uniforms, and exact
real arithmetic. The bounds concern this ensemble. They are not
frequency claims about a finite list of seeds or a floating-point
sampler.

On writes 1 through 3 only homes 1 and 12 control an offer. Each
sets **its own error** to $-12$ standard deviations on its three
contacts. The two exceptions are these.

* On write 2 a send bit $A=1$ sets 1's error against 0 to $+12$.
* On write 3 a reply bit $B=1$ sets 12's error against 11 to $+12$
  only when the last local word committed by 12 on write 2 records
  a vacancy.

The other end of every comparison stays random. All closing errors,
turns induced by the actual offers, sign outcomes and priority
computations use the ordinary law. After write 3 lift the controls.
An unmatched pair has a finite positive probability of meeting in
a bounded number of further writes. For example, fresh odd offers
can move the double along a shortest path to the vacancy one step
per write, holding both elsewhere until the compulsory exchange.
With the finite graph and fresh offers this gives almost sure
settlement. No later read determines eligibility.

Write $R$ for a vacancy at 12's second close and $Y$ for a vacancy
at 1's third close. The test reads just the final local contact
code at the deadline, using zero if that write never occurs.
For the outgoing channel compare $R$ at different $A$. For the
reply channel fix $A=1$ and compare $Y$ at different $B$.
No trial is selected for a favorable path, activation or survival.

## Why the off setting cannot hide a negative contribution

Couple the settings using the same exogenous draws, indexed by
write. Pre-draw unused entries if a run stops. This pairs potential
outcomes for the proof. Neither receiver needs the other history.

Let $W$ be the event that any of the 18 random **peer** inputs on
the controlled contacts has absolute value at least 12. The two
offers share an electric mean and a positive scale. Outside $W$,
each station always wins at $+12$ and loses at $-12$. With $Q$
the upper tail of a standard normal,

$$
 \Pr(W)\le 36 Q(12)<6.4\times10^{-32}.
$$

The [split rule](../../chime/sphere.py) cannot create a vacancy.
A vacancy at a station losing every offer stays there against
singles. Meeting the double removes both defects regardless of
offers. Thus outside $W$ the disabled launch cannot deliver a
vacancy to 12. On the return comparison $R$ is common to both
settings. If $R=0$, the settings are identical and the outputs
agree, even if $Y=1$. If $R=1$ and the reply is disabled, outside
$W$ the only vacancy stays at 12 or disappears. Hence $Y=0$.

For either channel let $S$ denote the sufficient event specified
below for that leg or pair of legs. Write $Y_0,Y_1$ for that
channel's disabled and enabled outputs. On $S$ outside $W$ they
are 0 and 1 respectively. Elsewhere outside $W$ the difference
is nonnegative. On $W$ it is at least $-1$. Consequently

$$
 Y_1-Y_0\ \ge\ 1_S-2\,1_W,\qquad
 \Pr(Y_1=1)-\Pr(Y_0=1)\ \ge\ \Pr(S)-72Q(12).
$$

The second copy of the error bound accounts for possible overlap
between the sufficient event and failures. This argument allows
false answers when there was no request. With $A=0$, flipping $B$
can make any difference only on $W$.

## The sufficient events

The outgoing route on write 2 is $1,0,4,7,17,12$. The return on
write 3 is $12,11,10,15,5,1$. For the request event use the first
route alone. For the reply event require both. Each event constrains
only exogenous random variables in the probability calculation.
**There is no intervention at an intermediate home.**

**Keep 9 double.** On each write through the relevant deadline
count the three ordinary comparisons at 9 in which 9 has the
higher offer. Its neighbors 2, 18 and 19 are off both routes.
The first write now has no gain outside $W$. A changed detector at
a former vacancy on the second write cannot move the held double.

**Launch before the tied contacts.** The [force](../../unison_loom/connection.py)
is subtracted from the electric update. The signed central force
including the step, from a single oriented pentagon, is

$$
 \frac13\frac65\left(a-\frac35(a+b)\right)
 =\frac{2}{25}(2a-3b),
$$

where $a,b$ are the imaginary triplet and doublet traces. Reversing
an edge changes the sign. Unitarity gives $|a|\le3, |b|\le2$.
The two incident rings together contribute at most $48/25=1.92$
in absolute value per write, including noncommuting openings.

The launch edge has a single at its lower address and a vacancy
at its higher address. Neither endpoint recorded a sign on the
preceding write along this route. In particular 12 ends that
write vacant and 11 has had no transfer. The [priority](../../unison_reply/law.py)
is the preceding lower-address close minus $1/2$. No earlier gain
occurred on the release edge itself. Count closing **errors** greater
than $2.42$ on 0–1 at write 1 and, for the reply, greater than $4.34$
on 11–12 at write 2. The closing variance is 3, so these independent
events have probabilities

$$
 u=Q(2.42/\sqrt3),\qquad v=Q(4.34/\sqrt3).
$$

These conditions ensure positive priority. Other positive contacts
can occur earlier. They either hold the defects or do nothing.

**Continue through the tied contacts.** Priorities are fixed at
the start of the write. The four remaining route edges and the
unused side contact at each of the four interior homes all have
two starting singles and hence priority zero. Count the event
that these route edges are in the required order and the side
contacts do not divert the vacancy, as detailed below. On the
three interior route edges require the ordinary higher offer to
favor the home currently vacant. Each of these independent bits
passes the vacancy along. The last comparison is automatic outside
$W$ since the receiving station loses its offer. Its other offers
keep the vacancy there. The total number of prescribed ordinary
bits before counting side contacts is $6+3=9$ for the request or
$9+6=15$ for the reply.

## Exact ballot and side counts

Higher ranks come first. In a tie, the ballot compares the two
endpoint ranks sorted from larger to smaller, in descending
lexicographic order. Of two edges sharing one home, the earlier
one therefore has the higher rank at its other endpoint.
On a residual path $a,b,c,d,e$ after the first launch contact,
the four edges occur in order exactly if
$r_a>r_c>r_e$ and $r_b>r_d$.

A side offer only matters between arrival and departure at a given
home. For example at 4, home 3 can divert the vacancy exactly when
$r_0>r_3>r_7$ and the comparison favors 4. At the first intermediate
home 0, arrival has positive priority. The side offer matters when
$r_6>r_4$. Each such contact costs a factor $1/2$ for holding.
All required offers are on distinct write-contact pairs.

The table writes $a>b$ for $r_a>r_b$. The count at index $j$
is the number of relative permutations satisfying the required
order and needing $j$ side holds. For a row with $n$ homes, divide
$\sum_j \mathrm{count}_j/2^j$ by $n!$.

| Use | Required order | Tests for side holds | Counts from index 0 | Weighted mass |
|---|---|---|---|---:|
| Outward | 0>7>12 | 0>3>7, 7>8>12 | 11, 8, 1 | 61/480 |
| Return | 11>15>1 | 11>14>15, 15>19>1 | 11, 8, 1 | 61/480 |
| Outward alone | 4>17 | 6>4, 4>16>17 | 5, 6, 1 | 11/32 |
| Both legs | 4>17, 10>5 | 6>4, 4>16>17, 16>10, 10>6>5 | 32, 70, 64, 14 | 113/960 |

For the request multiply rows 1 and 3. For both legs multiply
rows 1, 2 and 4. In either calculation the factors use disjoint
rank sets. Row 4 keeps the shared ranks at 6 and 16 together.
The fixed ballot instead needs one hold at 17 for the outgoing
route and one at 5 on the return. Calling the two resulting
ballot and side factors $b_R,b_Y$, the witness probabilities are
$b_R u/2^9$ and $b_Y uv/2^{15}$. The rank conditions depend
only on the ballot. The fair comparisons and closing errors
used here are independent of it and of each other.

## 2a · Information in a single local journal

| Ballot | $b_R$ | $b_Y$ | Request probability gap exceeds | Reply probability gap exceeds |
|---|---:|---:|---:|---:|
| Uniform | 671/15360 | 420473/221184000 | $6.9263\times10^{-6}$ | $2.8777\times10^{-11}$ |
| Fixed | 1/2 | 1/4 | $7.9275\times10^{-5}$ | $3.7844\times10^{-9}$ |

The reply gap is unconditional over request outcomes at $A=1$.
Since both choices agree when $R=0$ and $B$ is independent of $R$,
the conditional gap given $R=1$ exceeds the displayed lower bound
divided by $\Pr(R=1\mid A=1)$. The receiver at 1 needs no knowledge
of this conditioning event.

For an independent fair input bit and gap $\delta$, reporting the
local result as the bit succeeds with probability $(1+\delta)/2$.
The corresponding mutual information is at least
$\delta^2/(2\ln 2)$ bits. Indeed the binary entropy function in
bits has second derivative $-1/[p(1-p)\ln2]\le-4/\ln2$.
Apply the midpoint concavity inequality to that entropy plus
$2p^2/\ln 2$ at the two success probabilities, extending by
continuity at the endpoints. This is positive information even
when a short sample cannot distinguish the answers.

[Lean](Support.lean) verifies the local split, actuator inequalities,
force and priority bounds, adjacent ballot comparisons, arithmetic
from the counts, coupled-event inequality and its finite weighted
sum, numerical floors given rational tail bounds and the fair-bit
decision advantage. The graph argument and independence hypotheses
are explicit above. [Python](support.py) checks the graph, enumerates
only relative rank permutations and encloses the tails using
160-bit ball arithmetic. Neither calculation is an experimental
success count or a machine-checked proof of the complete simulator.

## 2b · Scope of the timing comparison

The policy at 12 uses its own second committed local word.
The reply deadline is the third local close at 1, two reference
intervals of $\pi/(6\ln 3)$ after its first close. No shared clock
offset is required. Reading one contact word gives information,
without identifying the actual path on a particular trial.
The calculation does not provide a spatial trajectory of a particle,
a physical propagation speed, an identified proper duration or the
availability of the actuators to an unaided observer.
