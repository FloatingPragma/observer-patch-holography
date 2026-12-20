# When the same transfer comes back

**Observer 9 saw a one-write delay for both signs of a source.**
A [single-detector control](#which-comparison-costs-an-extra-write)
reproduced the delay without the source and removed it with the source
present. The result identifies a wait in the measured itinerary.
It leaves a metric range and any gravitational contribution unresolved.

[Archive reader](retrace.py) · [Counts and witnesses](retrace.json) ·
[Control plan](MATCHED_PLAN.md) · [Full runs](matched_runs.py) ·
[Deliveries](matched.npz) · [Seals](matched_receipts.json) ·
[Analysis](matched.py) · [Results](matched.json) · [Tests](test_retrace.py)

## 1 · What survives a round trip?

A retrospective scan uses the complete L0 [exchange](../exchange/README.md)
and [path](../strings/README.md) settlements. Each of 1,670 distinct
active records has 20 agreeing recipients. We recompute the active
commitments across 36,630 writes. The inputs are controlled preparations.
No incidence rate under random initial conditions follows.

Begin at release on 3 or 26. At each home follow a vacancy or double
when it exchanges with a single. Require reciprocal words in the
received orders. Stop a trajectory at any encounter with another
non-single, even one of the same charge. An exact retrace has a
simple outward sequence of homes and returns along the reverse
sequence, with waits permitted. Require disjoint corner sets at the
origin and turn. Each local sequence is fixed. Exchanging the order
of disjoint comparisons cannot affect this tracing. The same
trajectory can contain nested windows. The scan measures continuity
of an imbalance. Long-lived particles, conserved energy and a freely
chosen reply are additional questions.

| Preparation | Settled arms | Arms with retrace | Windows | Windows in adjacent writes |
|---|---:|---:|---:|---:|
| Early release, fresh offers | 768 | 112 | 152 | 10 |
| Early resolution controls | 48 | 7 | 14 | 0 |
| Delayed release | 384 | 68 | 108 | 2 |
| Hidden bearing | 256 | 27 | 41 | 2 |
| Bearing sweep | 48 | 0 | 0 | 0 |
| Path calibration | 14 | 0 | 0 | 0 |
| Path discrimination | 96 | 10 | 13 | 3 |
| Path signal | 56 | 8 | 11 | 1 |
| Total | 1,670 | 232 | 339 | 18 |

Each window belongs to one arm. The following comparison across arms
is separate. Within the 256 fresh early, 16 resolution and 128 delayed
triplets, match on charge, outward path and departure write in all
three source settings. These sets supply 20, 0 and 15 matched
windows respectively. Exactly **one of 35** has different return
labels. The selection uses completed histories and can omit source
effects on the path or survival itself. For example reversal changed
whether there was any retrace in 31 of the 256 fresh early triplets.

## 2a · Which comparison costs an extra write?

Delayed triplet 127 uses the 1–2 impulse and the two probes released
on 26. The recorded gains on **all** seams agree on 26–30 across
the three source settings. Home 9 sends a double toward 2 on 28.
It passes to 1 on 29, to 0 on 30 and back to 1 on 31. Both remaining
moves, 1 to 2 and 2 to 9, occur on the same write. At 9 word 52
facing 2 records $(1,2)\to(2,1)$. The path identity uses the other
delivered words. The local return uses 9's own record.

The [calibrated field cost](../exchange/MATCHED.md#2b--include-the-ring-energy)
uses the midpoint of the opening offers on 26 and the real loop
traces on 26, which both refer to the field before release. Subtract
the neutral arm to cancel common errors. For midpoint differences
$e$ and summed real trace difference $v$, the comparison is
$e^T e/12-6v/25$. The two signs give 0.09807943 each relative to
zero. This is a paired field reading. The cost has no established
conversion to gravitational mass.

| Source on 1–2 | Plus probability at 1 on 30 | Original sign | Close on 0–1 | 9 receives on |
|---|---:|---:|---:|---:|
| − | 0.242822 | + | 0.346923 | 32 |
| 0 | 0.263531 | − | 0.173520 | 31 |
| + | 0.166165 | + | 0.000152 | 32 |

The detector consumes uniforms only for active reads. The signed
preparations use 12 draws through 29 and the neutral one uses 10.
Thus a common stream still gives different inputs at the targeted
read. This issue concerns detector draws. The offer and field meter
streams run on a separate fixed schedule.

**Prediction before intervention.** After write 30 the loads at
0, 1, 2 and 5 are 2, 1, 1 and 1. At 1 the [priority](../../unison_reply/law.py)
for visiting 0 equals the measured close minus one for a plus sign
and equals the close for a minus sign. The scores for 2 and 5 are
zero. On plus, 1 visits 2 before receiving the double from 0. It must
wait at least until 32 to forward it to 2. On minus the opportunity
occurs on 31. The actual onward transfers in either case still
require suitable offers.

**Control.** Run all three openings afresh. Change only the first
uniform of the two detector reads on 30, at 1 and 6 in that order,
drawing the original vector first. Keep subsequent stream values
in order. This is a controlled detector input, with the [usual sign
test and reset](../../unison_weave/law.py). All earlier readings and
all other measurements through 30 agree exactly within each source.
The [conditional hand reader](../trace.py) calculates the thresholds
above from the ordered encounters and recorded contrasts.

| Uniform at 1 | Return with − source | Return with 0 | Return with + source |
|---|---:|---:|---:|
| 0.01 | 32 | 32 | 32 |
| 0.99 | 31 | 31 | 31 |
| 0.20 | 32 | 32 | 31 |

All nine [forecasts](MATCHED_PLAN.md) held. Including three native
replays, these 12 complete executions contain 524 active writes and
240 local seals. The pinned Collider and an opposite legal order agree
on each. They give **six distinct active histories**, three already
present in the archive. Repeated settings selecting the same sign
agree on the whole settlement. No additional independent sample is
claimed.

The detector uniform enters the [law](../law.py) only through this
binary comparison. Both branches have now executed at each setting.
With all other draws fixed in sequence and a fresh uniform just at 1,
the conditional mean difference between arrival and departure labels
is exactly $3+p_+$ for the corresponding plus probability. The two
signed means average **0.05904 writes earlier** than the neutral mean,
reversing the original one-write contrast. This statement conditions
on one selected preparation and the remaining streams. Its spread is
a Bernoulli spread, with variance $p_+(1-p_+)$. A change of sign in
this comparison says nothing by itself about attractive or repulsive
gravity. A model of distance must first separate this local wait from
travel in another independently calibrated channel.

## 2b · Can all transfers use the field timing or one flat radius?

**Earliest return.** In all three early arms `1-20-0`, `1-20-1` and
`1-20-2`, observer 14 records a vacancy leaving on 3 and returning
on 4. The first seam is visited only once per write, making this the
smallest possible label separation for an exact reversal. The
itinerary is 14–10–15–6 on 3 and 6–15–10–14 on 4. At each move the
sender reads 12 and the recipient 28. Site 6 has no detector sign at
the turn. On 4 home 14 immediately relays the vacancy to 13. The
three early settings have pre-release costs 0.08955326, 0 and
0.08955326 by the same paired method on 3. The trip alone cannot
distinguish them.

**Field support.** Hold all other gains fixed and vary one gain on
edge $e$. The [field update](../../unison_loom/connection.py) evaluates
the gradient before incorporating that gain. The same close can
change only at $e$. The next kick reads loops around its two corners.
Inductively the earliest affected close on $f$ is at least the
distance in steps between seams sharing a corner. The 14–10 and
15–6 seams have corners $(3,9)$ and $(4,5)$, joined via $(9,4)$.
This takes at least two further writes in each direction. Both
vacancy legs finish in their starting write. In 300 windows across
212 arms at least one leg precedes the isolated field bound. The
actual moves cause additional gains along the way. These observations
exclude timing every local transfer by the isolated field response.
The bound is on dependencies of reports indexed by write. It assumes
no synchronization or clock conversion.

**Origin clock.** Assign each active interval at the origin its
reference period $P=π/(6\ln3)$. If a departure within interval $a$
and a return within $b$ must bracket both legs, allow up to
$(b-a+1)P$ including all dwell. For adjacent writes there is no
positive lower bound from these labels alone. At unit limiting speed
the static flat one-way distance for a round trip is at most $P$ in
that case. Arrival and departure phases within a write are unknown.

Independently transfer the [ordinary-start action ruler](../OPTICAL.md)
and identify the reference period with the stationary boundary period.
The 100:1 likelihood screen at fixed noise and within the chosen
action family gave $R/P\ge1.57511$ on seven other starts. Assume the
[regular chart](../../unison/round_screen/geometry.py) and local causal
motion between closed patches. Let $c=1/\sqrt5$. With one antipodal
corner pair the [sharp patch proof](../echo/PATCH.md) gives the minimum
chord $0.973929R$. With two antipodal pairs a single corner pair has
positive dot product $c$. Its two coefficients are bounded by the norms
of their respective convex combinations, so the maximal normalized
dot product is $c$. With three pairs all dot products are at most
$-c$ and normalization can only decrease them. Both latter bounds are
attained at corners. The reader distinguishes all three types.

All 18 adjacent-write windows have the first type. Even with arbitrary
points in each patch they require at least **3.068 periods** in flat
space against at most **two available**. In total 103 windows across
91 arms violate the corresponding flat lower bound. This is a conflict
among the stated placement, causal transport and ruler assumptions.
It supplies no superluminal speed measurement. The appointment process
can order several encounters within an interval. The data leave open
different placements, a different optical calibration or a description
in which these particular transfers carry no localized timing signal.

## Reproduction

From the repository root with the adjacent Collider checkout, the
second command executes the twelve controls again and verifies the
saved archives.

~~~sh
base=model.candidate_laws.unison_relay.radar
python -B -m "$base.retrace"
python -B -m "$base.matched_runs" ../large-defect-collider
python -B -m "$base.matched"
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/radar/test_retrace.py
~~~
