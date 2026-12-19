# A transfer and the next electric change at a separate edge

**On all four spheres the target openings agree with the measured
loop turns at the recorded timing.** Removing the source turn from
the loop reading before predicting that electric change fails on
each sphere. Reversing the turn or substituting the preceding
or following current also fails. The source and target edges have
no common home. They can belong to the same five- or six-home ring.

[Fixed plan](TRANSFER_PLAN.md) · [All 28 scores](transfer.json) ·
[Receiver 0](transfer.py) · [Receiver 1279](audit_transfer.py) ·
[Controls](test_transfer.py)

## 1 · What the contacts establish

Use the four ordinary [L3 settlements](../transit/README.md),
each separately. Receiver 0 gets the reports at its seal.
Each active write advances the origin’s reference by
$\pi/(6\log 3)$. The comparison aligns those local labels.
We use all lower-home gains, including pair removals. At label
$t$ both homes of a target have zero gain in **every** contact
of $t-1,t,t+1$. A transfer immediately undone would still exclude
that home. Thus the target has no direct current contribution
over this interval. The mask allows contacts and changes of order.

The counts below are target edge and label pairs with a nonzero
predicted linear pattern $-Bc_t$. They are neither independent
observations nor counts of particles. The comparison weights
favour the higher mean response early in each history. Smoothing
over four writes on either side reduces the noise of differenced
openings. The retrospective weights can depend on contacts
through $t+5$. They cannot be computed at departure.

## 2a · The two measurements

Write $Y_j$ for the average of the two opening offers and $X_j$
for the two complex traces at each corner. The signed circulation
$c_j$ comes from the transaction words. For stored ring senses
$A_{ev}$ and lengths $m_v$, use $B_{ev}=2A_{ev}/m_v$.
The [electric balance](../circulation/SOURCES.md) predicts the
following relation for the target signals before detector noise,

$$
Y_{t+2}-Y_{t+1}=-Bz(X_{t+1}),\qquad
z(X)=(2\Im X_3-3\Im X_2)/5.
$$

The right side gives the kick at $t+1$. It is already present
in that close. The independent opening at $t+2$ provides the
electric reading used here. The closing meters guide later
appointments, so we keep them out of the residuals.

**Where the timing comes from.** At $t\ge2$ the links used to
read $X_t$ precede $f_t$. Through this update the
[central turn](../transit/PHASE.md) multiplies the next ideal
traces by $e^{ic_t/9}$ and $e^{-ic_t/6}$. The transfer changes
the electric opening at $t+1$ on its own edge. A disjoint target
has no such change there. Its first possible change from this
field update is through the next kick. Changes to the next
appointments can affect $f_{t+1}$, which enters additively.
That current vanishes on the selected targets. The analysis
holds the actual gains fixed when comparing the field terms.

**Which turns fit?** Form the weighted sum of left side minus
right side. *Actual* uses the measured traces. *Absent* removes
the two phase factors of $c_t$. *Reverse* replaces $c_t$ with
$-c_t$. *Early* inserts $c_{t+1}$ in its place and *late* inserts
$c_{t-1}$. *Same* checks the unshifted balance one write earlier
with $X_t$ and $Y_{t+1}-Y_t$. Entries are signed residuals in
detector standard errors. Reject for magnitude above 3.570,
rounded up, with 1% family error for the 28 planned comparisons.

| L3 start | Target pairs | Same | Actual | Absent | Reverse | Early | Late |
|---|---:|---:|---:|---:|---:|---:|---:|
| 717002 | 143,728 | −0.94 | 0.07 | 6.62 | 13.06 | 4.84 | 4.90 |
| 818010 | 30,798 | 0.72 | 0.34 | 5.74 | 11.06 | 4.17 | 4.22 |
| 919006 | 70,423 | 0.86 | −0.28 | 6.10 | 12.42 | 4.31 | 4.38 |
| 1020040 | 118,222 | 0.52 | −1.01 | 5.73 | 12.38 | 3.94 | 4.00 |

The **effect** comparison subtracts *actual* from *absent*.
The electric measurements cancel exactly. This is a separate
estimate from the quadratures alone, conditional on the central
turn and electric balance. It estimates the electric contribution
of the recorded currents to this kick compared with omitting
them while keeping the incoming field fixed. Divide by the
weighted pattern $\sum_t w_t^\top(-Bc_t)$ to give a gain for
that contrast. These averages can differ with the sampled
orientations and labels. Intervals round outwards.

| L3 start | Conditional gain | Simultaneous interval |
|---|---:|---:|
| 717002 | 0.1050 | 0.1011 to 0.1088 |
| 818010 | 0.1602 | 0.1530 to 0.1674 |
| 919006 | 0.1338 | 0.1287 to 0.1388 |
| 1020040 | 0.1156 | 0.1115 to 0.1197 |

Conditioning on opening differences and steering errors fixes
the weights and the stop. Independent measurement errors
remain in each opening mean and trace quadrature. The
[variance calculation](TRANSFER_PLAN.md#uncertainty) combines
every use of the same opening or corner before squaring.
An independent computation at 1279 used the opposite endpoint
words and real sines and cosines. All four masks and all
28 decisions match. The largest absolute discrepancy in the
numerical summaries is below $10^{-12}$.

## 2b · What the test can identify

The timing comparison distinguishes prescriptions for predicting
the kick from recorded quadratures. It does not by itself reject
a different process in which the transfers never turned the
loops and both instruments still obeyed electric balance.
The [fair-sign comparison](../transit/PHASE.md) and finite turn
identity supply separate evidence for that link. The earlier
[direct fair-sign electric test](../transit/ELECTRIC.md)
remains inconclusive away from its source.

The result concerns an aggregate field contribution on these
recorded trajectories. Reversing one fair decision could also
change later gains and which targets qualify. No such alternate
settlement was used. The comparison gives neither an isolated
particle's signal nor an independent range, a radial dimension,
a measured light speed or a round trip on one clock.

## Replay

From the repository root with all four pinned survey directories,

~~~sh
p=model.candidate_laws.unison_shuttle.beacon
set -- ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010 ../runs/shuttle-L3-919006 ../runs/shuttle-L3-1020040
python -m "$p.transfer" "$@"
python -m "$p.audit_transfer" "$@"
python -m pytest -q model/candidate_laws/unison_shuttle/beacon/test_transfer.py
~~~
