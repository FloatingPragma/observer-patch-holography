# Which way does electric energy move at the first exposed contact?

**2a · On N the link gains more than .00609 radians. On P it loses
more than .01721.** These bounds cover every mixture and coherent
combination of the two low lines within each family. The charge
arrival rates overlap. Two charge frequencies predict a separate
exchange-sign reading without sorting the arrivals by charge.

[Forecast](moving_work.json) · [Calculation](moving_work.py) ·
[Native contact check](test_moving_work.py) · [Companion comparison](contact_work.md)

## Hold out the sign

Use the [C3 experiment](../row_13/neutral_gap.md) on the 456 mobile
seats, Level 202 r7904, release `20261203-electric-seams-v1`,
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
These are simulated follow-ups with parked faces, a fixed companion
and an aligned count including waits. X = 1557806145 starts vacant.
The first contact with Y = 1557806147 is on write three. The incoming
X→Y field a is 0 on N and −3 on P in thirds. Other active contacts
at that write are disjoint.

On fresh copies stop immediately after C3. Record the flag that the
**total** XY charge is nonzero and the sign of the full XY exchange,
including its electric write. They commute. Keep the two orders coherent.
Score the sign on a flag and zero otherwise, with mean S over all trials.
Recording the outgoing X charge first and forgetting it gives **S = 0**
while preserving the charge frequencies below.

For charge c = +1 or −3 at Y before contact, a hop changes the link
price by Δ(c) = k c(2a+c)/4. Use the independent [D–L calibration](../row_26/contact_transfer.md)
g = π/4, k = 1/27 on its short branch. Before C3 the flagged orders
have zero mean exchange sign since X is empty. With T the exchange,
the conserved generator on this link is the electric price plus
g(I−T). Hence

    W = Δ(+1) H₊ + Δ(−3) H₋ = g S.

Here H are unconditional probabilities of the two charged arrivals.
Unflagged orders cost zero electric change and conserve their own
mean sign. Alternatively measure odd rates on all attempts without
checking the flag. The rate before C3 minus the rate after on
separate copies gives W/(2g).
The [registered work reporter](../../dynamics.py) multiplies W by six.

## Charge-only forecast and control

On other copies X counts any charged arrival A at C3. On hits use
the vacant reference at 1557806146 and the [four detector writes](../row_13/neutral_gap.json).
Count a hit followed by charged return at X as J, retaining misses
in both denominators. With calibrated return probabilities r₊, r₋,

    A = H₊ + H₋,     J = r₊ H₊ + r₋ H₋,
    W = α A + β J,   β = (Δ(+1) − Δ(−3))/(r₊ − r₋),   α = Δ(+1) − β r₊.

| Family | α | β | W | S |
|---|---:|---:|---:|---:|
| N | .235110 | −1.890186 | .00609 to .00932 | .0077 to .0119 |
| P | .323490 | −2.427312 | −.02027 to −.01721 | −.0259 to −.0219 |

Even without the family name, **A/8 − J has the sign of S** here,
with magnitude above .0034. This threshold was chosen from the
calculation. Putting an upper at Y after the hit instead, by the
reference swap, makes that contrast below −.00017 on both families.
This changes the detector input after the energy transfer.

For each score use the two lines, their equal sum and their equal
sum with relative i. For rates u,v,x,y the endpoints are
z ± hypot((u−v)/2,x−z,y−z), z = (u+v)/2. The [source allowance](../row_13/neutral_gap.md)
of .000021 for a unit-norm observable costs at most .25 times that
on W and 1.125 times that on the charge contrast. The table includes
these allowances. With fixed calibration, another .001 error per A,J
costs at most .002751 in W. At .001 per joint sign frequency the
marked and coherent predictions remain separated. Use .0001 per
rate to resolve the smaller changed-reference contrast. These are
precision requirements.

**1 · Limit.** This is a local electric change on two different
incident fields. As in the [companion test](companion_gap.md), add ξQ
to the price assigned to each region, with Q its charge in units of e.
The additions sum to zero on the complete neutral guide at every
write. They shift the attributed mobile P price relative to N by ξ
without changing any of these comparisons.
An independent relative rest reference remains open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_15.moving_work` from RER.
