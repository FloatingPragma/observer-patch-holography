# How many charge transfers can neighbours recover?

**On 481 Level 202 contacts, the archived changes at the formerly empty
ends were −3 on 251 and zero on 230**, in thirds of the parent unit.
Give every contact its own unknown real transfer. After one field
comparison, neighbours alone recover **450** of them. **15 direct
readings** settle the other 31. Withhold those local reports and
even an unlimited sequence of subsequent free field changes could
miss a sharp split into halves at 18 contacts at once.

[Smallest first comparison](MINIMUM.md) · [Plan and follow-up](DESIGN.md) · [Exact reconstruction](solve.py) ·
[All formulas and controls](record.json) · [Finite implications](Interval.lean) ·
[Tests](test_solve.py) · [Independent checks](AUDIT.md)

## One listener suffices if the law uses one common pair

On [faces 38077 and 38078](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0),
1360103519 on gateway 0, port 2 and 1360103517 on gateway 1, port 1
share a link. Neither participated in a conversion. On the first
comparison 1360103519 reads +1/3 and its neighbour the opposite.
For this geometry their first reading multiplied by −9 gives the
transfer to 1360103513 opposite 1360103518. It gives **−3** even
allowing every other active link an independent unknown impulse.
Reversing the sign predicts +3, contradicted by the local report.
A half transfer would have given +1/6. Absolute error below 1/12 on
this listener separates those hypotheses with a nearest-value test.

If each conversion always gives the same two sharp values in either
order and they sum to a separately calibrated −3, this one record fixes
the two values at −3 and zero. [Lean proof, common_pair](Interval.lean).
The [parent comparison](../centered_work/README.md) uses a full exchange
on a separate chart. Transferring its scale assumes a common coupling.
For the registered rule the [cut theorem](../CHARGE_SECTOR.md)
then excludes two sharp halves of that one isolated source during
quiet services, full exchanges and free steps on the balanced preparation.
That preparation differs from the archive's initial reference.

**What if the products can differ between births?** The rest of this
test drops the common-pair assumption. It tests how much of the same
conclusion is accessible to observers in a crowded neighbourhood.

## Keep all possible interfering contacts

The [public two-ring patches](../../../particles/observer_census/free_field/rest_term/README.md)
of release `20261203-electric-seams-v1`, radius 7,904, shot 0,
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`
give 1,189 panels. Retain the 481 distinct strict contacts on their
central faces. Include all 5,185 strict contacts in the two rings and
on their boundary as unknowns, counting each physical seam once.
The [Collider replay](../../row_09/quiet_witness/receive.mjs) takes
changes on the archived openings using [the field rule](../../../SPEC.md#electric-seams).
These are calculated readings on matched copies. No archive observer
collected all the panels. Waits count successive updates in each
listener's [declared schedule](../../../SPEC.md#declared-construction).

A quiet owner made no strict repair. Start with only seams with two
quiet owners. Initially the magnetic difference vanishes. Let C be
the signed seam-by-face incidence, K the diagonal of corner counts
and x the opening impulse on each seam in one orientation. The
[area-weighted step](../../row_09/quiet_witness/README.md#how-much-the-field-tells-us)
gives the successive differences

    P = (2/3) C K⁻¹ Cᵀ
    y₁ = −P x
    y₂ = 2 y₁ − P y₁.

Use first differences only where both incident faces are complete
and second differences only one ring further inside. Include all
nuisance impulses in both equations. No response table or product
draw enters the inverse. The initial load determines the sign for
reporting at the vacancy. Check every identity of linear forms
before comparing its predicted value with the source record.

| Reports compared | Rank on 5,185 unknowns | Individual targets forced | Further independent real numbers needed for all 481 |
| --- | ---: | ---: | ---: |
| Two quiet ends, first wait | 4,856 | 447 | 21 |
| Two quiet ends, both waits | 4,942 | 448 | 18 |
| Both waits and three first readings with one quiet end | 4,945 | 450 | 15 |
| First wait alone and six first readings with one quiet end | 4,862 | 450 | 15 |

Divide the target coordinate forms by the span of the measured rows.
A zero remainder gives the exact recipe. The rank of all remainders
is the number in the last column. Each extra scalar linear reading
can reduce it by at most one. Taking a basis from the target forms
attains the bound with direct reports. Thus six additional reports
are minimal to reach 15 from the first row, three from the second.
With the allowance fixed at 15 direct target readings, exactly
[500 first increments](MINIMUM.md) suffice and fewer fail in this menu.
The six additional seams have one quiet end. The other end participated elsewhere.
None is an opening being inferred. The 15 direct readings do use
the original contacts. These minima concern the stated banks and
linear reports, with arbitrary independent real transfers.

## Which halves could no later field change distinguish?

The remaining directions are fourteen pairs and one triple of
contacts. Each direction changes only its two or three impulses.
Every affected face sees zero total change in circulation. We check
both incident faces for every changed link. Hence the opening
difference d satisfies Cᵀd = 0 on any common completion. It persists
unchanged, with no magnetic difference. By
[Quiet.same_change](../../row_09/quiet_witness/Quiet.lean)
the electric increments agree at **every** subsequent free comparison.
This proves that waiting longer cannot improve on 450. It allows
absolute readings on the affected links to differ.

For example, at [1183374 and 1187182](https://ldc.floatingpragma.ai/catalogue.html#pairs/all/1183374-1187182/0)
the former vacancies 1427981601 and 1427993104 report 0 and −3.
Giving both −3/2 changes opposite contributions by equal amounts.
This works simultaneously on nine disjoint pairs. These alternatives
are real-valued detector controls. They change the local coupling at
selected contacts. They are neither observed half charges nor a
single alternative universal split.

## Why excluding a half falls short of a whole unit

Separately bound every vacancy transfer between −3 and zero. In any
linear equation that attains its maximum or minimum over the allowed
intervals, every contributing unknown must attain the corresponding
endpoint. Iterating that rule and solving one-variable equations
fixes 462 targets from the two quiet waits. The nine pairs above
leave 18 undetermined. Exactly one other target has a continuous range.

On [panel 7431580–7431622](https://ldc.floatingpragma.ai/catalogue.html#pairs/all/7431580-7431622/0),
let x and z be the **double-end** changes on 1458034274–1458034369
and 1458022881–1458022883. Six quiet reports give 5x = 2z.
Since 0 ≤ z ≤ 3, this forces 0 ≤ x ≤ 6/5. A half would be 3/2.
The [control](record.json) changes four currents to reach 6/5 while
preserving the entire two-wait bank. Interpolation with the actual
opening reaches every intermediate value. The endpoint corresponds
to a **2/5 and 3/5 split** if the total is −3.

One more comparison resolves x. The signed reports on
1458034272–1458034368 and 1458022689–1458034194 are −1/15 and +1/15.
Their sum times nine gives zero. The control changes the first to +1/15.
The quiet end 1458034368 can report the same first value with opposite
orientation. [Bounds and additional comparison](Interval.lean).

On the bounded problem, one direct report from each ambiguous pair
and one at x suffice after the two waits. Ten are necessary among
individual source reports since the ten controls change disjoint sets.
The [binary study](../../row_09/quiet_witness/README.md) needs nine
because it gives each contact just the two endpoint choices in advance.

## Limits and replay

All calculations use exact rational readings. With per-reading absolute
error ε, the absolute error of a recipe is bounded by ε times the sum
of its absolute coefficients. The largest such sum for the two quiet
waits is 444 on the 448 fixed targets. The six-term relation has sum
1,206, so errors below 1/804 keep x strictly below 3/2 given z ≤ 3.
Exact endpoint saturation assumes exact readings. All the bounds
assume the stated chart, initial support, magnetic reference and gain.

**OW-01 is locally Partial, expected 🚧.** The inference allows real
transfers. The [producer](../catalogue_echo/PRODUCER.md) fixes the
electric response before the observers acquire them. The [phase
consistency test](../catalogue_pairs/SELECTION.md) explains why the
known material identities do not choose these values independently.
These records strengthen the detector evidence and leave that choice open.

In [record.json](record.json), each recipe lists the two addresses in
ascending order, the sign converting the first reading to the vacancy
orientation, the first reading, stage, remote terms and any local terms.
Stages 1 to 3 are the first three table rows. Stage 4 includes the
15 direct answers. Remote terms give zero-based panel, wait, zero-based
seam, reading and multiplier. Local terms give the addresses, reading
and multiplier. Cycle entries give the addresses, direction and the
parameter value for a half. From RER with the sibling Collider checkout
run the following, using the project Python environment.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.quiet_currents.solve
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_01/quiet_currents/Interval.lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_09/quiet_witness/Quiet.lean
~~~
