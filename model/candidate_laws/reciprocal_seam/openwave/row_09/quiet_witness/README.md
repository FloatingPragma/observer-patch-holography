# Where did the neutral partner form?

**Quiet neighbours can point to the neutral partner in 463 of 481 repairs.** On
the remaining 18, even a perfect record of every subsequent electric change
would leave nine independent choices. Ask one participant in each of those nine
pairs of repairs whether it ended up neutral. Together those nine answers and
the quiet readings recover all 481 assignments. This counts **where a product
formed**. Its arrival elsewhere and its mass remain open.

[Observer catalogue](https://ldc.floatingpragma.ai/catalogue.html#pairs) ·
[Design and follow-ups](DESIGN.md) · [First reading](decisions.json) ·
[Second reading](later.json) · [Nine answers](complement.json) ·
[Finite proof](Quiet.lean) · [Independent review](AUDIT.md)

## The comparison

In [one example](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0),
1360103518 and 1360103513 share a strict repair. A double and an empty site
become two occupied singles. One is neutral and one carries −e by the
[registered rule](../../../electric.py). We withhold both answers.
1360103519 at slot 0, port 2 and 1360103517 at slot 1, port 1 had no strict
repair anywhere. The field change at their shared seam after one free
comparison is +1/3 in units of e/3, with the other end reading its opposite.
The other assignment gives zero. With error strictly below 1/6 in those
units a nearest-reading test identifies 1360103518 as neutral. Opening the
two original reports confirms the answer. A sign reversal fails the joint
receiver check. A blank alone would imply the other orientation **only**
with that same certified strict repair and background.

These are calculated records after archived openings. Use the
[Level 202 paired comparisons](../../../particles/observer_census/free_field/README.md)
and [two complete rings](../../../particles/observer_census/free_field/rest_term/README.md)
of release `20261203-electric-seams-v1`, radius 7,904, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
We checked the mounted manifest and the Collider and catalogue hashes.
The groups compare matched copies with identical incident fields, no
initial magnetic difference, the same enrolled contacts and the same strict
locations and incoming charges. Outcomes of **all** strict comparisons
are withheld. A quiet witness uses neither participant at any such repair.
Readers align one or two of their own continuing records under the declared
[c2 and c3](../../../SPEC.md#declared-construction). We make no inference
about arrival at observer 0 or time in seconds.

## How much the field tells us

The 1,189 face pairs include 425 with a strict contribution possible. Their
489 mentions refer to 481 distinct strict contacts. A contact counts once
if any of its panels suffices. The comparison keeps zero openings. Area,
the field dynamics, guards, incoming charges and the allowed alternatives
are supplied. No random key or opening is given to the inverse calculation.

| Witnesses | Unique on shot 0 | Unique for every allowed assignment on at least one panel |
| --- | ---: | ---: |
| One wait, central faces and first neighbours | 455 | 444 |
| One wait, extend to the second neighbours | 459 | 447 |
| Also take a second wait on the inner witnesses | 463 | Not counted |
| Add nine binary local charge comparisons | 481 | Conditional on this field record |

For 221 of the 459 wider first-step identifications the repair wrote **zero**
current. The recorded guard and the ability to distinguish the alternative
give those zeros meaning. Using only the magnitudes of the full wider bank
also resolves 459 here. The true signed pair contrast alone can lose
individual responses. On the first aperture, 453 of the 455 have one
sufficient quiet seam, selected after examining the margins. In 1,176 of
the 1,189 panels the two central faces can be joined using just one or two
quiet readings. The 13 others have no such path in that aperture.

Write t for the signed sum of opening changes around a face and K for its
corner count. At a receiver oriented from the left face u toward v the
first increment is

    y₁ = (2/3)(tᵥ/Kᵥ − tᵤ/Kᵤ).

Summing along a path cancels the middle contributions. Multiplying the
result by −3 K₀ K₁ / (2 gcd(K₀,K₁)) gives the catalogue's integer pair
contrast. Uniform error below 1/72 per seam suffices to round this contrast
on all the indicated paths. This bound concerns that contrast only. For
the full detector [enumerate](infer.py) all local sharp assignments,
including every nuisance choice incident on the compared faces. A claim
survives only if every explanation of the records gives the same answer.
The wider comparison enumerates 52,320 assignments summed over 425 local
problems. The parts of the chart beyond the two rings cannot contribute
to the [second increment](later.py) on the inner edges. With oriented
seam-by-face incidence C, it is

    y₂ = 2 y₁ − (2/3) C diag(1/K) Cᵀ y₁.

We calculate those increments independently with the [Collider](receive.mjs).
For example, on 3988425–3988426 observers 1440574199 and 1440574198 read
−2/225 on their second comparison. The surviving opposite assignment differs
by at least 17/540. This is conditional on the first bank. The receipts
state exact values, with no sampling or laboratory precision assumed.

## Why exactly nine additional binary answers suffice

On [1183374–1187182](https://ldc.floatingpragma.ai/catalogue.html#pairs/all/1183374-1187182/0)
exchange the two hidden outcomes at contacts 1427981603–1427981601 and
1427993104–1427993107. Both readings change but their signed
contributions cancel around every face. The difference d has Cᵀd = 0.
The update leaves this difference fixed and the magnetic difference zero.
[Quiet.same_change](Quiet.lean) proves equality of electric increments at
any two counts by induction. This holds on any common completion of the
chart with no new interventions. A direct charge or an absolute electric
reading on a changed seam can still distinguish the two openings.

The [completion check](complement.py) finds nine pairs with disjoint
endpoints. After **both** waits each admits two opposite joint assignments.
Each change independently preserves all face sums. All 2⁹ combinations
are legal sharp branches of distinct strict contacts with the same incoming
preparation and guards. They need not share a simulator seed. Their
later electric changes agree. Eight binary answers, even chosen adaptively,
can separate at most 256 alternatives. Nine suffice by reading the first
oriented endpoint of the lower-index repair in each pair. Every predicted
second answer agrees with its sealed record. This minimum is for exact
identification on the compatible class with binary additions. It places
no lower bound of nine on multi-outcome instruments.

## Implications for other rows

The source of a field change can be independently checked for many openings.
A field record by itself need not label a unique material history, even with
perfect resolution. For OW-04 and OW-09, use the local answers where needed
before attempting to associate a later particle with an initial partner.
For OW-14 a change of location of a positive or negative reading still needs
an independently identified moving centre. For OW-23 and OW-29 this is a
source control on the declared chart. It supplies neither a change in
coupling nor a calibrated physical speed. No grade changes.

## Replay

From this directory with Python 3.11+, Node, the adjacent Collider checkout
and the mounted run, execute the following. Run the Lean command from RER's
`Lean` directory.

~~~sh
python3 -B infer.py
python3 -B later.py
python3 -B complement.py
python3 -B -m unittest test_witness
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_09/quiet_witness/Quiet.lean
~~~

## How much depends on allowing only two transfers?

The [unrestricted inversion](../../row_01/quiet_currents/README.md) permits an independent real transfer at every strict contact. Match [all 481 locations](comparison.json) by unordered endpoint addresses on exactly the same two quiet waits. **448** follow with no size restriction. Bounding transfers into the empty side between −e and zero resolves **14** more. Of the three tested assumptions, only the binary restriction resolves **one** further location, 1458034274–1458034369. The final **18** still need nine additional local answers under the binary assumption. The comparison using one quiet endpoint on further seams has a different aperture. The [cross-check](compare.py) replays the linear recipes before comparing both predicted ends. Run it from this directory with `python3 -B compare.py`.
