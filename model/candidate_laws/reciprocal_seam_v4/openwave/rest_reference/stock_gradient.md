# Which added stock prices would the three holders detect?

**Two comparisons resolve both spatial differences. A uniform price is
invisible.** In all twelve [catalogue settings](energy_index.md) the
registered predictions give equal transfer and odd-sign probabilities
of 1/2. An extra half-radian price difference changes the sign reading
by over .155. These are simulated detector trials, not measurements of
new fields on the archived triples.

[Calculation](stock_gradient.py) · [Frequencies](stock_gradient.json) · [Checks](test_stock_gradient.py) · [Stationary lines](charge_lift.md)

## A terminal test on each contact

Use the same A,H,B triples and field references as the charge calibration.
Release 20261203-electric-seams-v1, Level 202 radius 13,952, seed 2026120202,
manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
For example take 1442341204,1442341236,1442341207. On fresh copies place
the neutral upper at A, a vacancy at leaf j and the lower at the other
leaf, with matching electric writes. Keep the exterior fixed and faces
parked. Supply one isolated A–j visit as a terminal analyser, paying
both link prices. Count one continuing record including the spectator's
wait. Use j = H then B on separate preparations. This does not change
the order of any free release.

For sensitivity only, **change the generator** by adding Σᵢ μᵢ nᵢ each
count. The nᵢ count occupied singles. Prices are static in radians per
count above vacancy, equal for all single labels at a holder, independent
of contact and paid even when waiting. Keep g = π/4, the fields, and
all detector calibrations fixed. No such term is added in registered v4.

Ask whether the upper moved, giving p. On separate copies test the odd
sign of the full exchange, giving O. The neutral exchange changes no
field. The spectator contributes the same price to both arrangements.
The initial odd weight is 1/2. Conservation of this visit generator
between the two stops gives exactly

    p (μⱼ−μ_A) = 2g (1/2−O).

This holds for any price, without a phase branch. A zero transfer loses
the comparison. The two rows at nonzero transfer span the plane normal
to (1,1,1). One link alone misses the spectator price.

| Added prices in A,H,B order | p | O at H | O at B |
|---|---:|---:|---:|
| Registered (0,0,0) | .500000 | .500000 | .500000 |
| (.2,.2,.2) | .500000 | .500000 | .500000 |
| (0,.5,−.5) | .489221 | .344276 | .655724 |

With absolute rate error ε = .0001 about either registered result and
exact g, the compatible magnitude is at most 2gε/(.5−ε) < .000315.
This is a resolution requirement. No independently measured difference
of proper durations or law coupling load to such a difference is assumed.

## A trace check and the remaining freedom

For each [bounded sweep](../consensus/three_way.md#a-bounded-action-from-the-source)
sum the three calibrated phases within parity b = 0,1 of upper-vacancy
interchange. Write Eᵢ for the electric price with the lower at i.
The active two-position exchange contributes trace 2g, the inactive
position another 2gb. The determinant of the two visits multiplies.
Continuing both durations from zero eliminates any integer turn, giving

    Σ qᵢ in parity b = 2 Σ Eᵢ + 4g(1+b).

This is also the sum of the three stationary duration prices per sweep
since changing basis between visits preserves trace. The independent
[duration readings](charge_energy.md) agree within six times the
per-count radius on each sum. The odd minus even sum is π in all panels.
The inference assumes the calibrated phases, including the idle term.

For uniform μ each visit on these six arrangements acquires the scalar
exp(−2iμ). Each continued phase increases by 4μ and both sums increase by
12μ. The difference, charge histories and measured excesses stay fixed.
The [strict opening](../row_02/split_clock.md#can-repeated-openings-fix-the-common-price)
also preserves two units of load when the incoming double carries two.
Even a calibrated opening cost leaves this shift free for matched total
exposure. A scalar commutes with every [booked single-code turn](../../GAUGE.md).
An independently priced reference sensitive to unequal integrated load
would add information. These measurements give no absolute rest mass.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.stock_gradient"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_stock_gradient"
~~~
