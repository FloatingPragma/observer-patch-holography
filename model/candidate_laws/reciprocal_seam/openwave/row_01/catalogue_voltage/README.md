# One ordinary Level 202 opening with no weak stock in the preparation

**Seven interior layouts put the intact parent at zero exchange cost
before a single weak label exists.** All give exactly one eligible
opening. On that opening a disjoint receiver reads the same mean for
wholes, quarters and halves. The mean of the **squares** distinguishes
them. The registered writer produces a full step and a zero. Centring
the parent alone does not force that result.

[Design](DESIGN.md) · [Exact enumeration](check.py) · [Cases and controls](readings.json)
· [Separate enumeration](test_source.py) · [Lean implication](Read.lean)
· [Catalogue source](../../row_26/catalogue_source/opening/NOTE.md)

## Which seats have to be filled?

Use release 20261203-electric-seams-v1, level202-r7904, seed 2026120202,
manifest SHA-256
c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac.
Add 1360240000 to every address below. The mounted archive fixes the
contact 1572–1575 on faces 77348 and 77458, enrolment and geometry.
All placements and receiver distributions below are simulated
follow-ups. The earlier experiment filled unused seats with upper
singles whose zero response would be at issue here.

Prepare a double at A = 1572 and leave B = 1575 vacant. Start with
no weak singles. For each double include three colour singles. Use
the common colour and parent calibration +1 and −3 in thirds. The
ratio also follows from absolute balance on this inventory with no
other sources, given common colour response. Every remaining seat is
vacant. A second double, if used, sits at one of A's other neighbours.
Require that A–B be the only possible double–vacancy service, before
looking at the ballots. The two neighbours 1240 and 1592 must be
occupied. A second double needs its own other neighbours occupied.
After A–B opens, both products are singles, so no other service can
activate. This is a statement about available services, conditional
on completion of the enabled one.

Start with stationary electric mean and zero magnetic mean. The
[opening calculation](../../row_26/catalogue_source/opening/NOTE.md#why-the-voltage-is-fixed-locally)
gives a dipole potential solving the graph Laplace equation at A and B
and all other sites. Re-solving on the 20 interior sites and checking
all four rim equations gives the same solution on every exterior
completion. Subtract its value at A and multiply by 204 to obtain the
integer levels in the data. All exterior sites have level −29. If
the charge-weighted sum of levels is L, the opening outward reading
at A toward B is v = L/204.

An intact transfer on a separate copy costs zero exactly when
(v + 3)² = v², or L = −306. This selects the preparations using just
the intact double. It does not use either product charge.

| Auxiliary double | Eligible interior layouts | Centred | Additional centred per exterior seat |
| --- | ---: | ---: | ---: |
| None | 16 | 0 | 0 |
| 1240 | 1,365 | 5 | 1 |
| 1592 | 364 | 2 | 0 |

Colour names are suppressed. For example, take doubles at 1572 and
1592 and colours at 1234, 1240, 1242, 1544, 1573 and 1595. With 1240
as the second double, replace any one free −29 seat in a centred
layout by an exterior seat. There is one such layout per added site.
The enumeration counts coefficients of the number of ways to choose
k exterior seats. All coefficients for k ≥ 2 vanish. The free interior
−29 seats suffice to represent every possible exterior voltage. Thus
two doubles are minimal for this contact, stock ratio and vacancy rule.
No minimum is claimed if different compensators are allowed.

## What the two pairs compare

Use the same c2 face chart, c3 count matching and c4 field units as
the catalogue opening. A and B compare the stationary link on preparation
copies. In the flight comparison allow ordinary repair alone. A receives
a shift w and B the opposite. All four coin and order terms are kept.
At the next shared field count 1243 reads toward 1240. Opposite signs
at the two ends check orientation. The [local propagation coefficient](../../row_26/catalogue_source/opening/PHASE.md)
is −1/9, independent of the stationary gradient. The receiver can itself
be occupied. Subtract the static reference of **that** preparation.

For any real split t the two shifts are 3t and 3(1−t), with equal
probability. The conditional change in mean field work is
w(2v+w)/36. The conditional displacement Y at the disjoint reader is
−w/9. For the mean of displacement squares on unsorted copies, subtract
the matched baseline and the independent background variance. A
stationary c5 blank translated on each branch satisfies this condition.
This is a calculated ensemble comparison, with no finite shot precision
claimed. In particular the square of the unsorted mean gives the
wrong observable.

| Shares | Mean work change at centre | Mean Y | Mean Y² |
| --- | ---: | ---: | ---: |
| Zero and whole | 0 | −1/6 | 1/18 |
| Quarter and three quarters | −3/64 | −1/6 | 5/144 |
| Halves | −1/16 | −1/6 | 1/36 |
| −1/3 and 4/3 | 1/9 | −1/6 | 17/162 |

At the centre the mean work change equals both t(t−1)/4 and
9 E[Y²]/4 − 1/8. Its vanishing forces t = 0 or 1 for every real
fixed split. The [Lean proof](Read.lean) checks the equivalence.
An absolute error less than 1/96 on each mean square separates the
first row from both fractional rows with positive shares in this table.
Finite precision cannot certify exact equality. Mixtures of different
splits can cancel the work. The [fourth moment](../distant_moments/README.md)
is a separate way to check support.

## What if only the mean work is known?

Without centring, zero mean work gives
153(1−2t)² = −153 − L. A rational t requires the reduced denominator
of 1−2t to have its square divide 153, hence it divides 3. Since
L ≥ −445, the only candidates are L = −153 − 17n², n = 0 through 4.
No allowed layout gives n = 0, 1 or 2. The whole cases give n = 3.
At n = 4 there are three interior counterexamples with shares
−1/6 and 7/6. An irrational same-sign split also works. Take only
one double and colours at 1234, 1240 and 1592. The voltage is −53/68
and (1−2t)² = 2/51. These are changed response controls.

**Independent check and standing.** A second Laplacian solve and
neighbour enumeration reproduced the seven centred layouts. The
preparation no longer assumes any weak charge. The law conserves the
field quadratic during free propagation. It imposes no zero field bill
across the material write. The [original price calculation](../../row_26/catalogue_source/opening/price.py)
inserts 0 and 3 there. The zero in this test follows from the same
assigned response. Independent evidence for the work balance or the
mean square, with the response left free, is missing. The stronger
isolation condition on an entire operation is [a different test](../short_exits/README.md).

From the research root, omit the archive flag without the release drive.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/catalogue_voltage
m=model.candidate_laws.reciprocal_seam.openwave.row_01.catalogue_voltage
.venv/bin/python -B -W error -m "$m.check" --archive | diff - "$p/readings.json"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider "$p"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$p/Read.lean")
~~~
