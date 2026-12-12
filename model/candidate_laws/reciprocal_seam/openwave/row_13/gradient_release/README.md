# How much field work does the first separating exchange cost?

After the [two-service preparation](../../row_12/three_regions/README.md), waiting can let outgoing radiation pay for the first separation. With a fixed programme that cancels most of this radiation, **every deterministic sequence of full exchanges disconnecting the nine marked sites has a positive peak of mean field work**. Here the same sequence and waits apply to all copies of the selected probe class. Reading the internal assignment changes this result.

[Question](DESIGN.md) · [Preparation test](PREPARATION.md) · [Exchange words](CYCLES.md) · [Source and prices](readings.json) · [Independent recalculation and feedback](audit.md) · [Stronger endpoint comparison on a different herald](../uniform_release/README.md)

| Nine-site reading | Mean at release | Least peak above release, outward enclosure | Attaining first exchange | Without the programme |
|---|---:|---:|---|---|
| Neutral | 0.76008520 | 0.0325378 to 0.0329399 | 3 to 1 | −0.0076251 after four comparisons |
| Positive unit | 0.86988413 | 0.0160669 to 0.0163475 | 11 to 10 | −0.0120769 after three comparisons |

The interval bounds the infimum over arbitrary waits. The stated exchange gives the upper bound at every wait. The moved site carries colour with probability 2/3. These are costs in the registered quadratic work unit. Measurement and controller costs are separate.

## Production and records

Use the six alternating colours and the two initial doubles at 0 and 9. The [cycle compiler](cycles.py) translates the field by signed integer circulations using 1,112,332 scheduled exchanges. The opening half runs in reverse with opposite sign. At the common appointment execute the two strict services, the even weak comparison and the three alternating projections, then start the closing half. The free chart advances for ten intervals on either side of the services. Each receiver counts its own subsequent comparisons under c3. The programme continues for the requested finite record horizon. A scheduled exchange within a block supplies no free field interval.

For each of the 162 charge histories the [replay](measure.py) verifies the outward sums, the 27 area-weighted faces and the residual norm relative to the gradient. All residual norms are below 0.00159 in raw thirds. No assignment is read to choose the pulses. A common c5 transverse vacuum and the c4 displacement convention give the [fixed detector comparison](../persistent_comparison/README.md) under the residual tolerance 0.05. At every subsequent wait it finds all three groups and gives a joint minority contrast at least 1.467416 against a ceiling one for mixtures of independent groups. A separated coherent preparation may also have such a contrast.

## From the first move to every word

The conserved work above the common vacuum is
$$
W=(E^\top E+B^\top A B-E^\top C B/3)/18.
$$
Subtract the gradient of the current charges. The remaining square contains $\|E_{\rm res}-CB/6\|^2$. If the conserved raw residual norm is at most $r$ in root mean square and the exchange changes the raw electric reading by $d$, the mean price differs from its gradient value by at most $r\sqrt{\mathbb E d^2}/9$. This follows by expanding the square and applying Cauchy–Schwarz. The bound is independent of the number of free comparisons. All 36 primary columns encountered among singles and vacancies are quiet.

For each probe class, test all 105 enrolled edges. The only zero-price internal edge is the bridge 0–16. Its exchange preserves the distribution and the transverse residual. Exchanges off the nine with zero change leave the same charge law, including moving a neutral probe among vacancies. These are the only prefixes that can avoid paying a positive price. Disjoint simultaneous exchanges add their prices. The first remaining exchange therefore has at least the lower cost in the table. This proof allows an arbitrarily long quiet prefix.

In a control, read just which region has the minority charge. Choose one of the [three measured displacements](audit.md) on that same copy. The mean field change is negative in both classes. This destroys the joint interference test. It also shows why the price for an identical word on every copy is insufficient to establish an unrestricted breakup threshold.

## Reproduce

Use the sibling Collider and the release observations directory. The [receipt](readings.json) records the release, manifest, sphere and binary hashes.

    m=model.candidate_laws.reciprocal_seam.openwave.row_13.gradient_release
    .venv/bin/python -B -m "$m.cycles" --archive "$OBSERVATIONS"
    .venv/bin/python -B -m "$m.measure" --archive "$OBSERVATIONS"
    .venv/bin/python -B -m "$m.audit" --archive "$OBSERVATIONS"
