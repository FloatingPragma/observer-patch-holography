# Does a detector away from the encounter register a later change?

**Yes, in the pooled records.** An observer can predict later loop
readings better with the local current at neutralization than with
the least squared current giving exactly the same change of load at
every home. When both incoming loads had already travelled, the
difference was **56.92 natural log units** on rings containing neither
home. Home 14 can use its own subset of those meters for **12.66**.
Many individual encounters have little resolving power.

[Reader](read.py) · [Results and receipt digests](read.json) ·
[Checks](test_wake.py) · [Identity through repair](../carrier/README.md)

## 1 · Which encounters count?

This retrospective comparison uses four existing panels of 96
ordinary, fully settled [Relay](../../law.py) L0 spheres.
Each panel's reader checks its archive and all twenty receiver seals.
The [first](../../strings/random_receipts.json) and
[second](../../strings/validation_receipts.json) panels precede the
[clock](../../elapsed/ordinary_receipts.json) and
[phase](../../elapsed/circle_receipts.json) panels.
The analysis adds no simulations. Each home uses $\pi/(6\ln 3)$ per
active write. We preserve the ordering of its three appointments
within each write.

Follow the two initial tags that reach a contact as a vacancy and a
double. Every earlier transfer on either path swaps unequal loads.
The vacancy and double remain identifiable until both become singles
at the selected contact. An excursion requires an earlier active close
away from the starting home. A return also requires a later close
back at that home while still intact. The two tags can qualify on
different writes.

In each row take the first qualifying neutralization per sphere.
Resolve incomparable appointments by taking the lowest available
home in the [reciprocal schedule](../../../unison_reply/front.py).
That convention selects a comparison without assigning physical time
to a choice between concurrent events. All 384 starts enter each row.
The rows overlap and their scores cannot be added.

## 2a · What does home 14 read?

After delivery, home 14 has the agreed initial opening contrasts and
the ordered contacts. From these it can forecast the two complex
traces around each pentagon on write $j$, using signed transfers
only through $j-1$. We score the corresponding **measured** real and
imaginary parts, once per ring regardless of how many homes have a
copy. We use no hand outcomes, electric closes, generated latent
variables or detector noise in the prediction. Earlier measured
transfers can themselves depend on earlier signs and closes.

| Earliest encounter with | Selected | Still active later | Later writes | All 12 rings | 10 excluding the edge | 8 excluding both homes | Home 14 subset |
|---|---:|---:|---:|---:|---:|---:|---:|
| Any vacancy and double | 341 | 192 | 871 | 542.46 | 389.05 | 307.52 | 87.87 |
| At least one excursion | 261 | 90 | 433 | 156.29 | 95.72 | 61.77 | 10.35 |
| Both travelled | 244 | 72 | 355 | 146.92 | 85.46 | 56.92 | 12.66 |
| At least one return | 100 | 20 | 109 | 48.56 | 27.19 | 17.51 | 5.10 |
| Both returned | 22 | 5 | 24 | 3.43 | 1.78 | 1.14 | −0.18 |

The last four columns give nested log likelihood ratios. Positive
values favour the localized impulse. Home 14 uses only its own rings
that contain neither endpoint. When both travelled, 65 histories
have such readings, totalling 790 ring measurements of four
components each. Across all eight disjoint rings the four panel
scores are 0.97, 11.18, 13.85 and 30.92. Of the 72 continuing
histories, 31 favour the localized impulse, 28 the comparator and
13 stop after the first subsequent write when these rings cannot
distinguish them. Three histories (202612597, 202612461, 202612578)
contribute 35.99 units together. The aggregate can resolve effects
that remain ambiguous on an individual record.

### One returning vacancy

On [202612564](../../elapsed/circle_receipts.json) the vacancy from
18 closes at 17 then 18. The double from 0 closes at 9 twice.
They meet on contact 26 between 9 and 18 on write 3. Both detectors
record minus. The next eight writes give home 14 readings on rings
3 and 9 that share neither contact home. The local log advantage is
2.98. For example, ring 3 on write 11 gives these four components,
rounded to three decimals.

| Ring 3 | Triplet real | Triplet imaginary | Doublet real | Doublet imaginary |
|---|---:|---:|---:|---:|
| Measured | 2.226 | 0.226 | 0.891 | 0.332 |
| Localized prediction | 1.401 | −0.083 | 0.918 | −0.242 |
| Same divergence | 0.659 | −2.294 | 0.255 | −0.666 |

The per-component standard deviation is $\sqrt{3}$. This example
was selected after inspection. The two [intact clock
experiments](../intact/README.md) on 202612393 and 202612444 both
stop at the relevant read and supply no later active measurement of
that encounter.

### Why preserving every change of load is a useful control

Use the [calibrated loop derivative and drift](../../../unison_loom/reader.py)
from the measured opening contrast. The two readers retain every
observed transfer except for how one encounter enters subsequent
link memory. Write $f$ for the signed unit vector on the encounter
edge, $D$ for incidence with positive sign at the lower home and
$P$ for the orthogonal projection onto the vertex gradients
$\operatorname{im}D^\top$. The comparator uses $Pf$. It has the
same divergence $DPf=Df$, and every other current with this
divergence differs from $Pf$ by an orthogonal circulation.
Thus $Pf$ uniquely minimizes the sum of squared edge currents.

**The loop predictions with $Pf$ are exactly those with this one
impulse omitted.** Write $Pf=D^\top u$. The impulse enters with
the central generator $Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$.
At the first drift the difference relative to omission is a factor
$\exp((u_a-u_b)Y/3)$ on each oriented link. These factors commute
with both blocks and cancel around every closed ring, including
each cyclic product in the force. Therefore the difference in
electric increments remains a gradient. Induction gives the same
ring predictions on every later write with the same recorded
driving currents. The [test](test_wake.py) recomputes the projection
and verifies both forms on all 553 distinct selected events.

In contrast, the localized impulse changes the phases of the two
incident loops on the next write. It preserves their magnitudes
on that write. Subsequent force updates can spread the difference.
The tests check this first-step restriction on every available
comparison. As a separate control discard the phases of each complex
trace. Integrating isotropic Gaussian noise over the angle gives
log density $\log I_0(rs/3)-s^2/6$ up to terms common to both
readers, with measured radius $r$ and predicted radius $s$.
When both travelled, magnitudes alone give 18.85 over all rings,
3.37 on eight disjoint rings and 0.20 on the home 14 subset.

### What the score assumes

For measured vector $y$, localized mean $x$ and alternative mean $a$,
the score adds $(\|y-a\|^2-\|y-x\|^2)/6$ under the declared
independent variance-three meter errors. With the means fixed the
expected contribution under the localized prediction is
$\|x-a\|^2/6$ and its variance is twice that. For the eight disjoint
rings when both travelled, the expected sum is 57.48, giving a
conditional standard deviation of 10.72. Loop meter errors affect
neither [priority](../../../unison_reply/law.py) nor active consent.
The two readers condition on identical recorded currents and
availability. Changing the electric record in an actual new law
could also change subsequent appointments and the stopping point.
This comparison scores conditional predictions on Relay alone.
It gives no frequency of successful detection on new spheres.

## 2b · What follows for a shared geometry?

The twenty receivers can compare a localized encounter and a later
change in the distribution of independent detector readings. The
transverse current matters beyond the change in local loads. A
discrete memory of that current accounts for the evidence. The
trace comparison does not establish free survival after the meeting,
a conserved particle energy, a travel distance, a light speed or
coupling to gravity. Temporal ordering still needs an independently
calibrated physical interpretation.

From the repository root, reproduce the analysis and tests with

~~~sh
python -m model.candidate_laws.unison_relay.latency.wake.read
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/latency/wake
~~~
