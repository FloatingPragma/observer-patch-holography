# Two contrasts decide the boundary response on the ten-word rim

On [the five-owner test](../README.md), let all three outside owners
report their charges, retaining their order. For contact 0–256 they
are 512, 768 and 1024. The other four settings follow by rotation on
separate preparations. The changes of conditional information still
balance the changes of the interior entropy to first order. This holds
even though the expanded record has **14** possible joint answers
instead of five.

This is a structural calculation from [the simulated exchange list](../../readings.json)
and [the five reference frequencies](../readings.json), using the same
uniform ten-word preparation, Level 4 of 20261203-electric-seams-v1,
seed 2026120113, manifest SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.
The expanded frequencies below are predictions. No new detector bank
was sampled. The charge readings commute with the swap, as they concern
only its spectators.

## Which differences can matter?

Suppose at fixed proper volume the area differential is the differential
of a sum of mean costs, one per setting. The cost depends only on the
swap parity and the three outside charges. The same table applies under
rotations and reflections. Multiply it by the independently calibrated
entropy per area η. These are physical hypotheses.

There are eight outside triples. Two accompany a quiet swap (always
even), four accompany a swap leaving the ten-word space (half of
each parity) and two accompany a swap joining two words. The first
two types contribute only diagonal terms. The last type has diagonal
probabilities one half each and opposite interference terms in the
two parities. Rotation and reflection act transitively on the ten
words, so the summed diagonal cost is common to all ten. Its change
vanishes for normalized preparations. No other matrix entry can affect
the comparison.

Write $c_1,c_4$ for converted even cost minus odd cost for triples
$(1,-3,1)$ and $(1,0,1)$ respectively, in charge thirds. The first
pair moves the vacancy, the second moves the lower. With $x,y$ the
changes of the [two signed transfers](../README.md#measure-the-energy-from-motion),
the first-order balance residual is

$$
\delta S+\eta\delta A =
\frac{(c_1-\log(3/2))x+(c_4-\log(3/2))y}{2}.
$$

Thus **only two contrasts require calibration in this class.**
Each must equal $\log(3/2)$. Both directions occur independently by
varying the real coherence of one pair at a time near the uniform
reference. Their measured transfer factors are nonzero. An equal
mixture alone misses opposite errors of any size. Errors bounded by
$e_1,e_4$ leave a residual at most $(e_1|x|+e_4|y|)/2$.
[Lean](Contrast.lean) checks the scalar sufficiency, necessity and
blind mixture after this reduction. The diagonal and pair reduction
is the finite operator argument above.

## Which observer choices preserve the information balance?

For an independent information comparison use the negative log
conditional probability of each outside report given parity at the
reference. Quiet triples have joint mass 1/10, exit triples 1/20 per
parity, and resonant triples 1/10 per parity. Each resonant triple
therefore costs $\log 6$ given even and $\log 4$ given odd. These
reference costs give exactly the required two differences. Their
expectation is a cross entropy. Its excess over conditional entropy
is a mean conditional relative entropy, zero to first order. At finite
changes the conditional entropy can only be smaller than that reference
cost. In particular a positive finite energy increment reduces the
conditional entropy by at least $\log(3/2)\Delta E$ on this domain.

[Enumeration](partition.py) tests every deterministic grouping of the
eight triples used identically around the ring, chosen independently
of parity. A resonant group has equal even and odd joint masses exactly
when it contains no quiet report. This is precisely the two-contrast
condition. The remaining diagonal test equates the products of reference
joint masses on the two oriented word orbits, counting a quiet word twice
as even and other words once per parity. Taking logs recovers equality
of the summed diagonal surprises. Using conditional masses gives the
same comparison since each orbit has one quiet and four nonquiet words.
Of 4,140 groupings, 296 pass both tests. Of the 164 groupings preserved
by reflection up to permutation of labels, 114 pass. For these symmetric
instruments the diagonal equality is automatic. Erasing all outside
reports fails. The full report and the five-letter comparison both pass.

An independent check on the original five letters uses the two optical
returns to predict a finite loss. On the preparation with unchanged
weak light, the reconstructed work is 52.008355 against 52. Allowing
the [return meter’s error bound](../LIGHT.md#read-two-echoes) of
$5\times10^{-6}$ exchange units gives a loss
of at least 0.003385 nats. Recomputing conditional entropy from the
five settings gives 0.003428 nats lost. A sharp word has the reference
energy and loses more than 4.68 nats. The inequality cannot be reversed
to infer the energy from a finite loss alone. The comparison uses
simulated means with no single-shot noise allowance.

The information test leaves the physical interpretation open. A fixed
installed area has both contrasts zero. To distinguish it, independently
derive or calibrate the two area costs on ordinary regions with the same
record rule, before testing the weighed variation. Conditioning on the
parity must preserve the assumed area reader. An area depending on further
history or a direction-dependent exposure needs a separate reduction.
This result supplies neither the normalized stress nor the exterior law.

From this directory run `python3 -B partition.py` and
`python3 -B -m pytest -q test_partition.py`. From the RER root check Lean
with

~~~sh
f="$PWD/model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/partition/Contrast.lean"
(cd Lean && lake env lean -DwarningAsError=true "$f")
~~~
