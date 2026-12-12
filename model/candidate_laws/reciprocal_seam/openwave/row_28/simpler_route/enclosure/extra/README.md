# Can the birth signs supply the missing information?

**Even a selectable sign for every birth falls short in the two-read
comparison.** On a second read of the same trial, the observer gets fresh
clicks but the same exposure counts. A pair of stocks can also report
less about that trial when the route takes one stock away from its birth
partner. The two facts together sharpen the [previous test](../README.md).
The rates below are upper bounds in nats per owner at 99% success per
message, under the preparation and detector specified below.

| Matched reads | Signs already formed | One freely chosen bit per birth | Chosen bits with independent nominees |
|---:|---:|---:|---:|
| 2 | 0.373288 | 0.406969 | 0.338050 |
| 4 | 0.402236 | 0.435917 | 0.359898 |

The nominal 0.40774206035 would require over **0.034454** additional
nats per owner for two reads after formation or over **0.005506** for
four. Even the gift of every sign leaves a gap above **0.000773** for
two. Four reads with freely chosen signs and unrestricted nominations
are inconclusive. The signs in the registered comparison actually precede
trial selection.

These are exclusions of a proposed **full horizon encoding**.
The [public carrier theorem](../../../../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex#L172-L204)
bounds distinguishable words from above. To use this instrument in
the [area argument](../README.md#what-the-two-comparisons-must-establish),
one would also have to prove it carries *at least* the horizon information
for the same observer and cut. No bound here identifies that cut, measures
its area, or selects Λ. A larger alphabet of preparations, a second trial
command, and a sequence of new writes are separate experiments.

[Design](DESIGN.md) · [Receipt](record.json) · [Integer audit](read.py) ·
[Finite inequalities](Paired.lean) · [Checks](test_read.py)

## What the observers compare

Use the [counted protocol](../../../counted_pool/README.md#which-observers-and-messages).
Freeze loads, offers, priority, partner and receiver identities, held
charges, routes, grants and charts before the message. Give the pooled
reader the preparation, all strict signs and all registered outputs,
including both counts and both material arms. Each granted sender can
select any of 157 trials. Repeat that one trial on two or four matched
fresh cohorts. The reader chooses one common analyzer for both arms
on each read, even using all counts and earlier clicks. The choices
cannot carry another sender message. Fresh conditional innovations
follow the checked table probabilities. A fixed simulator seed alone
establishes neither that calibration nor load independence.

[The detector](../../../../../coupled/coupled_run.cpp#L199-L274) returns
four possible pairs of counts. These determine the hand distributions
at a known chart. Collar clicks, setting labels and the first fair sign
on each formed arm convey no further trial information given the
corresponding settings and counts. The remaining outputs are the two
held clicks or the two agreement bits of a formed pair. When a stock
uses its formation seam, the charge shifts add and the detector
retains correlations on three settings. A different route records
another charge shift. Only one setting then retains a correlation.
The receiver can check which case applies with the same partner and
route records that identify the stocks.

The Level 1 sender 25 compares with partner 66 and uses receiver 27.
At Level 2, sender 100 uses its partner 103 as receiver. The first
four complete spheres have respectively 0, 3, 8, 23 granted sends on
the formation seam and 1, 3, 8, 27 on a different route. These are
archived checks of the distinction. The repeated trials and the gifted
signs are hypothetical controls.

## How many transmissions can use the formation seam?

Use N = 20 × 4²⁰². On the simple three-neighbour graph draw independent
loads with probabilities (1,5,1)/7 except on at most 91,149,111
predetermined sites with arbitrary fixed loads. Allow all offers and
priorities, including choices made after the loads. Write k for strict
births, g for grants, f for formed grants and i for those on the formation
seam. The sibling reservation and lower-end rule give g ≤ N/4 and f ≤ k.

Let U count sites having an opposite extreme neighbour. For each site
x count the neighbours whose *only* opposite is x, giving tₓ. At least
max(0,tₓ−1) of them must go unused. None can be claimed twice. With
J the sum of these deficits, 2k ≤ U−J. Each formation-seam grant
also consumes a distinct central sibling counted in U.

For fully fresh loads, E[U]/N = p = (2/7)(1−(6/7)³) and the count of
such central siblings has mean Np/4. At a site the deficit equals
the number of pairs among its tₓ neighbours minus the number of
triples. Each designated pair requires the two opposite neighbours
and at most four further exclusions. A triple requires at least the
three opposite neighbours. Therefore

    E[J]/N ≥ j = 3(2/7³)(6/7)⁴ − 2/7⁴.

A changed load affects at most four U indicators and ten deficits
within distance two, each deficit changing by at most two. Thus
(U−J)/2 changes by at most twelve. The count of eligible central
siblings changes by at most four. For independent nominees use also
the [held and formed nominee counts](../../../counted_pool/README.md#counting-the-messages)
with changes at most one and four. Couple to fully fresh loads. The
fixed sites cost less than εN/2 at ε = 10⁻⁶. Each upper tail costs
at most exp(−2(εN/2)²/(144N)) by bounded differences. Together, except
with probability below exp(−400) over preparations,

    k/N ≤ K = (p−j)/2 + ε,      i/N ≤ I = p/4 + ε,
    (g−f)/N ≤ 5/28 + ε,         f/N ≤ I     [independent nominees only].

## Charging the second read only for what it adds

For one chart, stock type and count label, write Pₐ(y) for the
four-outcome distribution on a fixed trial at setting a. The first
reference qₐ and second reference qₐᵧᵦ are common to all trials in
that class. The second may depend on first setting a, outcome y and
new setting b. With δ = 1/64, the reader bounds

    u ≥ max over trials and a of
        Σᵧ Pₐ(y)(Pₐ(y)/qₐ(y))^δ
            max over b of Σ_z Pᵦ(z)(Pᵦ(z)/qₐᵧᵦ(z))^δ.

The inner maximum pays for any later analyzer choice. Even if the
reader interleaves grants, keep the product of remaining bounds.
At a first read replace its u by the inner maximum for y, then
remove that maximum on the second read. Each replacement can only
decrease the sum of likelihood-weighted masses over histories.
[Paired.lean](Paired.lean) checks both this one-step inequality and
the two-step comparison. A reader may ignore an extra output and
simulate a trial-independent analyzer locally. The audit checks
which settings are trial-independent.

For r reads, group them into r/2 pairs. Give the exact count label c
reference weight u_c^(32r)/B with B = Σ_c u_c^(32r). The singleton
class has u₀ = 1. Including the label thus costs at most B^δ in the
moment. The certificate maximizes B over the 120 charts separately
for each type.

| Reads | Held H | Formation seam F | Different route R |
|---:|---:|---:|---:|
| 2 | 4.246 | 5.727 | 5.059 |
| 4 | 4.516 | 8.628 | 6.542 |

The [code](read.py) proposes references by increasing the weight
of trials and next settings with high moments. The other held charts
after charts 0 and 1 need only a separate class mean on each read.
The proof needs no convergence. At D = 2³⁵ use reference numerators
v = 1 + floor((D−8)q) and verify their sum is at most D. Use upper
numerators w = 2 + floor(DP) for computed probabilities. One spare
quantum exceeds the binary64 errors of a half-sum, complements and
a product on [0,1]. From z = ceil(Dw/v), replace z six times by
1 + floor(√(Dz)). Then z⁶⁴v ≥ D⁶⁴w. Each term costs at most wz/D².
The audit uses integer products, sums and maxima followed by rational
powers and the [positive series bounds](../../../counted_pool/counted.py)
for logarithms.

For b = 0, share the already formed signs freely using their actual
reference probabilities. For b = 1, choose a uniform reference on
all 2ᵏ possible sign words even if the sender can choose them.
The joint moment is at most C^δ with

    C = 2^(bk) H^(g−f) R^(f−i) F^i.

At success s ≥ 0.99 discard the likelihood tail where the ratio
exceeds (2C^δ/s)⁶⁴. Each message retains success at least s/2.
The [finite decoding inequality](Paired.lean) gives M(s/2)⁶⁵ ≤ C
for M messages. Since F ≥ R ≥ H, this yields

    log M/N ≤ log(H)/4 + K log(2ᵇ R/H) + I log(F/R) + 65 log(200/99)/N.

Classifying every formed grant as a formation-seam route would lose
the two-read exclusion for selectable signs. The tests also exercise
an adaptive detector distinguishing four trials where any fixed pair
of settings distinguishes only three, enumerate all 6,561 load words
on a cube, and allow a new trial on the second read. A new trial gives
sixteen count pairs instead of four.

## Replay

Release `20261203-electric-seams-v1`, Level 202 radius-7,904 manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The reader repeats the previous kernel and archive checks. Run from
the research repository root.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/simpler_route/enclosure/extra
m=model.candidate_laws.reciprocal_seam.openwave.row_28.simpler_route.enclosure.extra
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Paired.lean")
~~~
