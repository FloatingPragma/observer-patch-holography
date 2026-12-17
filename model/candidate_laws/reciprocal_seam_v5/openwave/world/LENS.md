# A boundary prediction at observer 0

**2a → 2b · What closes.** Two groups of observers can select the same
ten homes by comparing signal returns. Three reports at the edge of
their overlap determine whether observer 0 receives two singles at its
third appointment. They also give an exact stationary sum of local
entropy and a boundary count. A separate charge measurement on one
crossing predicts a later charge change inside.

[Return and boundary test](lens.py) · [Results](lens.json) ·
[Tests](test_lens.py) · [Full archive check](lens_archive.md) ·
[Finite proof](LocalExchange.lean) · [Disjoint detector](rim.md)

## Which observers agree on the region?

Use the Level 202 run `20261216-v5-r13952-02`, seed 2026120202, shot
zero, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Add 1597150000 to the short names. The [seven receiver views](README.md)
agree on the registration. On separate fresh, isolated routes a sender
asks when a mirror's choice first affects its own return probability.
The [survey](../echo/README.md) takes the minimum number of local visits
after the first send over all available paths for each pair. The 678
path comparisons resolve 105 reciprocal distances in contacts.

Take the intersection of the homes within three contacts of observer 0
(1118) and those within three of 1115. These are **790, 796, 1106, 1112,
1113, 1114, 1115, 1117, 1118 and 1119**. Either 1112 or 1114 at radius
four gives the same intersection with observer 0's region. Following
every enrolled gateway through the required depth in the [original
run](lens_archive.md) independently checks membership. The latter
three balls contain 16, 23 and 26 homes before intersection.

Use the boundary **relative to observer 0's 15 homes**. The full
ten-home boundary also meets three outside homes. Keep those
separate. The distance is a signal comparison on this registration.
There is no common time coordinate in the experiment.

## What does the boundary predict?

Use the [fresh primary preparation](ELIGIBILITY.md), with each home
counting its own offers. Keep attempts on which 790 enters contact 11
with one single, equivalently $E_4=3$. This selects 4,096 of 16,384
weight units. Contact indices identify joint appointments. Some
reports arrive later, so the inference is retrospective.

Count one for each **incoming single at either end** on each crossing.
Withhold the loads and transfer at contact 10.

| Crossing in the panel | Observers | Contribution to $B$ |
|---|---|---:|
| 5 | 785 and 1106 | 1 |
| 6 | 785 and 796 | $x$ |
| 9 | 1106 and 1107 | $1+y$ |

Here $x$ and $y$ indicate a single at the first named end. The single
present at 5 goes either to 785, where it enters 6, or to 1106.
In the latter case, contact 8 assigns it to 1106 or 1118.
Their next offers are 9 and 10. Home 1119 enters 10 with a single.
Consequently $x+y+I_{10}=1$, where $I_{10}$ means two singles at 10.

$$
\boxed{B+I_{10}=3}
$$

All 448 guarded public histories satisfy the relation. It survives
arbitrary reweighting within this support. The [complete primary
predecessors](lens_archive.md) give the same result. The archived
shot itself gives $B=3$, $I_{10}=0$. Other shots below are calculated
on fresh copies.

**Selection control.** We looked for this relation retrospectively.
Of 1,497 nonempty connected sets of panel homes, 55 are distinct
connected cuts by a panel return distance or a receiver's first-report
count. For each of 7, 9, 10 and 11 require both endpoints inside.
Count entering singles on the inside ends, outside ends or both ends.
Demand a constant count within each class, strictly lower when both
entrants at the target are single. Only the comparison above passes
among those 55 sets. Other connected sets also work, including the
[two seven-home examples](APERTURE.md).

**Why the lengths on the display cannot supply this area.** Hold every
signed reading fixed at zero except $E_4=3$, $E_{11}=E_{15}=-3$.
Three supported histories have equal mass. The single occurs at 6, 9 or
10. Move weight from the first to the second. The entire report at 10
stays fixed. A weighted crossing count can then balance its entropy
only if 6 and 9 carry the same weight. The squared Euclidean lengths of
5, 6 and 9 in the four projections are (12,8,0) or (17,13,1) for
[all seven receivers](test_lens.py). Neither gives equal weights
under any positive change of unit. This rules out weighting these
incoming reports by displayed length. The unweighted count passes.

## Entropy and the separate detector

Observer 0 distinguishes three reports at 10, with masses
1,536, 1,536 and 1,024. They are respectively incoming (2,1) with
zero transfer, (2,1) with +4 and (1,1) with zero transfer. Use the
entropy $H$ of **that** register, including all three outcomes.
For any supported reweighting with frequencies $p$, write
$q=(3/8,3/8,1/4)$. The [Lean identities](LocalExchange.lean) give

$$
H(p)+\ln(3/2)\left(\langle B\rangle-2\right)
=\ln 4-D(p\Vert q)\le\ln 4 .
$$

At $q$ the bound is saturated. The two first variations cancel in
every normalized direction. Take 7 or 11 individually as the partner
of 10. It has two possible replies when 10 is ready and three otherwise,
by the [four-contact distribution](../action/completion.md). This gives
the same logarithm as the [7 and 11 comparison](LOCAL_EXCHANGE.md).

A second test uses **charge**. On a sharp copy stopped at 10 the two
singles are 5 and 1 with link zero in the prepared colour convention.
Using the archived positive colour 2 instead gives the same charge
transfer on this branch. Reprepare this pair and give it one
isolated continuing visit. Count a +4 hit. Include every guarded start
and assign zero to blocked trials. The [independent calibration](../action/hidden_price.md)
at observer 0 gives the active probability 0.4990462653 within
$10^{-6}$ for all five relevant trials with $10^{-9}$ input error on
the stated phase branch. Thus the immediate rate per start is
$0.4990462653(3-\langle B\rangle)$.

| Detector stop | Active weight out of 4,096 | Predicted hit rate |
|---|---:|---:|
| Copy the sharp result immediately at 10 | 1,024 | .1247615663 |
| Complete the primary pass before copying | 512 | .0623807832 |

The later encounter of 1119 at 12 blocks half the ready trials at the
reference. The same one-half correction requires preserving the
conditional preparations. [Three signed rates](rim.md) measured only
on crossing 9 predict the second rate independently on the 16-offer
panel. A changed initial label preserves the count law but destroys
the signed calibration.
These controls distinguish access to a contact from the interaction
the detector actually sees.

**Wider sphere.** Restore every predecessor of the two terminal
measurements. The starting value for 1104 in the isolated panel is
its first catalogued load on that panel. Earlier outside meetings can
change it on fresh trials. The [full comparison](test_rim_archive.py)
gives a +3 hit fraction of .1171167366 at 9 in place of .0624622595.
All three boundary rates acquire the same factor 15/8. Their ratios
still recover the two interaction coefficients. Correct the absolute
rate for that factor to predict the same .0623807832 at contact 10.
This calculation keeps the terminal detectors isolated and includes
all earlier primary contacts relevant to either reading.

The [separate interior test](interior.md) asks whether boundary
reports also predict a strict birth. Even at fixed birth frequency,
an additional record of the newborn pair can alter the subsequent
charge reading.

## What would discharge the gravity premise?

The balance above holds at fixed **membership**. The
[stationarity theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
asks for the physical area at fixed proper volume. The experiment
supplies an exact target for that comparison. On the same perturbations
and reference, independently identify the chosen entropy with the
material register on a proper region. Measure or derive its fixed-volume
area response $dA$ with the ordinary calibration $\eta$ fixed beforehand.
Then stationarity here is equivalent to

$$
\eta\,dA=\ln(3/2)\,d\langle B\rangle.
$$

A transfer of one percentage point toward two singles requires
$\eta\,\Delta A\simeq-0.004055$ nats at first order. The contact
membership and the opening coordinates themselves do not change.
Assigning a fixed area to each of the three crossings gives zero,
which misses this prediction. Any interpretation using the number
of entering singles must independently explain why the proper area
tracks that particular reading. A shift on an unobserved boundary
or a different choice of joint register can change the inference.

For OW-26 one must still identify the same action stress, fix the
ordinary coupling, and carry this through the [geometric and exterior
flux hypotheses](METRIC.md) to the unfitted inverse-square prediction.
The [spacetime derivation](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
specifies the proper-region comparison. The finite identity here needs
no assumed de Sitter metric. No excess galactic profile, light delay
or cosmological scale follows from it.

Two related arguments explain the geometric test. [Jacobson](https://arxiv.org/abs/1505.04753)
uses vacuum entanglement in small geodesic balls of fixed volume.
[Faulkner and colleagues](https://arxiv.org/abs/1312.7856) use the
first law for every ball of a holographic CFT around the vacuum, with
a gravitational entropy prescription in the dual theory. Our experiment
fixes an overlap by signal records and counts three classical outcomes.
Applying either result would require deriving the corresponding
entanglement and geometric identifications for the observers' field.

From the repository root with the project dependencies run

~~~sh
d=model/candidate_laws/reciprocal_seam_v5/openwave/world
p=model.candidate_laws.reciprocal_seam_v5.openwave.world
python -B -m "$p.local_exchange"
python -B -m "$p.lens"
python -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/LocalExchange.lean")
~~~
