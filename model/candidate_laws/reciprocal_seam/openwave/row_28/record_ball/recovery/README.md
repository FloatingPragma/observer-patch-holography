# Can observer 0 recover a balanced report?

[Two complementary visits](../../horizon_response/normalization/pulse/pair/README.md) restore the joint signs when the field stays parked between them. A fresh field gives the same return rate and a different correlation.

[Two turns](../../horizon_response/normalization/pulse/turn/TWICE.md) would fix central clock ratios on the physical optical correspondence. [Two timed relays](../../horizon_response/normalization/pulse/turn/README.md#the-clock-test-and-the-missing-scale) give equal counts where that interpretation requires a ratio near 81. The full relay cannot supply the light time.

[One four-flag list](../../horizon_response/normalization/pulse/README.md) suffices for the return identities. The [pulse phase](vacuum/ray/transfer/ground/step/README.md) can set the step in the next batch.

[Two independent field ages](vacuum/ray/recurrence/README.md) and [one interior hand mark](../../horizon_response/normalization/INCIDENCE.md) test separate premises of the physical interpretation.

[The electric pulse](vacuum/ray/transfer/README.md) can trigger a one-colour loss in a fixed terminal instrument. Mixing partners changes the loss at equal arrival rate.

One [propagating signal](vacuum/ray/README.md) gives rank-one losses on a source charge. The [journal](vacuum/origins/README.md) tests whether new receipts give equal central intervals.

[Four detector comparisons](vacuum/detector/README.md) force the interval for a fixed reader on two flagged copies. [Four clock ratios](vacuum/README.md) suffice under a different set of hypotheses. Both require the link to physical light and an independently measured duration.

A [third colour](reference/README.md) recovers the missing weight on a larger comparison algebra. [One running hand](clock/README.md) fails the simultaneous phase test. The [twelve-port preparation](ports/README.md) gives a single angular cover, compatible with [two different address drawings](screen/README.md).

**There is a sharp boundary for recovering three balanced signs. A message can still arrive.** On the Level 202 colour comparison, the partner can restore balance on at most 1/4 of the original attempts after one specified result. The other result, on 3/8 of attempts, permits no positive balanced return. A later switch that affects only those 3/8 changes observer 0's first electric mean by 1/6.

The comparisons give both the expanding and static forms of a dimensionless de Sitter geometry. On two independent preparations the angular area inferred from colour signs grows from 1/36 to 1/9. A control with exactly the same loss of trials stays at 1/36. The geometry describes how **one specified record can continue**. Its area scale in square metres and its identification with the effective geometry of physical signals are open.

[Question](DESIGN.md) · [Predictions and hashes](record.json) · [Exchange replay](read.py) · [Independent checks](test_recovery.py) · [Scalar proofs](Recovery.lean)

## What the observers can compare

Use [the enrolled path](../record.json) on both Level 202 surveys of release
`20261203-electric-seams-v1`. The receipt includes their manifest SHA-256 values,
the port digest and the digest of the separate catalogue pulse. The addresses,
balancing stocks and contacts come from that survey. The exchanges, sign
readings and late decision below are simulated follow-ups. The numbers are
model probabilities, with no sampling noise added.

Observer 0 at a (1597151118) and b (1597151106) start with colours 1 and 2
and exchange through π/2. Both colours carry one charge third. At b use a
fresh first-colour probe j (1597150785) for each comparison, read j in
the colour basis and record its result. On matched copies a reads one
of three calibrated signs X, Y, Z. Compare a's readings with a specified
sequence of j's results, called a word. Write u for the fraction with that
word and v for the three signed sums **per original trial**. On each axis
the two joint fractions are (u ± vᵢ)/2. Keep the other outcomes as well.
Balance means v = 0 and u > 0. The initial fractions are u = 1, v = 0.

The [exchange rule](../../../../electric.py) supplies the interaction.
Pure copies, fresh probes, continuous settings, selectable local frames,
sign detectors, disclosure, parking and the schedule are supplied.
A continuation extends the word by testing the partner, leaving a untouched.
Combining words, preparing a replacement and resetting a are different
operations. The theorem below concerns pure pair preparations after
each specified sequence of sharp probe readings.

## Which continuations exist?

The two by two table A = (u I + v·σ)/2 summarizes the three joint
counts. With g the unnormalized pair amplitudes, A = g g†. The first
table is I/2. One probe outcome sends g to g Kᵀ in the selected frame.
The two resulting tables sum to A by completeness. Thus a table B with
counts w,z is possible only if B and A−B are positive semidefinite, or

    w ≥ |z|,       u − w ≥ |v − z|.

Conversely take E = g⁺ B (g⁺)† with the inverse on the support. Domination
implies that B is supported on A, so g E g† = B and 0 ≤ E ≤ I.
Turn the partner so g is multiplied on the right by the eigenvector
matrix of E. In a colour-basis reading the first outcome has survival
factors 1 and cos²(h/2), directly from the partial exchange. Choose h
for the second eigenvalue, interchange colours and choose a second h
for the first eigenvalue. The phases drop out of the resulting table.
This realizes B in two visits, including the singular cases. With
a single occupied ray every nonzero continuation stays on it.

For `same_weight` and `stationary_half` the target is a fixed fraction
of a full-rank starting table. Both survival factors equal that fraction.
Every partner frame realizes the same end table, but the two rejected
words carry frame-dependent signs. At b use the original colour basis
on the first visit and interchange the colours for the second. This
supplied choice fixes the individual readings even when the eigenvalues
coincide. Reversing the initial colour order exchanges the two loss
reports while preserving their sum and the two-copy odd probability.

The [tests](test_recovery.py) check noncommuting targets, a forbidden
transverse change and both halves of finite paths.

Hence the smallest balanced starting weight able to reach the report is
u + |v|. The largest balanced return weight is u − |v|. These are
extrema over preparations and continuations. They need no distant clock.

| First exposure | Continuing u | Signed Z sum | Maximum balanced return | Other word weight | Return on other word |
|---|---:|---:|---:|---:|---:|
| 2π/3 | 5/8 | −3/8 | 1/4 | 3/8 | 0 |
| π/3 | 7/8 | −1/8 | 3/4 | 1/8 | 0 |

For the first line an opposite filter attains 1/4. The rejected
weights are 3/8 and 3/8. Splitting each filter into two π/2 visits
gives the same intermediate and final counts in four visits instead
of two. A balanced preparation of weight 3/8 can retain all 3/8.
The missing balance therefore depends on the signs. With finite errors
δu and Euclidean δv the return bound has uncertainty at most δu + δv.
A measured near-zero would give an upper bound. The zero here follows
from the exact rank-one branch of the exchange.

## A finite interval and two ways of reading it

Assign the central balanced report of weight p a reading −log p.
Independent fractions multiply. Continuity and additivity on products
force this reading up to a common positive factor once smaller fractions
are assigned later times. This is a choice of statistical clock.
The two limiting central readings give midpoint T and half-gap η,

    T = −log √(u² − |v|²),    η = atanh r,    x = v/u,    r = |x|.

For the first continuing word T = η = log 2. The
[independent hand](../README.md) gives N = √(1−r²) = 4/5.
At |v| = u > 0 the latest possible recovery weight vanishes and
the earliest recovery time diverges.

For two independent trials let P be the joint probability that both
take a rejected branch between A and B and their home colours have
odd exchange parity. The antisymmetric projector gives

    P = det(A−B) = ((u−w)² − |v−z|²)/4.

One can also infer this from the separate sign counts. The replay
contracts every pair of rejected outcomes before adding. A single
rank-one loss gives zero. The two losses on the full balanced return
give 9/64. Normalizing locally to the current trials gives the
timelike quadratic form 4P/u² for an infinitesimal step. Equivalently,
a Lorentzian quadratic form with the above null cone must be proportional
to du²−|dv|². Evaluating on (1,n) and (1,−n) kills the mixed part,
and constancy on all unit n fixes the spatial part. Taking the stationary
hand N per unit of −log u fixes the factor uniquely to 1/u² in the
interior. This last clock convention has to be tested for any physical use.

In positive-time signature the two expressions, with s = −log u, are

    dτ² = (du²−|dv|²)/u² = ds² − exp(2s)|dv|²
        = (1−r²)dT² − dr²/(1−r²) − r²dΩ².

Substitute du/u = −dT + r dr/(1−r²). [Lean](Recovery.lean) checks
the scalar change, and the [curvature calculation](../test_ball.py)
uses the opposite overall metric sign to give Ric = 3g in unit radius.
The accessible region has u + |v| ≤ 1. The limit r = 1 carries unit
angular metric, area 4π and null generators along fixed directions.

For a finite timelike separation the geodesic length is
2 asinh √(P/(uw)). To see this, embed the report as
((1−u²+|v|²)/(2u), v/u, (1+u²−|v|²)/(2u)).
With the first component negative in the inner product, the norm
squared is 1 and the product of the two points is 1+2P/(uw).
The unit hyperbola through them gives the formula. Their normalized
sum has coordinates m = 2√(uw+P)√(uw)/(u+w), y = (wv+uz)/(u+w).
Since w ≤ m ≤ √(uw) ≤ u and both half-products are at least one,
both halves are admissible. The tests synthesize both. A stationary
path instead integrates to N log(u/w). Even on the central ray the
square root of the local statistic for halving is 1/2 while the finite
duration is log 2.

## Does the angular reading expand?

Prepare X and Y words separately with u = 3/4, signed magnitude 1/8.
Their two weights are 7/16 and 5/16. With settings fixed before reading
the output, keep 4/7 of the larger and 2/5 of the smaller, removing
3/16 from each. As control keep half of each. For each pair of copies
measure XY and YX sign products in separate trials. Subtract the latter
mean from the former and divide by the fraction with both words.
This measures the signed angular area [for perpendicular arms](../area/README.md).

| Comparison | Both words | Signed difference per initial pair | Angular fraction |
|---|---:|---:|---:|
| Preparation | 9/16 | 1/64 | 1/36 |
| Equal amounts removed | 9/64 | 1/64 | 1/9 |
| Equal fractions removed | 9/64 | 1/256 | 1/36 |

Only the first continuation keeps v fixed. Its proper statistical
interval is log 2, and the radius doubles. At equal fractions x
stays fixed. The amount of information in the selected word alone
cannot distinguish these trajectories.

## A later choice reaches home

Keep a sharp probe report at j. Turn its two colours into e₊ for
the continuing word and e₋ for the other word in the
[electric converter](../delivery/README.md). After the report choose
whether to insert V between the two half exchanges on j and w
(1597150796). With V omitted both colours swap, writing −4 on that
contact. With V inserted only e₊ swaps. The operation is fixed across
both outcomes for each choice. The only changed contribution comes
from the word with no possible balanced return.

At a compare the k (1597151113) link to its blank. The difference
is zero before propagation. On the first free comparison a write gives
4/9. Counting all trials, the mean falls from 4/9 to 5/18 on the
2π/3 setting, a contrast of 1/6. At π/3 it falls to 7/18, a contrast
of 1/18. An absolute error below 1/12 on the first contrast separates
it from zero with a midpoint decision. Reassigning the colours selects
the complementary writes. Stopping propagation leaves the home meter
unchanged. The unconditional colour signs at a stay balanced throughout.

## What could set Λ?

A positive half-weight continuation on the last ray keeps r = 1
at two distinct s readings and is inward null in the expanding chart.
These are the dimensionless data of the
[two-radius implication](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L155-L170).
To apply it physically requires an identified ingoing light comparison
and a calibrated proper area on that same front. Electrical contact
persists at a zero return bound. This rules out equating the inability
to restore balance with loss of signalling between these devices.
It makes no claim about sending signals across a physical horizon.

The [record clock](../../../../CLOCKS.md) also needs a separate link.
For u > |v|, log A = log(u) I + log(A/u). The scalar cancels in
modular conjugation. On the balanced ray the whole local modular
action is trivial, and off it the gap is 2η. Thus thinning alone
cannot set elapsed modular time. See also the
[scale freedom of the thermal clock](../../../../../../../Lean/Thermodynamics/CollarTemperatureReading.lean#L365-L378).
At the [proposed physical normalization](../../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex)
a central halving would take about 7.17823 × 10⁶⁰ Planck ticks.
The booked visit count cannot establish that duration.

All positive choices of a common radius R give the same dimensionless
predictions here. They give different physical values Λ = 3/R².
The [area premise](../../simpler_route/CRITERION.md) requires the
observer's actual horizon to carry the calibrated Level 202 area.
The fraction test supplies neither that normalization nor a test of
the astronomical distance and clock interpretation.

From the repository root, run the following. Append `--mounted` and
the release observations path to the reader to verify both surveys.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.read
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery
cd Lean
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/Recovery.lean
~~~
