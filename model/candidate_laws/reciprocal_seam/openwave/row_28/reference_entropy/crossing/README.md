# A held reference across one booked gateway

[How much colour can other stocks cancel?](fusion/README.md) The measured correlation with the outside reference bounds the log dimension of the total inside sector even when the receiver has a conjugate triplet.

**A colour triplet remains entangled across the gateway even if the
observers disregard the electric link.** In 586,603 Level 202 bookings
the transferred stock and the reference left behind have a conditional
overlap above **0.8294** with a maximally entangled three-level pair.
The inferred entropy within the electric sectors exceeds **0.4477
nats per selected booking**, after removing the uncertainty of the charge
label. These are simultaneous one-sided consequences of a 99% counting
bound on the calibrated detector model. They apply to the stock and
reference at the outbound crossing. The corresponding area of an
undisturbed observer screen is still unknown.

[Panel](panel.json) · [Archive reader](acquire.py) · [Bounds](record.json) ·
[Calculation](measure.py) · [Controls](test_crossing.py) ·
[Before transfer](../README.md) · [Receiver controls and shared readings](ports/README.md)

## Two readings of the same bookings

Cut around the receiving owner. Its settled load is vacant or double,
so it supplies a single known basis vector and no second five-level
reference. The source is an original held single. Both owners belong
to the certified radius-7904 core. Examine the instant after the first
[full swap](../../../../electric.py) and before the receiver turns the stock.
The source reference stays home. No other exchange touches either party
in this comparison.

Start from all 2,412,415 signed original-single bookings. Select by
the receiving load and core flag, independently of both outcomes.
On the fresh idle preparation the receiver measures its link change
during the exchange and after undo. In units of e/3 their difference
is q − b, where b is its settled charge and q the incoming one.
The source records the opposite signs and recovers the same q.

| Receiver | Bookings | q = 1 | q = 0 | q = −3 |
|---|---:|---:|---:|---:|
| Vacancy, b = 0 | 292,611 | 175,776 | 58,252 | 58,583 |
| Double, b = −3 | 293,992 | 175,882 | 58,943 | 59,167 |

For example, 1597151065 sends to 1597151067. The latter reads −3
and then zero. On 1597150956 to 1597150959 the latter reads +4 and
then zero, detecting a colour stock. These are actual archived
comparisons on the named simulated law. The program checks both endpoints
of every pair and the settled charges independently of the inversion.

The other preparation uses the [corrected signed return](../../../../coupled/ELECTRIC_READERS.md).
The reference and the returned stock are compared jointly. The link
is unread. No single trial has both the idle sharp reading and this
pointer outcome. The signed contrast below specifically tests the
coherence **within** one electric sector that survives separation.

## What is distributed

Write S for the stock now at the receiver, R for the held register and L
for the oriented link on the receiver's side, relative to its initial
sharp value. At the calibrated pure opening, omitting the known
one-dimensional replacement stock at the source, the swap gives

    |Ψ⟩ = (1/√5) Σᵢ |i⟩_S |i⟩_R |qᵢ − b⟩_L,    q = (1,1,1,0,−3).

The two reported link signs label the same record. Tracing out L removes
coherences between distinct charges. With p = (3/5,1/5,1/5), the
SR pair has entropy H(p), purified exactly by L. The full SRL entropy
is zero and S alone has entropy log 5. At fixed electric label the SR
pair is pure, maximally entangled in dimension 3, 1 or 1 respectively.
The entropy left in S after subtracting H(p) is (3/5) log 3. In
particular combining both weak levels into one dimension-two factor
would ignore a resolved link record.

To test this interpretation allow any opening density on the two
five-level registers. Assume a calibrated swap and link, without an
extra coherent flux reference, and the registered receiver and pointer
operations on the same ensemble. For charge projectors Π_q on S the
reduced SR density after swapping is

    ρ = Σ_q (Π_q ⊗ 1) ρ_open (Π_q ⊗ 1).

The law's [electric](../../../../coupled/electric_run.cpp) and
[terminal](../../../../coupled/coupled_run.cpp#L246-L254) kernels draw
from calibrated tables. The inference tests what those instruments
distinguish. It does not discover the initial purification dynamically.

## A joint contrast confined to one sector

Use the [opening calculation](../README.md#a-single-contrast) with
one change. Set a = −1/√3 in the blade B = (P + a1₃) ⊕ 0, where P
is the corrected colour projector at each port. This makes
1 + 3a + √3(1+a) vanish, eliminating all colour–weak cross terms.
For the mean positive-minus-negative contrast D over the twelve ports,
write u = vec(P) and Φ = vec(1₃ ⊕ 0)/√3. The signed effect is

    M = (|Φ⟩⟨Φ| − mean |u⟩⟨u|)/5.
    D = tr(M ρ_open) = tr(M ρ) ≤ (2/15) z,    z = ⟨Φ|ρ|Φ⟩.

Indeed M has support only on both colour registers, so pinching S
by charge leaves it unchanged. The same is true if R's colour label
is also superselected. The inequality follows from mean u = Φ/√3
and positivity of the covariance. The tests independently rebuild the
effect from the native matrices and both link writes. A full dephasing
of colour keeps every sharp outcome but gives z ≤ p_c/3, where
p_c = Pr(q = 1). It predicts D ≤ 2p_c/45, below 0.027 here. The
calibrated pure opening predicts D = 0.08.

Condition on the enrollments. Within each of the four chart × receiver
load groups assume a common ensemble independent of trial and blade,
matched across the preparations. Weight each group's contrast by its
share of bookings. Use independent Bernoulli draws within each arm.
The statistical interpretation is conditional on this sampling model
for the simulated draws. For signed coefficients w on the measured
fractions with n trials, V = Σ w²/n. The observed D is 0.08298367
and V < 0.000082346. Subtract √(V log(700)/2) and 10⁻¹² for the
53-bit probability grid. Bound each of the three sharp frequencies
both ways by √(log(700)/(2 × 586603)). Hoeffding's inequality for
these seven tails gives joint error at most 1% for this retrospective
comparison. Systematic detector errors are outside that allowance.

This gives 0.597119 < p_c < 0.601846 and z > 0.499203.
Conditional on colour at S the overlap is z/p_c > 0.8294.
Conditioning also on colour at R can only increase this bound.
Even mixtures of Schmidt rank at most two have overlap at most 2/3,
by Cauchy–Schwarz on their singular values.

## Entropy from that overlap

For a normalized colour stock of eigenvalues λᵢ and overlap f of
its joint pair with Φ, positivity in the stock eigenbasis and the
conjugate reference basis gives 3f ≤ (Σ √λᵢ)². The following sharp
three-level inequality gives a linear bound, allowing mixtures of
openings and retention of classical flags.

    log 3 − S(λ) ≤ 3 log 2 [1 − (Σ √λᵢ)²/3] ≤ 3 log 2 (1−f).

To prove the first inequality, maximize the left minus the middle
over the simplex. A zero component cannot maximize it since introducing
mass ε from a positive component gains order √ε against order ε|log ε|.
At an interior maximum y = √λᵢ satisfies 2 log y + c/y = constant
for c = (log 2) Σ √λᵢ. This function decreases then increases, so
there are at most two distinct values. Up to permutation the triple
is proportional to (t²,1,1). It remains to show

    g(t) = 2 log(2) (t−1)² − 2t² log t + (t²+2) log((t²+2)/3) ≥ 0.

Both g and g′ vanish at 1 and 2. Since g‴ = 8(t²−2)/(t(t²+2)²),
g″ has at most two roots. Rolle's theorem puts both between 1 and 2.
The two stationary zeros are minima, with just one intervening
maximum. This proves the bound including both equality cases.

Multiplying by p_c gives the within-sector lower limit
p_c log 3 − 3 log 2 (p_c−z) > **0.4477 nats**. Its p_c coefficient
is negative, so the upper probability bound enters. The same argument
on every pure decomposition of the projection to both colour registers
bounds the probability-weighted entanglement of formation there by
the same amount from below. Its projection probability is at most p_c.
For the pooled, charge-pinched stock the separate Shannon contribution
exceeds 0.9467 nats, giving total entropy above 1.3945 nats.

A further check on the normalized joint colour projection gives
S(S) − S(SR) > 0.2872 nats. Mathematically average over U ⊗ conjugate U
on the three levels. This preserves f and gives marginals I/3. By
concavity of conditional entropy the gap cannot increase. Dephasing
in a basis containing Φ and spreading the residual over eight outcomes
bounds the averaged joint entropy by −f log f − (1−f) log((1−f)/8).
This averaging proves a bound without adding an experimental operation.

## Which term could count toward area?

The [finite central-sector split](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L25-L103)
assigns the Shannon term to the bulk. For a maximally mixed triplet
taken as an edge factor, its candidate contribution p_c log 3 exceeds
**0.6560 nats** per selected booking. The within-sector entropy bound
above requires no assumption of exact maximal mixing. Electric charge
alone has one-dimensional irreducible representations. It does not
decide whether this degeneracy belongs to a non-Abelian boundary
factor or to the transported matter. The same link records support
both assignments. Neither the statistics of original singles sent
into known loads nor the count of such bookings identifies an
undisturbed screen ensemble. The [same-source geometric premise](https://github.com/FloatingPragma/observer-patch-holography/blob/887758b1f6446f92f2299e6b586d7b4c17691cf9/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4921-L4936)
and the observer's reception boundary remain open.

## How many distinct crossings would the area rule require?

Count a shared pair once. Test a specific dictionary in which **only**
the colour triplet supplies edge entropy, its conditional density is
maximally mixed, and the cut has the same colour probability as the
selected bookings. Let r be the number of distinct contributing
crossings per counted cell. If the [specified pixel](../../static_cap/README.md)
holds at the ordinary coupling, the equation is

    r p_c log 3 = 1.6309682414 / 4 = 0.40774206035.

The [counting interval and rational logarithm bound](test_crossing.py)
then require **0.61667 < r < 0.62156** at the stated simultaneous
coverage. This is a prediction for a separate census under those
hypotheses. Choosing a density in that interval to match Λ would be circular.

One selected booking per cell gives more than 0.6560 nats. Counting
both endpoint owners among the cells on one comparison with disjoint
pairs gives r ≤ 1/2 by counting endpoints. That allows less than
0.3306 nats per cell. Other contributions would have to supply more
than 0.07714 nats per cell in the second case. Asynchronous bookings
on successive preparations cannot be added to make a single cut.
Neither counting rule is imposed on a general observer boundary.
The measured within-sector entropy itself exceeds 0.4477 nats per
selected booking, but only an identified edge factor enters this
area calculation. [Local controls and the edge interpretation](ports/README.md)

## Replay

Run from the RER root.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.reference_entropy.crossing
d=model/candidate_laws/reciprocal_seam/openwave/row_28/reference_entropy/crossing
python3 -B -m "$m.measure" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
~~~

The optional acquisition verifies both kernel hashes, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`
and the five full array hashes. In each load's panel the count pairs
(total, corrected hits) are in chart 30,31 × trial 1…24 × blade 0…23
order. Examples give chart, trial, blade, raw and corrected bits, then
the [eight electric bytes](../../../../electric_archive.py) for each end.

~~~sh
run='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904'
python3 -B -m "$m.acquire" "$run" | diff - "$d/panel.json"
~~~
