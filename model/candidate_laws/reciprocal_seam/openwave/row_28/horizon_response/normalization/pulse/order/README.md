# Can one home comparison identify the prompt paths?

[The strict pairs](clock/README.md) test which physical phase records could mark equal intervals.

[Two signed turns](../turn/TWICE.md) can select the central time ratios without assigning any proper intervals in advance.

**On the colour records, yes.** Observer 0 applies the same final
sign test to two earlier cuts. A single sign whose accepted count
increases rules out the proposed order. If no sign increases,
the partner can actually produce the second cut from the first.
This fixes the whole comparison order. It also gives an optical
prediction in a regular static reconstruction without assuming
that repeated signs stand at stationary positions.

**There is a limit.** A recorded choice at the partner can cause a
later reading that fails this order test. The order of the active
comparisons therefore needs a physical identification separate
from the order of bookings or message delivery.

[Replay](read.py) · [Readings](record.json) · [Controls](test_order.py) ·
[Lean algebra](Order.lean) · [Four flags](../README.md)

## A sufficient test on the same lists

Use observer 0 at a = 1597151118, its partner b = 1597151106 and
probe j = 1597150785. At a use the other neighbour k = 1597151113.
All four sites come from release `20261203-electric-seams-v1`. The
[receipt](record.json) checks both Level 202 manifests, including
`level202-r3000` SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The [two terminal commands](../README.md#how-the-pulse-selects-the-marks)
come from the free-pulse comparison. The fresh samples, calibrated
frames, parked exposures, flag copies and later disclosures are
supplied follow-ups. All counts below are predicted probabilities.

For a disclosed pass condition use the two-colour table A at a,
per **original** attempt. Its trace is the surviving fraction.
On matched copies turn the chosen home sign to colour 1, give k
colour 1, exchange a and k fully and read k. A pass leaves colour 1
at a. The pass block is always on the same line P with weight

    mass(q,A) = tr(q A),      q a rank-one sign projector.

Keep every other outcome. This late operation acts on a,k, so it
commutes with the earlier partner operations on b,j. For two nested
conditions on the same trial list the later pass count cannot
increase. This is true shot by shot even before taking probabilities.

Consider any proposed partial order on the tables with two properties.

1. It includes the partner's actual refinements on the
   [balanced pure preparation](../../../../record_ball/recovery/README.md#which-continuations-exist).
2. It preserves comparisons under a common final test as above, on
   every chosen sign. At the output it suffices to compare counts on
   the one line P. No event in a spacetime at a pure sign is needed.

If A precedes B, an increase at any one sign would put the *larger*
output after the smaller. On that line the partner can already
reduce the larger weight to the smaller, contradicting antisymmetry.
Conversely, if no sign increases, A−B is positive semidefinite.
For a pure stopped pair with coefficient matrix g, A = gg†.
The effect g⁺B(g⁺)† lies between zero and identity on the support.
Two registered partner visits in its eigenbasis implement it. Thus

    A precedes B   exactly when   A−B ≥ 0.

[Order.lean](Order.lean) checks the abstract squeeze between
synthesis and the common final tests. This replaces a group
covariance requirement of the [operational cone theorem](../../../../../../../../../paper/tex_fragments/OPERATIONAL_CAUSAL_SELECTION.tex)
with a condition on this particular measured interface. It uses the
same principle that operational comparisons have to survive the
proposed transformations. The statement applies to the quotient by
the home table and **existence** of a nested implementation on matched
pure copies. It does not turn arbitrary trial lists with the same
table into identical lists.

## A control with actual feedback

Put p = sin²(h/2), r = 1−p. In the [original four visits](../README.md)
compare passes on 1 alone to passes on 3 and 4. In the X basis their
tables are diag(1,r)/2 and diag(r²,1)/2. The total weight and the
determinant both decrease. In fact the order by strictly decreasing
determinant on full-rank cuts is invariant under every **invertible**
common filter, since it multiplies both determinants by the same
factor. But the sharp −X count rises from r/2 to 1/2. A sharp test
excludes an assignment that survives this whole class of filters.

Now let b read flag 1 to command visit 3. On failure alone use colour
1 at π/2 in place of colour 2 at h. Still correct every changed probe.
This intervention changes the later −X count by p/4. The new value
is r/2 + p/4, still larger than the first count. Requiring pass 1 as
well as 3 and 4 restores containment. This illustrates the distinction
in the [semantic provenance module](../../../../../../../../../Lean/ObserverPatchHolography/Provenance/SemanticEventProvenance.lean)
between dependence of records and physical propagation. Also,
passes 1 and 2 separately give the same table, but a fraction rp/2
pass 1 and fail 2.

## A directly checkable quartet

Call balance O(w) = w I/2. For wᵢ > wⱼ define

    Eᵢⱼ(n) = [(wᵢ+wⱼ) I + (wᵢ−wⱼ) n·σ]/4.

This has eigenvalues wᵢ/2,wⱼ/2. The least balanced start and
largest balanced return in the order just proved are O(wᵢ), O(wⱼ).
Both bounds are attained. Between those records there is no allowed
transverse excursion. Any positive part of a rank-one difference
must have support on the same line.

Take four descending weights and compare E₀₂(n) with E₁₃(m).
Their difference has positive trace and determinant

    [(w₀−w₁)(w₂−w₃) − (w₀−w₂)(w₁−w₃) sin²(θ/2)]/4,

where cos θ = n·m. Hence the angular threshold is the cross ratio

    χ(w) = (w₀−w₁)(w₂−w₃) / [(w₀−w₂)(w₁−w₃)].

Use (1, 1−p, 1−4p/3, 1−2p), with either measured command. These
are additional matched preparations using the same partner
instrument. They give χ = 1/2 exactly. Compare all 36 ordered
choices from ±X, ±Y, ±Z. Six same-direction cases are interior,
six opposite cases are forbidden and 24 perpendicular cases have
one protected line. For n perpendicular to m the difference is

    p [5 I + (4n−3m)·σ] / 12.

On the home sign (3m−4n)/5 every rejected branch misses the pass
port. Increasing w₁ by p/2 instead makes that port gain p/5,
ruling out the new target. The experiment synthesizes the actual
pairs and measures the losses in both arms.

| Direct command | p | Gain on the earlier target | Feedback reversal |
|---|---:|---:|---:|
| Near | 1.8816752 × 10⁻⁶ | 3.7633505 × 10⁻⁷ | 4.7041881 × 10⁻⁷ |
| Far | 2.3230573 × 10⁻⁸ | 4.6461146 × 10⁻⁹ | 5.8076432 × 10⁻⁹ |

For two probabilities with absolute error ε each, a gain g is
resolved if 2ε < g. At Far, ε below 2.32 × 10⁻⁹ suffices for these
two controls. The exact zeros use the exchange algebra. The
[phase uncertainty](../README.md#how-the-pulse-selects-the-marks)
changes p within a batch calibration interval and leaves χ fixed
for any one common p. Independently missetting the auxiliary
exposures requires a new error budget.

## What forces a light path in the reconstruction?

Use the [regular centred static family](../README.md#what-the-same-central-event-would-prove)
with squared lapse 1−K|y|². Require the balanced cuts to describe
events on the centre's clock in decreasing w order. Require that
causal comparisons of the represented events include the legal
refinements and obey the common terminal test above. These are the
physical hypotheses. A realization may contain other events. No
coordinate for a noncentral mark, common duration, or stationary
assignment of such marks is given.

Let T(w) be central proper time in light-distance units. First work
at continuity points of this increasing-in-history clock. In a
static chart the earliest light travel time is the optical distance.
The event Eᵢⱼ must be on the outgoing null boundary of O(wᵢ).
Otherwise a slightly later balance could still reach it, contradicting
the larger eigenvalue. The same argument with an earlier balance
at reception puts it on the incoming boundary of O(wⱼ). Its static
time and optical radius must therefore be

    τᵢⱼ = (Tᵢ+Tⱼ)/2,       ρᵢⱼ = (Tⱼ−Tᵢ)/2.

All marks with the same n and the same starting cut are ordered
along one outgoing radial ray. This follows from equality in the
optical triangle inequality with the centre. The analogous statement
on the incoming ray holds at a common return. Connecting any two
pairs through a common earlier start and later return gives a single
physical bearing f(n), independent of both weights. Different n
at fixed weights give distinct bearings, since those records are
incomparable.

The threshold E₀₂(n) to E₁₃(m) is also prompt. If it had spare
time, increasing w₁ slightly at continuity points would preserve the
physical comparison, since the bearing stays fixed. The determinant
would become negative. This contradiction uses only a one-sided
change of one balanced cut. A finite list of isolated readouts with
no adjoining comparisons need not have this property.

## One clock comparison selects the curvature

Put a,b,c equal to half the three successive increments of T.
Set S(t) to sinh(√K t)/√K for positive K, t for K = 0 and
sin(√(−K) t)/√(−K) for negative K. The radial optical metric is
dρ² + S(ρ)² dΩ². For two points at radii R and Q, separated in
bearing by β and in optical distance by d, the constant-curvature
cosine law gives

    S(d/2)² = S((R−Q)/2)² + S(R) S(Q) sin²(β/2).

For the prompt crossing R = a+b, Q = b+c and d = a+c. Hence

    sin²(β/2) = S(a) S(c) / [S(a+b) S(b+c)].

At χ = 1/2 the six signed axes force this value to be **1/2**.
Indeed all twelve unordered cross-axis pairs have a common physical
dot product. The three differences f(+i)−f(−i) are nonzero and
pairwise perpendicular. Every sum f(+i)+f(−i) is perpendicular to
all three differences, including its own by unit length. In three
spatial dimensions every sum must vanish. Thus each pair is
antipodal and the common cross-axis dot product is zero.

Given independently calibrated a,b,c the right side strictly
decreases with K. Each ratio S(u)/S(v) with 0 < u < v does so,
by differentiating its logarithm and using that x coth x increases
and x cot x decreases over the respective domains. For negative K
both radial lengths must be below π/(2√(−K)). Thus one such clock
comparison fixes **at most one** K. It selects K > 0 precisely
when ac/[(a+b)(b+c)] > 1/2. A supplied booking convention assigning
one equal clock interval to each successive balance gives 1/4 and
cannot support positive curvature on this quartet.

## Why the stations can also be forced

This extension uses the whole family of allowed settings. For
K positive, zero and negative respectively choose the central
coordinate

    F(T) = exp(−√K T),    −T,    −tan(√(−K)(T−T*)/2).

For the last choice work off the pole. A common chart is possible
since every pair of continuity points has a return radius below
π/(2√(−K)). The optical ratio just derived is χ evaluated on F(Tᵢ)
by the subtraction formulas. Thus w ↦ F(T(w)) preserves every
harmonic quadruple, meaning χ = 1/2.

Here is the short projective argument. Fix an outer weight w₀
and set sᵢ = 1/(w₀−wᵢ). Then χ = (s₂−s₃)/(s₁−s₃). The same change
at the image makes the map preserve midpoints. Monotonicity and
repeated bisection force an affine map in s, hence a fractional
linear map in w. Overlapping intervals give the same map by agreement
on three distinct points.

This also justifies continuity on the open weight interval. A
monotone T can have only countably many jumps, since their disjoint
open gaps each contain a rational. Fix w₀ at a continuity point.
Translate any midpoint triple in s by a sequence of common small
positive shifts avoiding the exceptional points, then by negative
shifts. Both one-sided limits satisfy the midpoint identity. Their
affine maps agree at continuity points, hence everywhere. There are
no interior jumps. At an initial endpoint require one-sided
continuity or scale all the weights into the interior by a common
factor. No finite experiment is claimed to have measured all these
cuts. The pure-pair synthesis and order calculation cover them
analytically on the stated apparatus.

Now consider four balanced weights λ, λr, λr², λr³ with 0 < λ,r < 1.
Three pairs of opposite visits give these weights for the same
command. Their χ is r/(1+r)² < 1/4. If the middle proper interval
is no longer than either outer one, K must be positive, since
concavity of S at K ≤ 0 gives a ratio at least 1/4. If the three
intervals are equal to L, the optical ratio is s/(1+s)² with
s = exp(−√K L). The [scalar proof](Order.lean) gives r = s.
The fractional linear map now agrees with a scaling at three
points, hence F(T(w)) = const · w throughout the connected domain.

It follows that every repeated normalized sign lies at a fixed
physical bearing and radius. In fact tanh(√K ρᵢⱼ) equals
(wᵢ−wⱼ)/(wᵢ+wⱼ), the measured sign magnitude. The limiting pure
directions approach the horizon. With a calibrated proper interval
Δt in seconds and a qualified vacuum, Λ = 3[log(r)/(c_light Δt)]².
No conversion from booking counts to seconds has been used.

## What remains physically unresolved

The common sign tests establish a sufficient and necessary order
**for continuing the active comparison**. They do not establish
that every causal connection of the physical light and clock
observations respects this order. The feedback control shows why
that distinction matters. The flat reconstruction with time 1−w
at balance and spatial vector equal to the unnormalized sign sums
preserves the entire order. A repeated normalized sign changes
its range there. The proper central intervals or another independent
scale comparison must distinguish that possibility.

A finite timing test needs one identified central quartet and
enough neighbouring comparisons to certify its prompt boundaries,
or a theorem supplying that correspondence. A physical vacuum also
needs the common stress reference. Neither an assigned angular
area nor equality of the numbers of booked visits supplies those
premises.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_response/normalization/pulse/order
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization.pulse.order
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Order.lean")
~~~
