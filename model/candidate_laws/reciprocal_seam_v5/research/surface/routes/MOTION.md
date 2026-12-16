# Can the two surface marks move as one report?

**Independent two-contact releases lose about 68.7% of
the paired reports when attempting a change of section.**
A supplied coherent control keeps the two marks together
at the readout and passes a reversal that a shared coin
fails. The required coordination has a range cost. The
calculation leaves the survival of a freely moving
excitation in three dimensions open.

[Protocol](MOTION_PLAN.md) · [Paths and detector](motion.py) ·
[Repeated guides](wave.py) · [Tests](test_motion.py) ·
[Scalar identities](Routes.lean)

## Which movements are being compared?

Use [the two homes and the pinned Level 202 bookings](DEPTH.md#registered-pairs).
The 11,778 registered reports pair a lower and a neutral
mark in this extra preparation. The archive supplies
names and contacts. All motion below is calculated.
The two homes compare the booked pair after each
complete two-contact exposure on fresh copies. They
keep the missing and mismatched reports too. The
experiment supplies the matching of exposures.

Use the [previous two-contact rule](../../../../reciprocal_seam_v4/research/observer_clock/light_alignment/paired_motion/README.md#what-changes-in-three-directions).
A mark may stay or follow two enrolled contacts.
Both marked terminals of a report have the same X.
Changing X therefore moves both marks. The 56,458
undirected moves include 26,295 that change X. In
both directions this gives 52,590 launches from
11,498 bookings. The program intersects the neighbour
lists on each move. Each leg has one middle home and
the two legs are disjoint.

For example, the change from (−1,2,32) to (0,1,32)
uses the two legs

    1597150214 → 1597150220 → 1597150209
    1597149446 → 1597149452 → 1597149441.

Isolate those guides. Put a lower at the first start,
a neutral label 4 at the second and vacancies elsewhere.
Keep all other contacts closed. The middle homes have
odd parity, absent from the registration. Moving just
one leg to its target mismatches X. Only the two
starts together or both destinations together give
a booked position. This argument applies to every
listed launch. It allows a single three-site calculation
per preparation on each leg. These are counts of
eligible moves, not independent samples of a decay rate.

## Keeping every outcome

Use R for the original booking, S for the target
and L for all other outcomes. First take independent
offers in order on each leg. Each offer with one
marker present succeeds with probability 1/2.
A missed first transfer leaves no mark to move at
the second. The three probabilities per leg are
(1/2,1/4,1/4). Next use two matched release layers
on each three-site tree with no intermediate record.
For single-link probabilities p,q the three outcomes
are (1−p,p(1−q),pq). At each stop the path to a
given position is unique. The inactive link phase
does not affect these probabilities. The program
checks full joint sector evolution against the two
single-link calculations.

| Preparation | R | S | L |
|---|---:|---:|---:|
| Recorded v5 offers | .250000 | .062500 | .687500 |
| Free release on blank links | .250151 | .062425 | .687424 |
| Free release on lower fields −1,−2 | .250017 | .062492 | .687492 |

The neutral guide stays blank. The offset cancels
the net change of electric work for a completed
two-link delivery. It leaves large losses. These
are losses of the chosen paired registration.
The material labels still exist at their actual stops.

### What independent detectors permit

Suppose the two indicators for a mark at its starting
home are independent with probabilities x,y. Then
R = xy, S ≤ (1−x)(1−y). The two mixed readings are
failures, so

    L ≥ x(1−y)+(1−x)y ≥ 2√(RS).

The square of the middle expression minus 4xy(1−x)(1−y)
is (x−y)². Thus an equal split needs at least half the
probability outside the two bookings. More generally
the same argument applies to *sections* with R the
retained original section and S any retained changed
section. In that case the product xy bounds R from
above. The two section indicators must be independent.
A continuous change between return-dominated and
arrival-dominated populations crosses R = S. A
stroboscopic detector can miss that crossing.

Suppose preparation is a product over the contact
graph, with local apparatus and no shared random
command, entanglement or outside communication.
After t layers of disjoint nearest-neighbour operations,
a start detector depends only on its radius-t inputs.
For start homes d contacts apart, 2t < d leaves
disjoint inputs. The probabilities factor by applying
the two pulled-back detector operators to the product
preparation. This argument also allows local records
and messages passed over those contacts. A coordinated
equal split of the two bookings with loss below 1/2
therefore requires at least ⌈d/2⌉ layers. The bounds
range from **9 to 62 layers** on the induced patch.
They concern contact depth, with no conversion to
elapsed observer time. Extra connections or existing
correlations change the premise.

## A joint control and a discriminator

Supply a shared coherent bit and the ability to
control dressed exchanges while separately compensating
the electric phases. On each path the sequence of
swaps on links 1,2,1 transposes the endpoints,
including their field changes. Let S₀ be the product
of those two transpositions. The paired pulse is

    U = (I+S₀)/2 − i(I−S₀)/2.

With the bit initially zero apply Hadamard, controlled
S₀ and Hadamard. This records the sign of S₀ coherently.
Multiply the negative branch by −i. Undo the sign
calculation. The code checks the full 18-dimensional
matrix and the return of the bit to zero. This requires
a shared control that can reach both marks. One such
call has no assigned duration in native service layers.

The original booking goes to equal probabilities
on start and target. A shared fair command to stay
or do both swaps gives identical sharp counts.
Instead insert phase φ on the target without reading
the intermediate placement and apply U inverse.
The coherent return probability is (1+cos φ)/2.
The mixture gives 1/2 throughout. At 0, π/2 and π
the numerical tests recover (1,1/2,0) and
(1/2,1/2,1/2) respectively. The signed lower field
changes for completed delivery on initial pairs
(−1,−2), (0,0), (−3,−3) cost 0, 1, −1. The
intermediate work and coherent controls are extra
resources. The endpoint pulse alone supplies
neither their full work bill nor a rest energy.

## What a repeated volume would predict

A further comparison assumes a translation-invariant
array of the available step types. Use the paired
coordinates in units (√3,1,1)/2. An orbit of a
step includes all independent sign changes and
interchange of the last two axes. Keep the relative
rates 3,1,1 of the earlier sixteen steps. Test a
scalar kinetic generator with Fourier value

    Gₕ(k) = Σᵣ wᵣ [1−cos(h k·r)] / h²

for physical step vectors h r. The scaling, repeat
rule, matched clock and absence of retained path
records are supplied. The pulse above proves a
single coherent comparison is possible with a shared
controller. It does not derive this generator.

The original weights give an isotropic second
moment. Every original step satisfies
rₓ⁴ = 3rₓ²(rᵧ²+r_z²). Isotropic fourth moments
would require the fourth x moment to equal three
times each mixed moment separately. Together
these force zero fourth x moment, impossible with
positive longitudinal rates. This rules out exact
fourth-order isotropy within those steps. The
leading long-wavelength limit can still be isotropic.

As a controlled alternative preserve the original
rates up to one common factor. Allow extra orbits
reachable by two original steps. Requiring isotropy
through degree four determines the following
smallest extension in that class.

| Integer step before axis scaling | Directions | Rate per direction |
|---|---:|---:|
| (0,1,1) | 4 | 96 |
| (0,2,0) | 4 | 32 |
| (1,1,0) | 8 | 32 |
| (0,2,2) | 4 | 42 |
| (1,2,1) | 16 | 48 |
| (2,0,0) | 2 | 32 |
| (0,4,0) | 4 | 15 |

The test forms all eight new orbits, then solves
four rational equations. The x and y second moments
agree. The x and y fourth moments each equal three
times their corresponding mixed moment. The two
mixed moments agree. Sign and transverse symmetry
supply the other equations. A solution with fewest
positive extra rates uses independent columns. A
dependence could be subtracted up to the first zero
rate. Thus checking independent sets through size
four suffices. Exact elimination returns one positive
solution of size four and none smaller.

The new second tensor is 960 times identity. The
fourth moment along k is 1152 |k|⁴ and the weighted
sum of sixth powers of step lengths is 863232/64.
Taylor's bound gives

    |Gₕ(k) − 480 |k|² + 48 h² |k|⁴|
        ≤ 863232 h⁴ |k|⁶ / (64·720).

On seven unit wave vectors the largest directional
spread drops from .0681 at h = .5 to .0000172 or
less at h = .0625. On the finite contact survey,
requiring an actual intermediate booking permits
12,568, 57,195, 6,315 and 6,803 extra undirected
links in the listed order. Of 933 originally complete
sites, **98 have all 42 exits**. None has complete
coverage for a second step. Those counts are
availability tests. They do not measure coherent
rates. A stationary continuum band on the repeated
array would still leave its realization and stability
on the registered surface unresolved.

## Replay

    python -B -m model.candidate_laws.reciprocal_seam_v5.research.surface.routes.motion
    python -B -m model.candidate_laws.reciprocal_seam_v5.research.surface.routes.wave
    python -B -m pytest -q model/candidate_laws/reciprocal_seam_v5/research/surface/routes
