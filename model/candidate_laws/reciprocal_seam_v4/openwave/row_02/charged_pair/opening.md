# Can a local opening give an inertial reading?

**Yes. On the two-count alternating guide the smallest positive inverse
curvature is 0.05001534 to 0.05001535 sweeps per squared cell.** Two
different integer fields give this same value. A single vacancy and
double open locally. Nothing prepares a travelling mode or chooses
its frequency. Two charge probabilities measure the response. A
separate interference test on the same release gives a second estimate.

The number is specific to the positive branch on this repeated
interior. The source populates both branches. A minimum over fields
does not identify the lightest charged particle or set a rest energy.

[Source and readers](opening.py) · [Counts](opening.json) · [Checks](test_opening.py) · [Archive](archived_openings.py) · [One-count scale](one_count.py) · [Results](archived_openings.json) · [Archive tests](test_archived_openings.py) · [Algebra](Reading.lean)

## What the archive supplies

Use Level 4, seed 2026120113, release `20261203-electric-seams-v1`,
manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`,
archive SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`.
The [native preparation](../../../source.py) supplies reciprocal
neighbours, visit priorities and initial loads. The electrical
records give a **change** on a link. The initial field, isolation
and subsequent visits are supplied on fresh simulations. A count
means one continuing record of each enrolled holder from release,
including waits. The two-count and [five-count](README.md) clocks
are separate.

There are two experiments. A new coherent opening on the ten
[Row 30 holders](../../row_30/README.md) tests the two readers.
Then the holders of all 218 archived strict links repeat their own
sharp outcomes on replicas. The sharp experiment respects the
record already made of where the charge went.

## A point source on five cells

Number the ten positions from zero. The central pair 1239 and 1238
at positions 4 and 5 originally held loads 2 and 1. Prepare instead
a vacancy and double, other positions vacant. Keep the Row 30
exterior and the oriented field f+3 on the middle link. For a lower
at x the outward value on link j is f on even links or −3−f on odd
links, plus 3 when j < x. Use f = −1, −2, 0 and −3. The
[registered opening](../../../../reciprocal_seam/electric.py)
gives the odd combination of LU and UL, including each electric
write, up to a common sign. The two collar outcomes agree. Never
copy the direction on this launch.

* At count one ask whether 1238 holds the lower. Call the probability q.
* At count two on separate copies ask whether 1236 or 1244 holds
  the lower. Call this p. No position or neutral outcome is discarded.

Write g = π/4, d = (2f+3)/72, w² = g²+d², r = d/g, t = g sin(w)/w
and c = cos w. After stripping a common phase the first turn on
the two placements is

    A = [[c+i r t, i t], [i t, c−i r t]].

Act on (1,−1)/√2. The right probability is
[c²+(r+1)²t²]/2 = 1/2+r t². On the next visit the two placements
have different outward destinations. Each transfer has probability
t² whether the neighbour is upper or vacant. Thus **p = t² and
r = (q−1/2)/p**. Both reports count the full launch population.

On the uniform neutral order the [passive-label theorem](../../row_30/neutral_clock.md)
reduces the two turns to those of the lower alone. With cell ratio
−exp(ik), the off-diagonal entries of the second turn are
−it exp(∓ik). Half the trace of the product is

    cos ω(k) = 1 − 2r²p − p(1−cos k).

On the positive short branch put δ = ω(0). Differentiating twice
gives the scale reading

    m = 1/ω″(0) = sin δ / p = 2|r| √(1/p − r²).

This consequence of the interior transfer law is inferred on a
finite apparatus. It concerns a component of the released signal.
A generic upper at a sharp rank also excites other components.
The [full ten-holder persistence test](../../row_04/charged_wave.md)
uses a different launch and supplies no lifetime for this one.

## An independent clock on that same source

At count two or four project on the uniform order of the nine
neutral ranks, aligning the lower and each electric write. Compare
the five cells with ratio −exp(ik) and the two internal positions
with the even sign. Score every failure as zero. Write Bₙ(k) for
the unconditional probability after n two-count sweeps. The neutral
order is initially one sharp rank, common to both charge placements.
Its uniform component has weight 1/9. Every neutral swap fixes that
component and preserves its orthogonal complement. One central
cell contributes weight 1/5 to the normalized cell comparison.
Consequently

    45 Bₙ(k) = |⟨even | U(k)ⁿ | odd⟩|².

The identity holds through n = 2. At most one cell boundary can be
crossed per sweep. No boundary operation has affected an occupied
end before the last read. A measurement that just ignores the upper
would sum probabilities over ranks and fails this identity.

At k = 0 the odd ray has expectation cos δ in the unit-determinant
block. The two eigenlines therefore have equal weight. The
orthogonal probability is sin²δ. Cayley–Hamilton gives the second
equation below at any k with nonzero first signal.

    sin²δ = 45 B₁(0),       B₂(k)/(4 B₁(k)) = cos²ω(k).

On the tested short branches both cosines are positive. Recover p
from cos δ − cos ω(π/2) and m from sin δ / p. This clock uses
neither charge count, field index nor exchange rate in the inversion.
B₂(0) is an extra prediction. The reader also checks the ratio at
π/2 against the charge prediction. The oscillations fix a relative
phase on the stated branch, leaving whole turns and a common phase
unmeasured.

| f | q | p | Inertia from charge | Inertia from the clock |
| ---: | ---: | ---: | ---: | ---: |
| −1 | .508841 | .499966 | .04964 to .05071 | .04912 to .05096 |
| −2 | .491159 | .499966 | .04954 to .05060 | .04905 to .05088 |
| 0 | .526510 | .499698 | .14938 to .15056 | .14888 to .15097 |
| −3 | .473490 | .499698 | .14947 to .15059 | .14932 to .15139 |

The first two columns are calculated probabilities. The intervals
use six independent simulated binary banks of 2³⁰ copies per field.
For observed rate a and underlying probability u, invert
|a−u| ≤ √(2ut)+2t/3 with t = log(48/.01)/2³⁰. Bernstein's bound
with variance at most u and a union bound give 99% joint coverage.
Include 10⁻¹⁰ for probability computation and rounding. The intervals
overlap within each field. They do not resolve the small difference
between δ and m times the neutral speed squared seen with
[ideal projections](../../row_30/shared_ruler.md).

Copying the initial position gives q = 1/2 even though p is
unchanged. The resulting apparent zero fails the clock comparison.
Halving exchange with the same writes and bookings lowers p below
.147. The [Collider replay](launch.mjs) checks the 24 unmarked rates
from the Level 4 wiring and WebAssembly electric columns.

## Which response is lightest?

This part is an exact bound on the model, separate from the sampled
intervals. Unitarity gives c² + (1+r²)p = 1. Hence

    p²[m²−(2r)²] = p(2rc)² ≥ 0.

For nonzero transfer this gives m ≥ 2|r|. A vanishing transfer would
give no moving band to weigh. In the registered law r = (2f+3)/(18π).
Except at −1 and −2 every integer f has |2f+3| ≥ 3 and therefore
m ≥ 1/(3π) > .106. At the two exceptions the interval evaluation
of the native turn gives **.05001534 < m < .05001535**. Reversing r
does not change m. This proves the minimum over the integer electric
settings of this two-count stencil, without truncating the field
range. [Lean](Reading.lean) checks the first probability, the even
port, the polynomial identity and the integer case split. The
[interval test](test_opening.py) bounds the remaining functions.

The bound assumes the specified alternating field, geometry,
exchange and translation reading. It does not compare all
calendar choices, neutral sectors, clocks or possible charged
excitations. It does not select which field the source inhabits.

## A single question after a recorded opening

Consider the 218 native strict writes on the same sphere. Orient a
write from the former vacancy A to the former double B. The archive
specifies the matched loads, the reciprocal change and the final
charge on both ends. The lower is at A for a −3 change and B for
zero. Retain that sharp alternative on a fresh isolated copy.
For each chosen f set the initial cut to f+3 and include the actual
change. Route three held positive colours on other enrolled sites.
Route f+3 units to A and −f to B without using the link under test.
Each charge assignment is checked against the link divergences.

**After one continuing count did the other holder receive the
lower?** The yes probability is p regardless of starting side.
For a calibrated g the positive odd index j = |2f+3| gives

    w² = g² + (j/72)²,        p(j) = (g sin w / w)².

For w through π/2 this decreases strictly since sin w − w cos w
has derivative w sin w and vanishes at zero. Beyond that point
p ≤ 1/4. Thus every index at least five gives at most p(5) < .49917.
Accept a bank only when its interval is above that limit and
contains exactly one of p(1) and p(3). Opposite signs remain tied.
The detector gets the count and its error budget. It receives
neither f nor an inertia.

| Index | Sharp transfer | Eligible banks | Inferred two-count inertia |
| ---: | ---: | ---: | ---: |
| 1 | .499966446 | 421 | .05001534 |
| 3 | .499698076 | 428 | .14999246 |

All 849 banks reproduce their index. Each has 2³² simulated binary
draws. Hoeffding's radius √(log(2 × 872/.01)/(2 × 2³²)) plus 10⁻¹⁰
gives 99% joint coverage across these proposed banks. This budget is
separate from the six-question test above. The two classes repeat
across the sites. No archived trial measures p. A single contact
measures transfer, and a prediction of inertia from it uses the
proved continuation on the specified guide. To replay individual
banks use `one_count.banks(links, events)` in archive order. The
receipt binds their digest, extrema and all excluded addresses.

Eight of the 218 links are bridges. Removing one separates the
two ends. Each side must have space for its assigned holds. This
excludes 23 of the 872 arrangements. Every source has at least one
admissible setting. The boundary test is for this three-colour
preparation. Other exterior preparations could change the list.

If g is free, the one-count inference fails. A rate slightly below
π/4 at index one reproduces the index-three transfer but gives
inertia below .051. The [test](test_archived_openings.py) constructs
that alternative. The two charge or even-port readings retain
additional information.

## Two neighbours check the calibration

There are 163 ways to add a later contact to each end with four
distinct sites. Ten have neutral outer holders with no other strict
write. Hold colours at 1, 2 and 3. Seven windows on six distinct
openings have balanced exteriors on all four settings. In the
other three, some component left after removing the path has
nonzero total required divergence. The [receipt](archived_openings.json)
keeps the failed sums. These fixed holds differ from the mobile
choice of exterior sites in the isolated test.

At 2186–2187–2184–4676 the recorded change is −3. The lower
starts at 2187. On the first visit measure the odd sign on the
middle contact. On separate copies one count later ask whether
either outer end holds the lower. Write O for the first probability.
For a sharp left start the first column of A gives O = 1/2−rp.
For a right start O = 1/2+rp. Thus use q = 1−O or q = O respectively.
The second reading is p as before. There is no need to erase the
archived direction. At f = −1 this example gives O = .49115865
and p = .49996645.

For an additional check after two counts ask for the opposite
internal position with alternating cell sign, summing coherently
over the R possible orders of the three neutral labels. The
off-diagonal amplitude of U(0) has modulus 2|r|p. Only two
positions of this parity are present. The missed positions of
the extended guide have zero amplitude at this stop. Thus the
probability is 4(q−1/2)²/(2R). All 28 replays agree within 10⁻¹⁴.
These are ideal calculations. The third reading requires
coherent alignment of the upper orders and electric writes.

## Where the mass inference stops

The odd opening projects equally on the two rest lines in the
passive component. Relative to the lower of those two lines its
mean price is δ on the short branch. Adding a common energy per
stock shifts both lines together. It changes no charge count,
odd sign or even-port probability. The measurement of inertia
and the minimum over settings therefore leave the absolute energy
and the identification of a particular lepton open.

[Replay commands](README.md#replay)
