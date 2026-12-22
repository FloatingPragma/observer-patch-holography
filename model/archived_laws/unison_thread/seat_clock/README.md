# Does a transported hand keep radar time?

**The recorded appointments cannot serve as exact light cones
in a flat 3+1 chart on either sphere.** The [six-event proof](../seat_dimension/README.md)
uses no clock hypothesis. With only the comparisons to home 0,
the answer depends on the proposed clock. Most importantly,
[one spatial dimension already suffices](RADIAL.md) for the tested
central timing comparisons if their calibration can move by about
1.41 or 2.25 active intervals per boundary. This ambiguity matters
before inferring a volume or attributing motion to gravity.

[Plan](PLAN.md) · [Measurements](results.json) · [Changing speeds](RADIAL.md)
· [Actual intervention and receiver](SIGNAL.md) · [Replay](REPLAY.md)

## 1 · The same measurements

Take the [ordinary launch](../seat_wave/LAUNCH.md) and the
[independent repeat](../seat_wave/STAY.md) on unchanged
[Unison Thread](../law.py). Each began with random loads at
1,280 homes and settled completely. The two legal executions
agree. The measurements used here come from the delivery to 0
at seal, including other homes' original comparisons. Each
origin counts $\pi/(6\ln 3)$ per active interval on its own
reference clock. The labels give no common physical epoch.

| L3 opening | Active writes | Seals at 0 and 1279 | Hand forecast through | Clean releases | All routed releases |
|---|---:|---|---:|---:|---:|
| 1963001 | 125 | 173 and 169 | 65 | 48 | 149 |
| 1973001 | 652 | 700 and 696 | 63 | 48 | 123 |

Keep an initial vacancy or double that makes transfers on at
least two distinct writes before cancellation. Include the
remaining comparisons on the cancellation write through its
actual hand detector. A meeting with another like load loses
unique charge identity. Omit these paths from the clean
comparison. The larger sets include them under the specified
[hand routing](../seat_hands/README.md). The sets overlap.
The [full next destination](../seat_path/README.md) and
[return to a previous home](../seat_path/RETURN.md) use different
selections. The distinction matters when trying to identify an
independent moving clock.

## 2a · Which clock rates fit the signs?

[Polynomial forecast](clock.py) · [Direct calculation](independent.py)

Let a moving write contribute s free turns and every other write r.
One or more live transfers count once. Include live transfers
before cancellation on its own write. A swap of the neutral
hand after cancellation still transports it. It adds no moving
write. The two free frequencies change together. Unit turns
are the prediction of the registered clock. Keep the pulses,
link evolution, reset preparation and analyser fixed.
The comparison assumes these other operations stay calibrated
when the proposed clock changes.

For each hand multiply the measured pulse operations and the
links predicted from earlier transfers in their actual order.
For the triplet the free gate is a rank-one projector plus its
complement times $z=\exp(-i\pi s/6)$ or $w=\exp(-i\pi r/6)$.
The amplitude is a polynomial in z and w plus one doublet term
of phase $-\pi(3+\sqrt5)(ms+nr)/12$ for m moving and n other
writes. The squared modulus gives the probability of plus.
The other reader reconstructs paths and gains from the opposite
end and propagates the five components directly. On the nine
rate pairs and the additional checked witnesses their predictions
agree within $10^{-7}$. The [tests](test_clock.py) also compare
the two trajectory selections and trigger addresses. Signs enter
only after selection and prediction.

| Opening | Set | Plus observed | Unit prediction | Moving rate if r = 1 | Smallest compatible A with both free |
|---|---|---:|---:|---|---|
| 1963001 | Clean | 8 | 8.10 | 0.0129–1.9856 | 0.0972–0.0976 |
| 1963001 | Routed | 26 | 27.28 | 0.9406–1.1890 | 2.9647–2.9669 |
| 1973001 | Clean | 11 | 10.53 | 0.6955–1.7469 | 2.5925–2.5941 |
| 1973001 | Routed | 29 | 28.67 | 0.9274–1.0440 | 3.8310–3.8329 |

The rate column encloses a projection, possibly with gaps.
The last column encloses an infimum for just two necessary
inequalities per history, defined below. Neither column gives
a positive fit to every timing comparison.

## 2b · Two tests on the same paths

Take the last appointment ancestor p and first descendant f
on 0's reference line for each selected close. The
[contact brackets](../seat_radar/README.md) use records through
97 and check both directions independently. Suppose that 0 is
inertial and every opportunity and absence corresponds exactly
to causal reach. Then $P=t-R\in[p,p+1)$ and
$F=t+R\in(f-1,f]$, with light speed one. Between two closes,

$$
(ms+nr)^2 \le A(1+\Delta p)(1+\Delta f).
$$

In flat geometry $A=1$ by the [segment and sum bounds](../radial/Radar.lean).
More generally A bounds a proposed squared conversion from
optical increments to proper time. Use the largest required
ratio on these two spans from each sphere.

| Opening | Origin | Closes | Required at A = 1 |
|---|---:|---|---|
| 1963001 | 271 | 3–5 | $2s\le\sqrt2$ |
| 1963001 | 969 | 9–12 | $s+2r\le\sqrt2$ |
| 1973001 | 1194 | 20–22 | $2s\le1$ |
| 1973001 | 1194 | 19–22 | $2s+r\le\sqrt2$ |

Even the clean signs on 1973001 exclude this joint reading.
On 1963001 the routed comparison excludes it. The clean
comparison there admits, for example, $s=0.2208252$ and
$r=0.1102295$ to the stated precision. The signs constrain
**common** factors across the cohort. Only 9 and 7 clean paths
respectively have an entirely moving span with complete brackets.
A single sign gives no elapsed time for its own journey.

### What the numerical bounds mean

Search $[0,2]^2$ and its line $r=1$. At A = 1 the inequalities
themselves put every nonnegative solution inside the square.
The larger A estimates apply only inside it. For every proposed
pair compare the product of the nominal answer probabilities
with that of the proposal. Subtract $10^{-7}$ per numerator
and add it per denominator. Keep log ratios up to $\log 400$.
Under the specified independent conditional draws the ratio
against the true pair has expectation at most one. Thus the
probability of losing that pair is at most 1/400 per selection
under the assumed numerical allowance. This covers all projections
of the same set, with a union bound of 1% over four selections.
These are retrospective comparisons. The bound excludes neither
selection across earlier studies nor detector misspecification.

For a box with radii a and b remove an overall phase at each
free turn. Put $D=\pi(3+\sqrt5)(ma+nb)/24$.
In the direction of any point in the box the first two vector
derivatives along the unit parameter interval have norms at
most D and $D^2$. Twice differentiating the answer probability
bounds the Taylor remainder by $2D^2$. Apply the tangent
inequality for log at a positive argument, sum the linear
terms before bounding each coordinate and keep every box
that could improve an extreme. Subdivide to depth 13.
Rounding a tie between a corner and a witness can change
the number of boxes visited. The [test](test_clock.py)
counts the centres scored and checks the intervals, budget
and witness against the archive. If the count differs, it
also repeats the search with separate products and sums
for the budget, requiring the archived count and enclosure.
An independent check bounds each probability separately before
taking logs and repeats the three exclusions at A = 1.
The padding is an assumption on numerical accuracy. The
cross-checks do not prove a floating-point bound everywhere.

## Which premise remains?

The [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
in `thm:order-clock-metric` compares two metrics on the same
four-dimensional domain given their full causal order and a
calibrated clock through each event. The
[proper-time theorem](../../../../Lean/Time/ProperTimeCalibration.lean)
requires an affine timelike history. The two experiments here
check proposed identifications of those inputs. Agreement on
appointments supplies neither input by itself. Indeed the
[matched offer experiment](SIGNAL.md) distinguishes opportunity,
field influence and detector resolution on the path from 1194.

The same paper's `thm:record-area-response` and
`thm:regional-einstein-bound` require fixed-volume comparisons
and the calibrated relations among entropy, stress and area.
The [earlier regional test](../seat_stress/VOLUME.md) and
these clocks leave that premise open. The next useful measurement
is a range from an identified two-way signal on this preparation,
with a measured delay and an independent return bearing.
