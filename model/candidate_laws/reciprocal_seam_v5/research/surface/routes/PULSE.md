# Can a charged marker carry the direction reading?

The receiver recovered the length and signed displacement
on **45 prepared paths** from counted releases. The
electrical bill gave the same three integers. Inverting
one orientation defeated the comparison with a second
path. This tests a supplied guide, a prepared field and
a chosen exposure. It does not show free motion.

[Work plan](WORK_PLAN.md) · [Timing plan](PULSE_PLAN.md) ·
[Contacts and accounts](banks.py) · [Timing trials](pulse.py) ·
[Registration](README.md#what-did-the-observers-record)

## Which deliveries were tested?

Use all 42 simple paths from C to 14 other homes
in its component of the attended central contacts.
Stop each path on first arrival at its designated
endpoint. In the [separate contact cut](DEPTH.md#registered-pairs)
take the last three homes discovered by breadth first
search in stored port order, starting at C. Their
names are 1597147724, 1597148046 and 1597147718.
The paths have 143, 144 and 144 contacts. These are
642 contact traversals over both tests. Neighbours
pass the signed slot convention along the first set.
The second set uses the deposited mouth labels and
parities. Neither uses the endpoint forecast to set
the field.

Use a separate simple path replica for each trial.
Put label 5 at C and vacancies on the other homes.
A controller selects just the next contact. The two
ends independently retain each attempt and agree on
whether the destination acquired the marker. Hand
the accumulated count to the next owner on success.
Repeat a failure with fresh detector records. At the
destination retrace the guide with the field left
by the outward delivery. These are additional services
on replicas. The [v5 primary](../../../SPEC.md#primary)
itself offers each edge once. No reference lost in
transport has been restored by an appointment.

Let d count the contacts, n the three signed totals
and v a triple of signs. Use one minus sign at a
time in slot order and withhold the all-positive
setting. For step εeᵢ set the initial field along
travel to f = 3εvᵢ. In the opposite bank reverse
every preload. Supply the compensating exterior.
The two endpoints read opposite signs. Write t = v·n.
The first bank has (d+t)/2 positive fields and the
second (d−t)/2. This only uses a simple path.
Revisiting a link could change the next price.

## Work and its return

First allow fresh sharp primary offers until success.
The exact registered columns give probability 1/2
independent of sign. A failure leaves stocks and field
unchanged. A success adds three to the oriented field.
Each bank starts with d/2 units of field work. On one
link the change is

    Δ = ((f+3)² − f²)/18 = 1/2 + f/3.

The outward changes are d/2+t and d/2−t. The return
restores the original field and stock. Counting only
positive field increments on both legs gives d+t/2
and d−t/2 respectively. The signed difference on
the outward leg gives 2t. Three readings tᵢ give
nᵢ = (tⱼ+tₖ)/2 for the other two indices j,k.
On the neutral label 4 all field changes vanish.

At home 1597150785 the two-step path (+1,−2) and
four-step path (+3,−2,+1,−3), using one-based axes,
give (1,−1,0). The longer path costs one extra unit
on each outward bank. Reversing the first mark on
the short path changes the result to (−1,−1,0).
Both detectors see the same wrong answer on that
path. The second path exposes the error.

## The count-only experiment

On another copy release on one isolated active link
for 33 matched comparisons without a placement record.
Switch off exchange, then read the stock sharply and
keep the result. Both ends can count the attempted
exposures. They do not measure durations at separated
homes on a common clock.

The [release matrix](../../../../reciprocal_seam_v4/dynamics.py)
has exchange magnitude g = π/4. The diagonal field
difference is Δ/6. Remove its common phase and set
h = Δ/12, ω² = g²+h². Squaring the traceless matrix
gives ω² times the identity, so the transfer
probability is

    p(f) = g² sin²(33ω) / ω².

The executable checks both orientations with the
[v5 release](../../../dynamics.py). On return the
diagonal order reverses with unchanged probability.
A failed measurement leaves the launch ray intact.
The switch costs 6g on activation. Conservation
during exposure leaves 6g−pΔ in the exchange term
just before shutdown. Switching it off therefore
costs −6g+pΔ in expectation. The final field
reading adds no mean electric price. This accounts
for the switch and field in the release convention.
The initial reservoirs, controllers, clocks and
record erasure have no price assigned here. Every
trial preserves the number of lowers, so adding a
common rest cost for a lower changes none of these
readings.

| Incoming field | Lower | Neutral | Lower with a placement after each comparison |
|---|---:|---:|---:|
| +3 | .78369968 | .5 | .5 |
| −3 | .53490962 | .5 | .5 |

The marked column is rounded. If one comparison
succeeds with probability q, repeated sharp placements
give (1−(1−2q)³³)/2. The neutral control has no
direction sensitivity. The marked control loses it at
the displayed precision. With at most 64 attempts per
leg contact, the chance of any timeout on one round
trip of length at most L = 13,952 is bounded by
2L(1−min p)⁶⁴. This is below 1.48 × 10⁻¹⁷ for this
exposure and 1.52 × 10⁻¹⁵ for the primary offers.
The simulated tallies use uncensored retries.

### Inference and uncertainty

For each polarity average the attempt counts over
outward and return trips. Call the population means
M₊, M₋. Put u = 1/p(+3), w = 1/p(−3). Then

    M₊ − M₋ = t(u−w)
    M₊ + M₋ = d(u+w).

The inference receives only the tally totals, two
calibration frequencies and the design bounds. Each
arrival requires geometrically many attempts. For k
contacts of one type and N deliveries, draw the
aggregate failures before kN successes with the
negative binomial law. Keep all kN successes too.
Use independent draws by direction and field.
This is sampling the sufficient totals directly.
No billions of individual journals were collected.

Use seed 20261216, N = 2³⁴ trips per bank, 2⁴⁶
independent calibration attempts per probability and
risk α = 10⁻¹⁰ per bound. For measured frequency P
use δ = √(log(2/α)/(2·2⁴⁶)) by Hoeffding. The
reciprocal error is at most δ/[P(P−δ)]. Require
P−δ ≥ p₀ = .45.

For one geometric count the second derivative of
the log moment generating function is r/(1−r)²
with r = (1−p)exp(λ). For |λ| ≤ p₀/4, one has
r ≤ (1−p)/(1−p/4) ≤ 1−p/2. Thus the centered log
moment is at most 2λ²/p₀². Sum over at most 2NL
independent counts and apply the exponential tail
bound in both directions. Each sample mean has
error at most

    e = √(8L log(2/α)/(2N)) / p₀

except with probability α. The optimizing λ is
e p₀²/(4L), within the stated range. For either
recovered integer divide 2e plus L times the sum
of the two reciprocal errors by the absolute
estimated denominator. The radii are below .116
for t and .022 for d. Require a unique integer
inside each interval, common length, permitted
parity and agreement with the unused fourth bank.
That fourth bank checks the sum, which has only
two possible values from C on a correctly marked
path. It is a weak test of direction by itself.

The largest residual is below .0072. The 45
deliveries, one deliberately corrupted path and
28 synthetic comparisons use 592 mean bounds
and two calibration bounds. Their union risk is
at most 5.94 × 10⁻⁸ under the independent trial
model. This does not cover mistakes in the wiring
or the controller. **Only the first 45 use actual
recorded edge lists.** For the 28 long and short
comparisons among the eight names, the program
inserts the predicted positive and negative counts
from d and n. These only test recoverability under
the prediction. A physical measurement on those
paths remains open.
