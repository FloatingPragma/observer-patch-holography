# Can one launch give a decisive reading after a quiet flight?

**Yes, if a group of receivers can pool a single comparison
coherently.** No receiver needs to interact with the field during
flight. On the two groups below an outcome can certify the launch
on the first affected comparison, at 2 or 3 free advances. Both
the sender and the field keep their undisturbed records up to
that comparison. Most live trials give no such outcome.

| Group including | Face pairs collected | First possible record | Live probability of a decisive outcome, all five other transfers unknown |
|---|---:|---:|---:|
| Near 1597173411 on 51 | 24 | 2 | 3.73803 to 3.73804 × 10⁻⁶ |
| Far 1597173328 on 1 | 19 | 3 | 2.14716 to 2.14717 × 10⁻¹³ |

The counts date the intercepted data. A decision made after pooling
has an additional delay. The coherent memory and joint test are
extra apparatus. The records are predictions on the surveyed
aperture. They do not establish an operational clock in seconds.

[Classical pooling and a smaller coherent test](POOL.md) · [Integer certificate](read.py) · [All receivers and bounds](record.json)
· [Controls](test_quiet.py) · [Single-site arrival](../../../../../record_ball/recovery/vacuum/ray/first/README.md)
· [Earlier active meter](../flight/README.md)

## Who listens

Use [formation 30004791520251](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r3000&id=30004791520251)
with the same 27-face chart, c5 ground, known initial central offsets
and sharp transfers as the [free pulse test](../../../../../record_ball/recovery/vacuum/ray/README.md).
The release is `20261203-electric-seams-v1`, run `level202-r3000`,
manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The two groups run on separate preparations. The source is the
−3 transfer on 71 from 1597173417 to 1597173422. A blank omits
that transfer. The five other transfers can be present or absent
at the same release. No common probability distribution is needed.

Let C be signed link by face incidence and G = CᵀC. The component
meeting 71 has 26 faces. Take the two incident faces as layer zero
and step across shared edges. For count n take every face in
layers n−1 and beyond as S. Call the omitted faces of the component
H. On each f in S take one electric link j bordering **only** f.
Exclude all six source links. Select an endpoint with no incident
link closer than n steps to 71 in the graph of links sharing a
face. Each receipt lists the face, link and owner, in that order.

Each owner supplies one pair of quadratures, the electric reading
times Cⱼf and the incident magnetic flux. Write these as q_f and
p_f after subtracting known baseline constants. The different pairs
commute, and [q_f,p_f] = 18i. This uses an entire oscillator from
each owner. Copying two classical numbers would lose this capability.

Between launch and capture use only the free updates. For current
vector J the mean shifts obey

    p′ = p − (Gq + CᵀJ)/3,      q′ = q + p′/3,      q₀ = p₀ = 0.

Indeed the electric change is J+Cq. At the chosen links the direct
J term vanishes. For the switch on 71 the changes on S vanish until
n. At n the first p shift equals three times the q shift. The lead
electric changes in published orientation are −1/27 and +1/243.
The covariance is common. Thus no earlier decision in these
undriven groups can depend on the transfer. The calculation applies
to each selected group as a whole, with overlapping membership.

## Why an exact absence can be measured

On this chart put

    W = √(G−G²/36),     Z = G/6 + iW.

The ground of each normal mode has centred momentum p−Gq/6 and
position variance 9/W in the mode basis. Equivalently p−Zq
annihilates the ground. This is the same ground and bracket as
the [single-site test](../../../../../record_ball/recovery/vacuum/ray/first/README.md#one-receiver-can-hear-exactly-25-frequencies).
For a complex column u on S require

    Z_HS u = 0.

Then L(u) = uᵀ(p_S−Z_SS q_S) is already a full annihilator using
the available observations alone. Its commutator with its adjoint
is 36 u†W_SS u. Divide by the square root for a normalized
oscillator. The blank with no other launches is exactly its vacuum.
A displaced preparation is a coherent vector on this oscillator,
with displacement

    uᵀs / √(36 u†W_SS u),       s = Δp_S − Z_SS Δq_S.

To stay dark also on competing launches, append the equations
sᵀu = 0 for each specified other transfer **at every count from
launch through n**. Compute these from the incidence and the current
options. With all five allowed the dimensions of the solution
spaces are 16 and 4. The instrument needs no knowledge of which
other transfers occurred. The test can check all these vacuum
modes at once in an orthonormal basis. No angle or predicted
arrival amplitude is required as an input to the detector.

Specifically, write B for the stacked constraints and s for the
shift from 71 at n. The total coherent occupation in an orthonormal
basis of the allowed modes is

    b = max_{Bu=0} |sᵀu|² / (36 u†W_SS u).

This is the squared norm of the displacement in the selected
subspace, by Cauchy–Schwarz. A yes means any nonvacuum outcome,
of probability 1−exp(−b). The maximization just evaluates the
fixed joint measurement. One matched oscillator with the maximizing
coefficients gives the same probability for this source. No
optimality over other instruments or smallest number of listeners
is assumed. One time sample is sufficient.

| Other transfers to cancel | Near | Far |
|---|---:|---:|
| None, others parked | 4.50406 × 10⁻⁶ | 1.95067 × 10⁻¹⁰ |
| 114 and 130 | 3.89736 × 10⁻⁶ | 5.75910 × 10⁻¹¹ |
| All five | 3.73803 × 10⁻⁶ | 2.14716 × 10⁻¹³ |

The parked case also needs a known central calibration. Unknown
offsets, added noise or a detector that loses coherence can spoil
darkness. The tests recompute the outcomes by stepping electric
and magnetic readings directly, checking every admitted launch word
including the blank. An extra step on a blank with 114 alone can
trigger the last instrument. For this reason the all-five promise
ends at n. The probability bounds describe exact apparatus.
A finite null sample would give only a bound on false positives.

## Which source records stay unchanged

Two implementations have different timing implications.

1. **Capture once.** At n swap the selected canonical pairs into
   separate independent memories, carry them together and then
   make the joint comparison. This requires full coherent transfers
   and a shared capture schedule, for example one comparison per
   continuing record with a common release. Until capture the
   trajectory is the free one. The swaps themselves commute with
   the source electric reading and both its magnetic readings.
   To see what happens afterwards, replace the exported pairs by
   ones with zero means. Subtract the source mean in the run with
   no transfer on 71 from the mean with the transfer. Compared with
   free propagation this difference on 71 changes first by −4/243
   one advance after Near capture and by −1/2187 two advances after
   Far capture. This control distinguishes a quiet flight from a
   measurement invisible at all future dates.
2. **Watch for an event.** If the group can perform the joint
   vacuum projection at each comparison, use its two orthogonal
   projections as the measurement operations. On every earlier
   comparison the field lies entirely in the pass subspace. Hence
   the comparison leaves the **whole** evolving preparation
   unchanged, including all source comparisons available in an
   undisturbed trial. The first alarm on a live launch is possible
   at n. With the other five parked the blank remains dark for
   arbitrarily many comparisons, so the receiver needs no launch
   date. A late click alone cannot tell how long an earlier live
   launch went unheard. When other transfers are allowed, restrict
   the claim to the stated interval. A joint projection at every
   step is a stronger physical assumption than post-flight pooling.
   Neither the instantaneous operation nor an automatic trigger
   has been derived from the booked local gates.

The [linear reaction proof](../flight/README.md#how-the-couplings-work-and-what-they-cost)
assumes one electric history and coherent phase taps before launch.
Here extra observers supply simultaneous conjugate coordinates.
A vacuum test needs no cancelling drive at the source. The cost
is probabilistic detection. At any one terminal comparison all
the available shifts are finite displacements of a common set
of canonical oscillators. Displacing the global ground on S alone
reproduces those local statistics. The two representing vectors
have positive overlap. No decision on S can distinguish them with
certainty. The earlier count of 49 for a perfect decision from
a **single receiver's history** is unaffected.

On a yes the [two-colour return](../../pair/README.md#when-could-a-return-by-itself-certify-the-launch)
can use the nonvacuum projection twice. Each logical order then
sees that projection once and the conditional pair returns coherently.
Implementing those two controlled tests is another apparatus choice.
The selected branch still needs communication to observer 0.
Neither the joint click nor that later return identifies an
uninterrupted radial light path to a stationary mark.

## Checking the bounds

The script proposes W by diagonalization and rounds it to a grid
of 10⁻⁸². Integer checks give a symmetric approximation W₀ with
Gershgorin lower bound above one and squared residual below 10⁻⁷⁹
in maximum absolute row sum. The spectral norm of the residual is
no larger by symmetry. Integrating
exp(−tW₀)(W₀²−W²)exp(−tW) from zero to infinity gives W₀−W,
so the same bound applies to every entry.

Use the Hermitian system with block rows (W_SS,B†) and (B,0),
right side (conjugate s,0). Its first solution block u gives
36b = sᵀu. The code uses the real form M of the system built
from W₀. Dimension is at most 80. The scaled integers check
a proposed inverse Y with row norm below 10¹⁶ and residual
‖MY−I‖ below 10⁻⁵⁴. The shifts have entries bounded by 10.
Varying W within its enclosure changes either input by less than
10⁻⁷⁴ in row norm. The residual stays below 2 × 10⁻⁵⁴, which
bounds the exact inverse error by 3 × 10⁻³⁸ using the geometric
series. The resulting error in b is below 10⁻³⁰. Alternating
exponential bounds of degrees three and four give the integer
intervals in the receipt.

Run from the research repository root.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization.pulse.returns.quiet
d=$(printf %s "$m" | tr . /)
.venv/bin/python -B -m "$m.read" | cmp - "$d/record.json"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
~~~
