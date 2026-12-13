# Does the first charge response to a kick weigh the signal?

**No.** Both stationary profiles initially respond in the direction
of the kick. They have opposite [frequency curvatures](exchange.md).
The charge current connecting the two lines accounts for most of
that difference. The measured contribution from the partner alone
overshoots the magnitude of all four curvatures by more than .04
squared cells per sweep.

[Experiment](impulse.py) · [Charge reports](impulse.json) · [Independent replay](test_impulse.py) · [Reflection signs](test_spectrum.py) · [Commands](README.md#replay)

## Keep the prepared profile fixed

Use the [Level 4 path and exterior](README.md#what-changes-from-the-collision-experiment)
between 4174 and 175. Release `20261203-electric-seams-v1`,
seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`,
archive SHA-256
`bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`.
The simulated copies use the archived wiring and order. The
prepared signals use the same two profiles that both [recorded
openings](emission.md) populate.

At K = π repeat each rest profile over the 24 cells with lower
indices 76 through 123. Retain relative distances through 72
links and normalize. Before the inverse calendar conversion,
multiply the amplitude by exp(i h j) where j is the cell of the
negative charge relative to 4926. Supply h = ±.001 on separate
copies. The upper, the electric paths and the relative amplitudes
at fixed lower position are unchanged.

Each holder counts five continuing records per sweep. At each
stop through count 60 use the forward conversion and ask whether
the lower is at or to the right of **4925**, index 100. Write Rₙ
for this probability after n sweeps. The current in sweep n is
24(Rₙ−Rₙ₋₁). The factor removes the weight per prepared cell.
In the aligned basis the lower can move at most two sites per
sweep. The prepared cells cover the whole past of the cut during
these comparisons. The [independent calculation](test_impulse.py)
uses two-site exponentials on the repeated interior. Its current
agrees with the finite path within 5 × 10⁻⁹ for every tested
sweep, field, profile and kick sign.

Subtract the current for the negative kick from the current for
the positive kick and divide by .002. The following responses
are in squared cells per sweep with rounding and a 10⁻⁹ allowance
on each simulated probability giving less than .00010 total
error in each of the two kick columns.

| Field | Line | Sweep 1 | Sweep 12 | Curvature at rest, rounded |
| ---: | --- | ---: | ---: | ---: |
| −1 | First | .29241 | −.61823 | −17.385 |
| −1 | Second | .30495 | .45527 | 17.370 |
| 0 | First | .27048 | −1.60276 | −5.742 |
| 0 | Second | .30590 | 1.36226 | 5.609 |

With half the exchange rate and the same fields, labels, visits
and profile inputs, the first responses lie between .28 and .31.
The third sweep distinguishes the laws. Every registered response
exceeds .10 and every altered response lies below −.06. The
stops were compared after exploring both settings.

## Predict a different charge measurement

Use the [clock gap](emission.md#two-frequencies-and-a-weighing-from-that-same-opening)
δ = ω₂−ω₁ and the [charge pulse](exchange.md#what-the-holders-can-check)
probability p from the recorded lower at 4926. On separate
copies predict the squared magnitude of the off-diagonal current

    |J₁₂|² = p cos²(δ/4).

For the independent measurement return to the five cells of the
[charge passage comparison](README.md#two-terminal-measurements).
Keep the rest profiles v₁,v₂ at π. Launch the normalized sum
v₁ + z v₂ for z = 1, −1, i and −i. Measure 5(R₁−R₀) on each.
Take half the difference between the two real signs and half
the difference between the two imaginary signs. The sum of
their squares gives |J₁₂|² by polarization. All launches count.
The detectors use charge position alone.

| Field | Pulse probability p | Predicted squared current | Measured squared current |
| ---: | ---: | ---: | ---: |
| −1 | .19968359 to .19968429 | .19967704 to .19967774 | .19967733 to .19967746 |
| 0 | .19711617 to .19711682 | .19706016 to .19706080 | .19706042 to .19706054 |

Equating the pulse probability directly to the squared current
fails both comparisons. Use the original detector tolerances for
the clock and pulse, and 10⁻⁹ per charge probability. At rest
each trial is within 10⁻⁸ of its isolated unit vector. For an
operator of norm at most one the change in a matrix element is
at most twice this, hence at most four times this in squared
magnitude. The extra 5 × 10⁻⁸ allowance on each square includes
normalizing the trials with mutual overlap below 10⁻¹¹.
This is a comparison of different instruments on the same
specified simulator.

## Why the quarter angle enters

At rest reflect both positions about the even holder. Reflection
T preserves the electric price of the lower on the continued
interior and conjugates the even turn A to the odd turn B.
The unitary H = TA squares to V = BA at π. Each simple line
of V therefore has a half-sweep eigenvalue η with η² = exp(−iω).
At π the reflection of a folded amplitude at lower parity x and
separation r takes the entry at (x,−r) times (−1)ˣ. Applying A
and this reflection to the two trials bounds the real parts of
their H expectations below −.83 and above .83 respectively.
The trial errors preserve these signs. Thus the square roots
take opposite signs on the measured branch.

For D = (−1)ˣ on the lower the current operator satisfies

    J = i V† ∂V/∂K = (V† D V − A† D A)/2.

Only the odd turn crosses a cell boundary. The lower's parity
changes from odd to even for a right crossing and from even to
odd for a left crossing. Differentiating those two hopping phases
gives the identity including interference. Since T commutes with
D, the second term uses H in place of A. With r = conjugate(η₁)η₂
the current matrix element is (r²−r)D₁₂/2. Its squared multiplier
is (1−Re r)/2 by the [unit-circle identity](Reading.lean). The
opposite signs give r = −exp(−iδ/2), which proves the prediction.

## How much curvature comes from the partner?

The frequency slope on a moving eigenline is ⟨v,Jv⟩. A sudden
kick holds v fixed in the first sweep. It probes the change of
J alone. Following the eigenline also differentiates v. For
eigenvalues λⱼ and λₖ of V, the k component of ∂vⱼ/∂K is

    −i λₖ Jₖⱼ / (λⱼ − λₖ).

This follows by projecting the differentiated eigenvalue equation
on the other line and using V′ = −i V J. Taking both terms from
differentiating the expectation gives the partner contribution
cot((ωⱼ−ωₖ)/2) |Jₖⱼ|². Its magnitude is **17.42860 to 17.42975**
for f = −1 and **5.84240 to 5.84253** for f = 0. The sign is
negative on the first line and positive on the second.

The residual includes the change of J and couplings outside the
two lines. A two-line approximation alone fails. The measured
inertia belongs to the dispersion on this guide. A common energy
per stock cancels in every reading, and a field-independent
electron mass does not follow.
