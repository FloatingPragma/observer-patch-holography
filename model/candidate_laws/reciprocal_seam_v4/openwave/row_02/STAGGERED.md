# One sharp negative release gives a gap and an inertia

**Holder 40 can infer both quantities from two return frequencies.**
Ten later returns and a separate travel measurement agree with the
prediction. No phase pulse, stationary launch or measurement during
flight enters these trials. Changing the electric preparation on the
same path with the same four singles nearly triples both quantities.

[Full count banks and exterior](staggered.json) · [Reader](staggered.py) · [Independent checks](test_staggered.py) · [Priority proof](GUIDE.md) · [Field work on other contacts](../influence/ELECTRIC.md)

| Alternating references | Half the nearest gap, radians per sweep | Kinetic inertia, sweeps per squared cell | Probability of reaching the first eight sites at sweep 5 |
| --- | ---: | ---: | ---: |
| −1, −2 | .0642784 to .0642886 | .1284770 to .1284974 | .534854 |
| 0, −3 | .1926240 to .1926276 | .3831013 to .3831085 | .431091 |

The gap is the minimum phase separation of the two branches of the
**interior transfer rule**. The inertia comes from its curvature at
that separation. The finite path tests the rule on the windows below.
We have no observation of an infinite periodic medium. Both branches
carry the same negative report. The gap does not compare a vacuum
with a created particle.

## Who reports what?

Use the [Level 1 contacts](../../source.py) from release
`20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
Enrol the following tree on a fresh replica, in the recorded priority
order. The list gives positions from left to right.

    0 4 7 6 9 37 78 79 76 58 41 43 40 44 48 52 55 53 73 75 74 33 35 32 14

Leave one positive colour each at 1, 2 and 3. Start the negative
lower at 40, index 12. The other path sites are vacant. On contact j
oriented right, the left reading is fⱼ + 3 [j < x] for lower index x.
The right reading is its negative. Alternate f and −3−f starting
with f at j = 0. Route the remaining divergence on a fixed forest
outside the active path. The reader checks the opposite contacts and
exact charge balance on all 25 placements. The supplied exterior may
carry circulation. No claim is made that the primary repair selects
these backgrounds.

Each holder counts its own continuing reports after release. One
sweep takes six such counts including waits. On separate copies 40
asks if it holds the lower again. The first eight holders also ask
whether any of them holds it at count 30. Include all misses. They
find .534854 and .431091, inside .53472 to .53499 and .43100 to
.43118 predicted solely from 40's first two stops and the order.

## From sharp returns to the transfer rule

The price alternates between a constant at even indices and that
constant plus d = (6f+9)/108 at odd ones. Write g = π/4,
w = √(g²+d²/4), p = (g sin(w)/w)² and θ = arg(cos w + i d sin(w)/(2w)).
Factoring each rotation as in the [return proof](GUIDE.md) leaves
diagonal √(1−p) and off-diagonal i√p. Each interior site pays two
active and four idle visits. The active diagonal costs are g+d/2−θ
at even sites and g+d/2+θ at odd ones. Thus up to a common phase
and a diagonal basis change the complete sweep is the ordered
rotations followed by phases +β at even sites and −β at odd ones,

    β = 2d + 2θ.

For home returns move the contacts to alternating order. A
return in n sweeps has 2n alternating layers and can reach at most
n links from home. The two ends are 12 links away.
If first reached after 12 layers of a 24-layer return, a path must
reverse immediately on the same contact. That contact is inactive
in the next layer. Equivalently a history visiting an end needs the
end contact twice, with a wait in between. The end correction first
affects the return at sweep 13. The full finite-sector computation
tests this boundary explicitly. For the eight-holder travel reading
keep the actual order. Through five sweeps its support lies between
indices 3 and 22.

Write A = 1−p, B = 2pA. The first and second probabilities are

    r₁ = A²,    r₂ = |A² exp(2iβ) − B|².

The two round trips each have amplitude −pA. Taking √r₁ gives A,
then (r₁²+B²−r₂)/(2r₁ B) gives cos(2β). Use the representative
0 ≤ β ≤ π/2. Adding π gives a scalar. Reversing the sign gives
complex conjugation with a sign change on every odd site, preserving
sharp probabilities in the interior. None of g, d or θ is an input
to this inversion.

For spatial phase K per two-link cell the two rotations are

    [[√A, i√p], [i√p, √A]],
    [[√A, i√p exp(−iK)], [i√p exp(iK), √A]].

Multiply in time order and apply the diagonal phases. The determinant
is one and half the trace is q = A cos β − p cos(K−β). The eigenphases
are ±ω where cos ω = q. For a sharp start at an even site the return
amplitude is the mean over K of

    cos(nω) + i A sin β sin(nω)/sin ω.

The remaining term in the diagonal is odd in K−β. The reader uses
the recurrence with initial values 1 and q+i A sin β. Its degree
through sweep 12 is at most 12, so 32 equally spaced phases integrate
it exactly. The tests independently multiply the two matrices and
compare with the native tree, including the electric writes.

## What the end observer contributes

One contact is missing at each end. Both ends are even. The extra
phase is γ = g+d/2−θ. Move the lower to holder 0 with all reciprocal
writes on another copy. Its two-sweep return probability is

    |A exp(i(2β+γ)) − p√A|².

This fixes cos(2β+γ). Keep both signs of the angle after fixing the
interior representative. Launch again from 40. At sweep 11 holder 0
finds .226967 or .076823 in the two backgrounds. The competing signs
predict .19544 to .19682 or .04749 to .04819. The surviving sign
predicts the returns at 40 at sweeps 13 and 20. Both tests pass.
At 20 the measured probabilities are .037430 and .043346. Reversing
all slopes together by substituting −3−f for f preserves the twelve
home returns but changes the reading at 0 at sweep 11 by over .06 on
both preparations.

## The physical test

Write k for phase relative to the closest approach. Then
cos ω = A cos β + p cos k. The nearest separation is 2δ where
δ = acos(A cos β+p). Differentiating twice gives

    ω(k) = δ + k²/(2m) + O(k⁴),    m = sin δ/p.

This defines the kinetic inertia for the stated cell and clock.
If δ were a rest energy with this inertia, their ratio would require
a squared speed δp/sin δ. The intervals are .5003106 to .5003113 and
.5028013 to .5028021. **No single conversion works for both.**
Even on one preparation the squared group velocity of either branch
is p² sin² k/(1−q²) ≤ p, by convexity of the square applied to
q = A cos β + p cos k. The required ratio exceeds p. Thus using a
group speed of these modes as that conversion fails. A separate
signal and a different time or length calibration need their own test.

There is also a limit on exact square-root action. Suppose on an
open interval a branch, up to sign and any additive constant b, had
the massive action √(M²+c²k²) with M,c positive. Taking cosines would
give cos(√(M²+c²k²)−b) = A cos β + p cos k, allowing an overall sign
on the right for the other phase convention. Both sides are real
analytic on the real axis, so equality on the interval implies
equality everywhere. The left has zero mean on [0,T] as T grows,
since it differs from cos(ck−b) by a term tending to zero. The right
has nonzero limiting mean. This rules out that exact action on this
transfer rule. Its quadratic approximation remains valid.

## Uncertainty and controls

Use the [binary count bound](GUIDE.md#precision-and-scope) with
2⁴⁶ simulated trials per bank and simultaneous 99% coverage within
this experiment. Propagate both endpoints through the two cosines,
including the maximum of p(1−p) at 1/2 if needed. The gap increases
with β and decreases with p. Both sin δ and δ/sin δ increase here.
Bound the predicted probabilities by the sweep count times the sum
of the widths of all rotation and phase angles per sweep, with 10⁻¹⁰
extra for rounding. A rotation angle is asin(√p). Use two layers for
the interior return, 24 individual rotations for travel and the full
finite tree, adding the uncertainty in γ at the ends. Halving g alone
with charge, order and symmetry unchanged takes both first returns
above .72. A price common to each lower still cancels.
