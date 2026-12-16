# What can an observer infer without the storage phase?

[Readings](README.md) · [Wait](shutter.py) · [Second measurement](history.py) ·
[Tests](test_paid_path.py) · [Scalar checks](PaidPath.lean)

## 2a · What enters the instrument?

At each home use the [registered paired chart](../README.md)
and [four-visit path](PATH.md). Fix a normalized constant
column S on rail B, tag zero for training. In the first
experiment fill the negative band of the uniform reference
and add S. Occupation of S is certain at release. The detector
can address a specified tag. It reversibly rotates S to a
specified seat, reads its binary occupation and rotates back.
Use a projective instrument retaining the entire unobserved
subspace for each outcome. The second experiment needs this
update as well as the probabilities.

Let K exchange S with the packet e at a single paired report
on the same rail and tag. Use the reflection normal to S−e.
Write Γ = diag(I,−I) on A,B. With Q from the calibrated
[directional release](../MOTION.md), set

    h₀ = [ 0   Q† ]       R = exp(−i h₀)
         [ Q   0  ]       Γ R Γ = R†.

The commands for K and R require no input splitting. Load
the wires, wait t matched local counts, unload and compare
the two choices of second release. Count from the completed
change of reserve prices until their restoration on that
home's clock. Pair those two switch records and the specified
release commands between homes. Compilation depth never
enters t. Removing the phase common to all seats gives

    D = c I + i s Γ,     c = cos(mt),   s = sin(mt)
    m = (price B − price A)/2
    U_F = K R  D R K = c V + i s Γ
    U_B = K R† D R K = c I + i s Γ V,     V = K R² K.

Here m uses the [two switch differences](PATH.md) in the
forward simulator only. Swapping the rails on both sides
of the same positive wait implements D† up to common phase.
All other inverses follow from the compiled unitary commands.

## What changes when the other charges move?

Let P be the incoming one-body occupation matrix. PS = S.
For either setting the first miss probability is

    p = ⟨U†S, (I−P) U†S⟩.

Set w = V†S. The return b = ⟨S,w⟩ is real since Γ V Γ = V†
and ΓS = −S. The part along S drops out. With
F = ⟨w,(I−P)w⟩ the two probabilities are F c² and F s².
The full filled calculation uses

    v = w−b S,   h = h₀ − m Γ,
    F = ‖v‖² − ⟨v,(I−sign h)v⟩/2.

At the first report the blocked weight is .457754, the
squared return .050986 and F = .491260. The second report
gives .473162, .018308 and .508530. Assuming a vacant
background changes the first readings. Their ratio requires
matched preparation across the two releases.

## Can one remove that preparation dependence?

After measuring S, undo the entire release on the same
copy, then read S again. In the incoming basis the first
presence projector is n_z for z = U†S. The second is n_S.
Let ψ be an input with n_S ψ = ψ. Write z = a S + r with
r perpendicular to S. In the ordered exterior representation
of the paid path, n_z creates in z after removing in z.
In the part missing S after the second question, only
removing in S and creating in r survives. Hence

    ‖(1−n_S)n_z ψ‖² = |a|² (‖r‖² − ⟨r,P r⟩) = |a|² p.

The first equality uses the vacancy left in S and the
identity between adding in r and removing in r, whose
squared norms sum to ‖r‖². This identity follows by using
normalized r as one of the ordered seats and splitting
the word by its occupation. For r = 0 both sides vanish.
Replacing n_z by 1−n_z negates that projected vector.
The same reasoning applies to a purification of a mixed
input. With A = |a|² the complete joint table is

| First reading | Second missing | Second present |
| --- | ---: | ---: |
| Missing | pA | p(1−A) |
| Present | pA | 1−p−pA |

Thus presence **given a first miss** measures 1−A. It is
independent of every other occupation, even with correlations.
This requires a resolved first miss and a repeatable inverse.
The two return amplitudes have squared moduli b²c²+s² and
c²+b²s². The conditional presence rates are consequently

    (1−b²)c²   and   (1−b²)s².

The first scan needed the same F. Here even different
spectator preparations give the same conditional rates
provided S starts occupied at each release. The direct
eight-seat test loads all five lowers, applies the actual
terminal phases to each of 56 words, projects, reverses
and projects again. It checks all four probabilities and
repeats with unrelated coherent spectators. Inserting a
fresh unmeasured outgoing copy before reversal makes the
second presence certain. All first answers remain tied.
This is a finite test of the [record update](../../../../../../openwave/rest_reference/observer_match.md)
on one instrument.

## 2b · From counts to the other home

For either pair of measured rates x,y take

    arctan √(y/x) / t.

Use the positive short branch. The allowed uniform terminal
settings p from zero through three bound |m| by 9/108 at
the first count. The first interval has to place eight
times its upper endpoint below π/2. Intersect the two
intervals. Bounds use the smaller numerator with the
larger denominator and conversely. Reject an unresolved
reading, inconsistent intervals or a branch ambiguity.
The sign and a common addition to all prices are invisible.

On the opposite tag at report 1631 use only the forward
zero-wait rate as the prefactor. Multiply by cos² or sin²
at eleven times the inferred endpoints, checking the same
branch. Test each home against its own predicted interval
and sampling allowance. The switching error control adds
.006 to the half angle only at the reserved stop. The
alternative history reuses the first counts and replaces
the post-measurement input to reversal.

Each frequency uses 2³⁸ simulated trials. At risk .0001
the two-sided Hoeffding radius is .000004245 rounded up.
For conditional presence, condition on the actual number
n of first misses and use √(log(20000)/(2n)). At n = 0
the comparison fails. This matters at one reversed count
where the joint event is too rare for a useful ratio of
unconditional Hoeffding intervals. The conditional bound
uses the binomial law given n and holds after averaging
over n. Per home allow twelve neutral calibration rates,
54 mixer cells, twelve first-miss rates, 32 history cells
and seven conditional rates. A union bound gives risk
at most .0234 for both homes together under the stated
sampling law. This excludes apparatus systematics.

Use [the propagation bounds](../MOTION.md) with W ≤ 1.18
and |m| ≥ .025 for the filled calculation. Since
h² = h₀² + m² I, approximate (x+m²)⁻¹ᐟ² on [0,W²] at
1024 Chebyshev nodes. On the ellipse of parameter 1.036
the real part of x exceeds −.00045. The modulus of the
reciprocal root is below 76. Summing the folded tail gives
at most 4·76·1.036⁻¹⁰²³/.036 < 2 × 10⁻¹². Each neutral
release uses 20 Taylor terms beyond the identity, with
remainder at most 1.18²¹/21! in norm. Add 2 × 10⁻⁸ to
each shutter rate allowance for numerical error. This
includes a working floating-point allowance checked on
the small system. It is not a certified roundoff bound.
