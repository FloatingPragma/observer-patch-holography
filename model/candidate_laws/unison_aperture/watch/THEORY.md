# A second clock from two directed flows

The [Aperture charge](../THEORY.md) already carries a
phase. Its rule uses a fringe difference and a projection
onto an antisymmetric pair. Can a different mechanism
keep time on the same journey? The construction here
uses linear exchange between two carried vectors. It
gets neither the earlier phase nor a mass or a time
dilation factor. The final law remains open.

## 1 · Substrate

### Which measurements drive the meter?

A piece of service has duration t and signed transfer x
in the current orientation. Its two flows are (t+x)/2
and (t−x)/2. Normalize each incoming row of the signal
matrix A to unit length. Multiply the first normalized
row by √(t+x) and the other by √(t−x). Write V for the
result. The comparison matrix K = V V† records twice
the two flows on its diagonal. Its other entries are
the complex overlap of those two outputs. Balanced
comparisons with two relative phases give its real
and imaginary parts.

The [probe](bridge.py) has a direct vector s and a
dual vector r. Start s with the first column of the
new signal and r with i times the second column in
reverse order. The source matrix is diagonal and real
at this point. A unitary turn or row exchange on the
signal acts on both vectors. When the signal receives
a positive amplitude gain D, apply √D to s and its
inverse to r, once before the comparison and once
after. At a wait use the identity gain. In between
those two operations apply the exponential of

    X = [     0         K  ]
        [ −adj(K)       0  ],    adj(K) = Tr(K) I − K.

The duration is already included in K. The exponential
is a single finite map on the two vectors. A [parallel
control](law.py) removes the off-diagonal entries of K
only. It gets the same signal, turns, gains and flows.
Neither meter feeds back into the repair or controller.
The comparison and energy supply of these passive
instruments are choices of apparatus.

### Why use the adjugate?

Here is a restricted way to select the exchange. Require
off-diagonal blocks F(K) and −G(K) homogeneous of degree
one for positive scale. Suppose a change of amplitudes
by any invertible C with |det C| = 1 acts as

    K ↦ C K C†,    s ↦ C s,    r ↦ (C†)⁻¹ r.

Demand that applying the exchange generator before
this change give the same result as applying it after.
At K = I both blocks then commute with every unitary.
Commuting with all diagonal phases makes each block
diagonal. Commuting also with the interchange makes it
scalar. For positive definite K write K = u C C† with
u = √det K. The two transformation rules now force

    F(K) = a K,    G(K) = b u² K⁻¹ = b adj(K).

For positive real a,b the relative vector scale and
one frequency unit bring them both to one. The probe
uses these settings. This argument assumes the changes
of comparison basis above, linear exchange between the
two vectors and homogeneity. It does not derive these
choices from the repair axioms. Unitary changes alone
would also allow blocks proportional to Tr(K) I.

## 2a · Observer measurements and effective quantum fields

### What phase follows without programming a rate?

Let a and b now be the incoming row powers. Write the
positive amplitude gain as D = diag(d,1/d) and put
H = √D A. The powers in H are a d and b/d. The
[transport identities](../THEORY.md) imply

    (t+x)/(t−x) = (a+a d²)/(b+b/d²) = a d²/b.

Thus the two output powers in V are proportional to
those in H. The gain is real and preserves the row
directions. With L = √(t²−x²), B = 2√(a b), this yields

    K = (2 L/B) H H†.

Write e for the first coordinate vector and c = |det A|.
At birth s = A e and r = i c (A†)⁻¹ e. Carrying these
vectors through any turn and the first half gain replaces
A by H and preserves c. The two identities

    K r = i (2 c L/B) s,
    −adj(K) s = i (2 c L/B) r

follow by multiplication, since |det H| = c. Both
vectors acquire the same phase under the exponential.
The second half gain takes them into the same relation
with the outgoing signal. Induction therefore gives

    s = exp(i θ) A e,     Δθ = M L/B,     M = 2 c.

Each comparison adds its own increment, including at a
crossing or a reversal. The code evolves the vectors.
It does not evaluate this expression for the angle.
The result holds for nonsingular charges and the
admitted pieces of the repair. The linear generator
need not preserve the ordinary norm of arbitrary
meter inputs. This is a comparator, with no assertion
of a free quantum field.

The tap records both quadratures of

    2 (A e)† s / (‖A e‖² + ‖s‖²).

For the coupled meter this equals exp(i θ). The two
homes receive sums for each contact. They can read
a single phase at either end of a flight when just one
charge occupies that contact. Over one service the sum
of the positive increments is at most one radian
because M ≤ B and L ≤ t. The earlier clock advances
in the opposite direction by a magnitude Δφ at most
a quarter radian. Its [fringe rule](../THEORY.md) gives

    Δφ = M² L/(2 B),     2 Δφ/Δθ = M.

This is why a charge can be weighed from two clock
advances while still moving. No transverse analyzer,
power or fine timer enters the quotient. The units
matter. Changing the couplings of the clocks changes
the conversion to weight. A constant ratio alone
would not establish the inertia of the charge.
The [next transfer test](README.md) compares it with
the response to an electric drive.

## 2b · Emergent consensus universe

An aligned hold supplies a rate measurement for each
instrument on that individual charge. Dividing each
later advance by its own held advance cancels constant
instrument gains on the resolved phase branches.
The two ratios must agree. Their common value measures
elapsed time relative to that hold. The comparison
also works at an axial hold, where the residual
transverse response can slow both clocks together.

The matrix K has determinant (Δθ)². This gives a
finite interval built from two powers and a complex
overlap. Counting its four real entries does not
give three spatial bearings or a shared geometry.
Both clocks use the same local service, arm comparisons
and motion. Agreement tests these two mechanisms.
It leaves the behavior of clocks made of other matter
open. A common sign change of the signal and its
probes also preserves the taps. Neither the spin of
the charge nor its exchange statistics follow.
