# What if ordinary circuit motion gives the two-turn sign?

**A spinless control gives a dark sum port at both charged
contacts.** The two arms have identical final electric
writes. A common closing operation can restore the field.
The cost of each turn, tested before closing on separate
copies, distinguishes this control. A second control with
a two-state label can even pass the work test while leaving
the label's spatial interpretation unresolved.

[Design](TURN_PLAN.md) · [Calculation](turns.py) ·
[Tests](test_turns.py) · [Charged lines and price gap](README.md)

## Two local circuits on the same input

At 1207 use the two faces 405 and 415 incident to the
1207–1204 contact. At 1197 use 413 and 414 by 1197–1189.
Use the [same Level 4 carrier and field](README.md#what-do-the-receivers-do).
Each face is a directed six-link circuit. Both possible
positions of the tested charge are on it. The other
charge occupies neither face in that test.

Book six full exchanges, starting at the occupied position.
For a superposition, control the start on the position
and uncompute this control at the end. Each component
returns its charge and leaves exactly the circulation
j C_f in its electric readings, with j = 3 for the lower
and −3 for the dual. Take the intervening field evolution
to be suspended during this booked comparison. These
bookings and the following phase pulses are separate
apparatus settings. An uncontrolled intervening wait
would require a new prediction.

Call the first circulation A. For B take the second
circulation and a phase exp(iγEᵢ) on a link in the
first face alone. The phase links are 1172–1204 and
1189–1210 respectively. Choose γ by γ j Cᵢf = π.
The two histories give the same total circulation. The
phase link reads the first write in just one order.
The sum probability is (1+cos(γ j Cᵢf))/2. It is zero
at the chosen setting, one half at half strength and
one with no phase. These statements hold on every
initial electric amplitude. Appending the inverse of
one complete order on both paths returns every field
and charge, up to the same relative sign.

The pulse is deliberately set to imitate the sign.
Removing the second winding leaves the comparison intact.
Even the first write can be made without moving a charge,
by exp(−i j Φ_f/κ) on the face. The commutator
[Eᵢ,Φ_f] = iκ Cᵢf fixes the same change.

## Why separate price readings help

Compare each operation and its inverse on fresh copies,
averaging the price changes. Each net shift is independent
of the position word. The phase link is off the active
contact, so the exchange price is unchanged. For electric
shift e and normalized flux shift p, the even price is

    χ [eᵀ W(K) (e−Bp) + pᵀ W(BᵀB) p],

with the B in this formula the [field incidence](SPECTRUM.md)
and K = BBᵀ. The phase pulse shifts p by
γ Bᵀeᵢ/(2χ) for unit link eᵢ. The linear terms involving
the incident field cancel between orientations. This
explains why the test works on the charged line as well
as on a calibrated blank.

| Root | First winding | Second with phase | Phase alone |
| --- | ---: | ---: | ---: |
| 1207 | .574008 | 8.177129 | 7.601182 |
| 1197 | .574590 | 8.178913 | 7.602119 |

For 0 ≤ λ ≤ 4/3 the integral of
1/(1−λt(1−t)) from zero to one gives W(λ) = θ/sin θ.
Completing the square gives the arctangent θ/2. Expand
in powers of λ. Successive coefficients have ratio
(n+1)/(2(2n+3)) from the integral of tⁿ(1−t)ⁿ.
The remainder after 32 terms is at most 1.5 × 3⁻³²
times the unweighted positive quadratic. An independent
quadrature over the resolvent and direct link histories
check the values.

More generally, on the same sector take any two pure
transverse oscillator displacements α and β acting
independently of the word. The commutator phase modulo
2π is twice the imaginary part of their scalar product,
up to sign, by the scalar commutator of the two linear
generators. An exact dark sum requires

    π ≤ 2 |Im⟨α,β⟩| ≤ ‖α‖² + ‖β‖².

The even prices sum to at least π/20 since every
oscillator frequency exceeds 1/20. A single soft mode
with two equal displacements in orthogonal quadratures
saturates the corresponding bound with its own frequency.
A sum-port probability at most ε permits replacing π by
2 acos √ε under unit visibility. This test assumes
independent path phases have been calibrated and there
is no joint phase inserted by the controller.

## Can adding more positions give a spin doublet?

Consider a finite connected set of position words with
one scalar amplitude per word at fixed oscillator coordinates.
Allow a finite number of positive-frequency oscillators.
In each word use their usual number operator with positive
weights, a constant and a real displacement. Let every
off-diagonal term be a negative real rate times translation
of oscillator coordinates, with the adjoint on reversal.
This includes the [common action on the contacts](SPECTRUM.md)
after the chosen real mode rotation. It also permits
circulation around faces with phase-free writes.

Within these assumptions the ground ray is unique.
Here is a direct argument. In real oscillator coordinates
the kernel of exp(−s b†b) for s positive is

    exp(s/2) exp(−((x²+y²) cosh s−2xy)/(2 sinh s)) / √(2π sinh s).

Differentiating gives the heat equation for
(−∂²+x²−1)/2 and the small-s Gaussian tends to the
identity. The kernel is strictly positive. Products,
translations and a constant price preserve this sign.
In the ordered integral expansion of exp(−tH) in the
bounded off-diagonal terms, every hop has a positive
coefficient. Between any two words some finite path
exists. Its term at strictly positive intervening times
connects any two nonzero nonnegative inputs with positive
overlap. The series converges in operator norm by the
exponential bound on the hopping terms.

Compact resolvent gives a ground vector which can be
chosen real. If it changed sign, replacing it by its
absolute value would strictly increase its expectation
of exp(−tH) by the positive overlap of the two parts.
This exceeds the largest eigenvalue, a contradiction.
Applying the positive evolution shows that the vector
is strictly positive almost everywhere. A second real
ground vector orthogonal to it would have to change
sign. The argument applies within each connected
sector. It gives no size-uniform gap and makes no claim
about signs, internal multiplets or a thermodynamic limit
outside this class.

## A minimal change that still leaves an ambiguity

A second component is necessary for two anticommuting
unitaries on an isolated rest space. Supply one such
label and a unitary R on transfer from root to tip,
with the inverse on reversal. Let G act as identity
at the root and R at the tip. In translated coordinates
the new Hamiltonian is G(H ⊗ I₂)G†. The field and
position readings are unchanged, as are all prices,
transfer rates and exchange readings with the transformed
exchange. The two operations G(I ⊗ iX)G† and G(I ⊗ iZ)G†
commute with the price and anticommute with one another.

This implements a zero-cost sign by supplying the turns.
A stationary two-state memory with the corresponding
basis choices gives the same statistics. On any tree
one can recursively choose the child frame to remove
each transfer matrix, since the path from the root is
unique. The tests include arbitrary transported frames
and distinct noncommuting field matrices at the two
positions. A spatial identification needs independent
bearing and motion comparisons that constrain these
frames. The sign and the price alone leave a stored
label tied with a carried one. Exchange of two identical
excitations is also a separate test.
