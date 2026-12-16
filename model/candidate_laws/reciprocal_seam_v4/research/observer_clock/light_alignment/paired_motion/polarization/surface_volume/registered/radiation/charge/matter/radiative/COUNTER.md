# What can the two-layer clock exclude?

**The finite squared-energy quotient exceeds .787.** The
separate [wave reader](../flight/DRIVE.md) gives .6666663
to .6666671 in the same interval convention. This rejects
W(u)² = W(0)² + c²u² at u = 1/20 on the clamped sample.
It places no bound on arbitrary higher powers of u in a
local dispersion and gives no free-field recoil exclusion.

[Energy certificate](enclose.py) · [Independent assembly](two.py) ·
[Scalar checks](Waves.lean) · [Instruments](README.md)

## Two planes with all oscillator occupations

Use the [signed generator](VOLUME.md). At depth two the
positive mode strengths v are (8/3,8/3,4,20/3) with
ω = 4 asin(√v/4), η = 1/√(v(1−v/16)).
Use the real directions in [the path table](two.py).
The three horizontal paths at site zero are unit vectors
at angles 0, π/3, −π/3 on the first two modes. They
reverse at site one. The vertical paths on the last
two modes are (1/2, ±√.15), from the opposite-owner
projectors at depth pitches 0 and π. Multiply by
√(κη) in each component to get the displacement α.
The gradient term for excess q and site-zero excess x
is 7κ(2x−q)²/80. This follows by using G(π) = 7/40
in the two-point Fourier transform.

A site has four slots. Use four occupied slots on the
two sites together for neutral and five for addition.
Let F = Σω n be the wave energy. In oscillator quadratures
where shifts multiply by exp(iα·X), X has vacuum variance
one. The hopping operator is bounded and the resolvent
of F on finitely many positive oscillators is compact.
The same is true of the full resolvent.

Each horizontal on-site block has even coefficient c+r,
r = Σ(1−cos φ)/3, where φ are the three horizontal
phases. Its odd vector f satisfies

    |f|² ≤ Σ sin²φ/9 ≤ (2r−r²)/3
    r ≤ 3/2,    r ≤ κη₁ (X₁²+X₂²)/4.

The first line uses the two equal singular values 1/3
of the odd map and Cauchy. The upper bound 3/2 follows
from the squared modulus of 1+exp(iφ₁)+exp(iφ₂),
since φ₃ = φ₁−φ₂. The quadratic bound uses the sum of
the three direction projectors, 3I/2. The off-diagonal
depth block is a phase times c times a real unit
combination of β and Γ₃, also under drive. Its singular
values equal c. The one-body trace vanishes and the
trace of the square is 8[(c+r)²+|f|²+c²]. Half the
negative trace norm bounds every filling from below.
Cauchy and the tangent to the square root give

    material ≥ −4√2 c − A r,    A = 2(2c+5/3)/(√2 c).

Since X² ≤ 4n+2 as forms and V ≥ 0, write ℓ = Aκη₁.
At the nominal price the [ball checks](enclose.py) give

    H ≥ F+V−4√2 c−ℓ(Σ n+1) ≥ .8(F+V)−5.

For Q projecting onto at least three wave quanta this
gives QHQ ≥ bQ with b = −.86, using
3 min ω−4√2 c−4ℓ > b. There is no cut on the energy
of intermediate states in this estimate.

## Checking the first line and the next possible reading

Write P = I−Q. For a threshold t below b complete the
square in Q. The sufficient comparison on P is

    A = PHP − PHQHP/(b−t) ≥ tI − (t−l) vv†.

Here v is a normalized trial supported on P. This implies
the same rank-one lower support for H on the full sector.
Check ⟨v,Hv⟩ < h. Then the lowest energy lies between
l and h, and all orthogonal eigenstates cost at least t
when h < t. For a sector with no trial check A ≥ tI.

Parity is the sum of occupied spin-down slots and the
first two mode counts modulo two. Horizontal spin flips
come with odd shifts and spin-preserving loops with even
shifts, so this parity is conserved. Vertical hops
preserve spin. The neutral ground is in parity zero.
In odd filling, exchange the first two horizontal path
directions, reversing the third, and conjugate the slots
by β(I ⊗ σ₁). This flips Γ₁ alone. It interchanges the
parities and preserves the driven generator. Thus each
lowest odd energy occurs twice. Particle-hole exchange
with matrix τ₂ ⊗ σ₂ and reversal of all oscillators
sends q to −q and u to −u, since the current is traceless,
the odd terms transpose to themselves under that matrix
and the even one changes sign. Spin time reversal with
complex conjugation in the real shift basis reverses u.
The corresponding ports are equivalent by the reflection.

| Sector | u | l | h | t |
| --- | ---: | ---: | ---: | ---: |
| Neutral | 0 | −3.41342 | −3.41315 | −3.34 |
| Added | 0 | −3.36019 | −3.36007 | −3.28 |
| Neutral | .05 | −3.44558 | −3.44528 | −3.34 |
| Added | .05 | −3.37436 | −3.37420 | −3.28 |

[The certificate](enclose.py) constructs every hop from
occupied bits and verifies the inequalities using 96-bit
complex balls. Products of real Weyl displacements satisfy
D(a)D(b) = D(a+b). For every ordered hop pair the exact
leakage factor is P D(a+b) P − P D(a) P D(b) P.
Only the hopping terms cross P. The trial and a triangular
factor L come from floating point. Normalize the trial by
its enclosed norm. For the required positive difference
B check that every absolute row sum of B−LL†−.00002 I
is below .00002. Hermiticity then proves positivity.
The dimensions of the neutral blocks are 534 and 516.
One charged block has dimension 420.

## Price uncertainty and surface weight

For a price κ′ within 4·10⁻⁶ of κ, dilate every X by
√(κ/κ′) and the conjugate quadrature inversely. This
unitary change preserves the gradient transfer operator
and restores all hopping phases exactly. Each quadratic
wave coefficient and the gradient price change by a
relative amount below 1/20000. The zero-point subtraction
is unchanged. Hence the absolute form difference is at most

    (F+V+Σω/2)/20000 ≤ [1.25(H+5)+4.2]/20000.

Both affine bounds are increasing in H. At l, h and t
their error is below m = .00033. Consequently the supported
lower comparison has threshold t−m and bottom l−m. The
trial upper bound becomes h+m. The charged and neutral
ground vectors in the compared parity blocks have squared
overlap at least (t−h−2m)/(t−l) with their respective
trials. Align their phases. A squared overlap w gives
distance at most √(2−2√w).

The first-slot creation operator T on the observed plane
has norm one. The two trial matrix elements have magnitudes
above .70528 and .65868 for the two drives. Subtract the
sum of the two vector errors, below .21148 and .18879,
respectively. This bounds the physical matrix element
in the proposed apparatus from below without assuming
that projection preserves it. A blocked attempt has a
separate store reading. Probabilities are per launch.

## Can higher lines alias into the accepted band?

Use controlled delays on the transferred branch relative
to neutral, sampled at intervals 2⁻¹² through a duration
2^24, on fresh copies. This assumes coherent duration
control and a rectangular Fourier clock. If the true line
has distance g = .0002 from a bin boundary, the probability
of a frequency error beyond g modulo the sampling period is
at most 1/[2(k−1)], k = floor(2^24·g·7/44). Indeed the
squared geometric sum at distance x in bins is bounded by
1/(4x²) up to half a period. Sum both tails. Use the same
bound for all components at distance at least g outside
the accepted band.

The transfer has a finite second energy moment even without
a spectral ceiling. On the neutral ground ψ it is
‖[H,T]ψ‖². The free wave commutes with T. The material
commutator is one creation column with norm at most
1+c+Σ(EVENⱼ+|ODDⱼ|) < 6 by the unitary shifts. The
sum of the two gradient norms is below one on these
fillings. Hence the moment is below 49. Work above
4096 has total probability at most 49/4096². Below
that value there is no wrap into either window.

| u | Enclosed work | Accepted window | Minimum first counts per launch |
| --- | --- | --- | ---: |
| 0 | .05230–.05401 | .05210–.05421 | .2436 |
| .05 | .07026–.07204 | .07006–.07224 | .2205 |

Every higher charged level is outside its window by more
than g. Its total possible background together with the
alias tail is below .000943 per launch. Using even the
outer window endpoints in (W(.05)²−W(0)²)/.05² gives a
lower bound .7878718 up to rounding. These are predictions
for a finite clock instrument. The operator proof uses
the specified current and reference. The code checks
finite matrix comparisons and the scalar error propagation.
