# Which spatial response follows from the port rule?

## A phase from the native current

Use the [twelve booked generators](../../CHARTS.md) Hᵢ = Pᵢ − Qᵢ.
Extract the unit bearing nᵢ from twice the imaginary entries
(32,13,21) of the colour block in one-based indices. Let bᵢ
be any unit column of the range of the weak projector Qᵢ.
For a lower, on the five neighbours nᵢ·nⱼ > 0 set

    Aᵢⱼ = (bᵢ† bⱼ / |bᵢ† bⱼ|)³.

Use zero elsewhere and the conjugate for the other charge.
This is the [proposed phase law](ports.py). Changing the phases
of the columns conjugates A by a diagonal unitary. Each closed
path and each occupation record is invariant when the
preparation and instrument transform with the seats. The
absolute phase of an open weak overlap requires a convention.

Here is a derivation of the spatial mode without a supplied
spinor acting on the input. Put t = 1/√5 and c = √((1+t)/2).
The [native frames](../../../reciprocal_seam/particles/standard_model/gauge_mass_constraints.py)
have columns proportional to cyclic permutations of (0,±1,±φ)
and the same columns with φ replaced by (1−√5)/2, where
φ = (1+√5)/2. The bearing convention above negates the first
frame. Adjacent bearings have dot product t. The weak unit
vectors of the same two ports have dot product −t.

For three rank-one projectors with unit Bloch vectors x,y,z
the trace of their ordered product is

    (1+x·y+y·z+z·x+i det(x,y,z))/4.

On each face oriented by positive bearing determinant the
weak determinant is negative. This follows by substitution
on the face (0,1,5) and the proper rotations of the two frames.
The three weak dot products give −t and the modulus of each
overlap is √((1−t)/2). Thus the unit phase of the product is
exp(−7πi/10). Cubing gives exp(−πi/10). The projector with
Bloch vector −nᵢ gives exactly this last face phase by the
same trace identity. The opposite charge gives its conjugate.

## Why the contact selects two modes

Use comparison spinors with Bloch vectors −nᵢ only for the proof.
Let G be their Gram matrix. On every edge Gᵢⱼ/c and Aᵢⱼ agree
up to a choice of phase at each port. Indeed the ratio is one
around every triangular face. Every cycle on the icosahedral
sphere bounds a sum of faces. Multiplying the ratios along a
path from a base vertex therefore defines a consistent phase.
Work in that gauge. The twelve rank-one projectors sum to 6I
since the bearings sum to zero. Hence G² = 6G and P = G/6
is an orthogonal projector of rank two.

The five neighbours of i have vector sum 5t nᵢ. Summing their
projectors gives AG = 5c G. The other eigenvalues follow from

    b = −√((5+√5)/2),    s = √(5−2√5),    d = 5c,
    (A−bI)(A−sI) = (d−b)(d−s) P.

To check the second identity compare entries. On the diagonal
A² is five. On an edge it is 2 cos(π/10) Aᵢⱼ by the two faces.
Opposite vertices have no common neighbour. At dot product −t
there are two common neighbours k. The triple traces for
(i,k,j) have opposite imaginary parts and sum to (1+t)/2.
Consequently (A²)ᵢⱼ = Gᵢⱼ / |Gᵢⱼ|² there. Substitution gives
the stated polynomial in all four cases. Trace zero fixes
multiplicities six for b and four for s. Only d attains the
largest absolute eigenvalue. The [filter](ports.py) evaluates
the polynomial. The assumed coherent two-outcome instrument
keeps P or records refusal I−P. Its success on any sharp
bearing is 1/6. A construction using local scheduled repairs
for that instrument remains open.

## A sign from measuring the same charge twice

For a unit direction a, the keep amplitude of a diagonal
comparison at port i is a·nᵢ. Complete the other flag with
√(1−(a·nᵢ)²). Apply P again, retaining both failures.
On the accepted plane the successful map is

    K(a) = P diag(a·nᵢ) P = −σ(a)/3

in the proof basis for the lower. Indeed Σ nᵢ nᵢᵀ = 4I,
and each comparison projector contributes (I−σ(nᵢ))/12
after normalization. The conjugate charge uses the complex
conjugate map. Each successful operation has probability 1/9
on the plane, independent of direction or remote references.

Compare the two orders a,b on a coherent fork. Match the
successful flags and erase the route. The two output
probabilities are the squared norms of the half-sum and
half-difference of the ordered amplitudes. The anticommutator
gives (a·b)²/81 and (1−(a·b)²)/81. Include 80/81 refusal.
Every pair of the twelve bearings is tested. For orthogonal
axes the orders differ by a sign. Diagonal weights without
the intervening projection commute and give zero difference.
A detector copying the order into a permanent record gives
equal outputs. The two controls differ on the same inputs.

On X,Y,Z the product K(X)K(Y)K(Z) is −iI/27 for the lower.
Against idle attenuated to 1/27 with a quarter-turn reference,
only one sign occurs, at rate 1/729. The conjugate exchanges
the signs. This fixes handedness relative to the reference.
The [independent chart test](test_ports.py) also checks
covariance under all 120 native lifts, including the opposite
actions on the plane. No lift table drives the release.
The ordered, successful operations realize the spin-half
algebra of these bearings. A separately built interferometer
with the same successful maps would remain tied.
