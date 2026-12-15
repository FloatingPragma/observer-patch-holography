# From the local return to a price interval

## One source and one comparison

Keep the [occupied preparation](../turning_scale/LAW.md)
and all unobserved auxiliary paths. At address zero let v
be one of the two rest difference lines on the chosen bank.
It has support on that address alone. In momentum coordinates
each of the 64 components is the same four-seat vector
divided by eight. The Fourier transform is a calculation of
the apparatus response. The observer uses a local contact.

On addition exchange an occupied stationary store port
with v. Require that the store emptied. On withdrawal begin
with an empty store and require that it filled. The pulse
is the full exchange of the [delivery meter](../turning_scale/meter.py)
directed to the local port. Auxiliary supply links follow
the joint word and the rest of the preparations match.

Let w denote the one-body density of the prepared guide.
Set Q = I−w on addition and Q = w on withdrawal, and
s = +1 or −1 respectively. The [receiver](portal.py) has
acceptance p = v†Qv. The accepted change in density is

    Δ = s (Qv)(Qv)† / p.

For a filled Slater input the addition wedges v with the
occupied columns, retaining only its component perpendicular
to those columns. Withdrawal contracts with v and removes
the occupied component. Normalize the resulting column by
√p. Projecting the changed column back to the active guide
gives the formula even with spare paths occupied. Thus the
excess at each address is a signed sum of squared amplitudes.
This conditional result does not give the work of rejected
attempts.

## How to measure a local complex amplitude

Use a balanced coherent comparison with a bypass. On the
transfer arm keep the success flag coherently. A bypass
and a success must have the same flag. Let both arms
evolve freely for t counts, then undo the contact on the
transfer arm. The terminal comparison recombines the routes
of the store and the guide. Keep the two outputs in each
of two phase settings, including the refusal weight.
Recording a path before recombination would change the
experiment.

Relative to the stationary store write F for the guide
generator with the common 7h removed. The two arms have
overlap zₜ. On addition it is v† exp(−itF)(I−w)v. On
withdrawal it is v† w exp(itF)v, using the reversed hole
comparison. This follows by moving the local creation or
removal through the free propagation between the forward
and reverse contacts. The anticommutator of the two local
ports contributes I on addition. The occupied contraction
contributes w. For the tiny prepared departure from a
stationary projector use the corresponding operator order.
The replay keeps the full opposite-pitch correlations.
The four output rates are

    (1+p ± 2 Re zₜ)/4,    (1+p ± 2 Im zₜ)/4.

The two differences therefore measure the real and imaginary
parts directly. The refusal probability in a phase setting is
(1−p)/2. The paired route flag, matched delays, coherent
inverse and visibility are supplied.

## Why ten lines?

On the ideal filled preparation the sequence is a positive
sum of exp(−itE) with E between zero and π. The
[dispersion](../turning_scale/LAW.md) gives at most ten distinct
energies. Each rⱼ = 1−cos(kⱼ π/2) is in {0,1,2}, and
permutation leaves the frequency unchanged. There are ten
unordered triples with repetition. The [reader](resolve.py)
uses this count bound and the angular branch. It receives
neither frequencies nor weights. On another construction
an additional weak line below detection could invalidate
the bound.

For each measured complex overlap the simultaneous absolute
error is at most 2√2 ε. Here ε is the
[marginal allowance](../two_lane/counts.py) for 2³⁸ synthetic
trials with family risk .01 over at most 65,536 entries.
It includes 10⁻¹⁰ for preparation and numerical effects.
The [delay preparation](../turning_scale/LAW.md) bounds
its projector error below 5 × 10⁻¹² per block. Unitary
propagation keeps the overlap error within this budget.
Numerical checks and independent constructions support
the remaining floating-point allowance. There is no
certified enclosure of every floating-point operation.

## Resolving and unwrapping without a supplied frequency

Use z at delays 0 through 383. Fill negative indices by
complex conjugation. For d = 0, 1, 256 form the matrices

    T(d)ᵢⱼ = z(d+i−j),     0 ≤ i,j < 128.

The operator error of each is at most η = 128 × 2√2 ε.
Compress all three onto the ten leading measured vectors
of T(0). This data-dependent choice is allowed because
the norm bounds hold on every subspace. Reject a substantial
negative eigenvalue, an eleventh resolved line or a tenth
eigenvalue no larger than η. The compressed exact zero-delay
matrix B is positive definite. The number of distinct
active lines is therefore exactly ten under the bound above.

Write A and C for the exact compressed matrices at one and
256. If Z is diagonal with entries exp(−iEⱼ), the three
matrices factor as LL†, LZL† and LZ²⁵⁶L† using the compressed
exponential columns weighted by square roots of their
intensities. L is square and invertible. This is why the
same vectors can be used to distinguish the long phases.

Take a measured generalized eigenvalue λ and unit right
vector x of the one-count comparison. Denote the measured
matrices by hats. Set b = x† B̂ x and f equal to the smallest
eigenvalue of B̂ minus η. Then

    r = (‖(Â−λ B̂)x‖ + η(1+|λ|)) / √(f(b−η))

bounds the norm of (Z−λ)y for y = L†x/‖L†x‖. Indeed
the residual is L(Z−λ)L†x before normalization, and the
least singular value of L is at least √f. Each disc of
radius r must contain a line. Require disjoint discs.
If d is the distance from λ to the nearest other disc,
the weight of y outside its own line is at most (r/d)².

The long quotient x† Ĉ x / b differs from its exact
counterpart by at most 2η/b since the latter has modulus
at most one. It therefore encloses the 256th power of the
selected unit phase within radius 2η/b + 2(r/d)².
A disc of radius r about z has half-angle asin(r/|z|)
when it excludes zero. Reject a disc missing the unit
circle, an unknown turn count or inconsistent branches.
Intersect the one-count angle and the uniquely unwrapped
long angle divided by 256. The angular comparison uses no
charged target to choose the turn count.

## Predicting the other addresses

The [forecast](predict.py) uses the lowest price m and
neutral contact h on the calibrated positive cap branch.
At each pitch write F = mM + hD, with D the axial term and
‖D‖ ≤ 6. If δ bounds the hypotenuse of the m error and six
times the h error, anticommutation bounds the generator
error by δ. The signed band projector (I+sF/E)/2 changes
by at most δ divided by the lower m endpoint. The projected
input norm is at least 1/√2 since Mv = sv. Normalization
costs at most twice the reciprocal norm. Propagation adds
at most tδ by integration of the exponential. Twice the
resulting vector error bounds each probability change.

On fresh trials at each address record a uniformly chosen
seat, jointly with eligibility. Divide the joint interval
by the eligibility interval, subtract a fresh blank and
multiply by four. The [test](sight.py) compares that interval
with the signed forecast. Every attempted release counts.

The changed routes apply the matrix with diagonal 1 and
off-diagonal 2 modulo four. Its square is the identity,
and it commutes with the twelve signed rotations modulo
four. It permutes pitches while leaving the source address
fixed. Preparing by the same permutation preserves all
local returns. The test retains the original named receiver
addresses, at which the two routes need not agree.
