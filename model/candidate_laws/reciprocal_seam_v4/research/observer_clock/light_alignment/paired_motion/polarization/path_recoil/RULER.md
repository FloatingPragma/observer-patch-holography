# What distance does the phase counter measure?

[Observer preparations](README.md) · [Phase settings](counter.py) ·
[Gap calculation](tracking.py) · [Resting kernel](../MOTION.md)

## 2b · Compare two rulers on the same contacts

Each report has two copies. A real leg changes report and
keeps the copy. A reflection changes copy at the same report.
In the row i, column j convention take dᵢⱼ = xⱼ − xᵢ on
a real leg. Use that convention to orient the external phase.
Give each transfer entry of Q the multiplier

    exp(i k·dᵢⱼ)                endpoint counter
    exp(i εᵢ k·dᵢⱼ)             signed leg counter

with ε equal to +1 on copy zero and −1 on copy one.
Both phases vanish on reflections and diagonal terms.
The [fork implementation](../fixed_fork/PACKET.md) uses the
singular values and mode transformations of the chosen Q(k).
All original attempts and all charge sectors are retained.

For the first counter write Dᵢ = exp(i k·xᵢ). The changed
operator is D† Q D. All frequencies are identical, and a
comparison that also transforms its inputs and readers sees
the same outcomes. For the second counter the analogous
rephasing removes phases on the legs and puts twice the
position phase, with opposite signs, on the two orientations
of a reflection. This is equivalent to counting the signed
distance between successive reflections with endpoint terms.
It distinguishes some paths between the same reports. Neither
controller records a sharp intermediate route.

## 1 · What is fixed by the local steps?

Let S denote the normalized constant pair of tag columns on
one rail. At zero, Q and Q† have exactly this kernel. Let F
swap copies and let J apply iσᵧ followed by complex conjugation
on the tag basis. F interchanges attempts d and −d, while J
takes P_d to P_−d and conjugates the phase. Thus FJ commutes
with Q(k) for the signed counter. Its square is −I. Each
eigenvector of Q†Q has an orthogonal partner with the same
eigenvalue, since the antiunitary preserves the reversed
inner product. The same applies on the other rail.

Let n be the number of reports and n_d the number of real
attempts in direction d on copy zero. In either copy the
signed increment of the d attempt is d if real and zero
otherwise. The counts for d and −d coincide. Differentiating
at the origin in direction v gives

    S† Q′ S = −i σ·Cv,    C = Σ n_d w_d d dᵀ / (2n).

The identity part vanishes by reversal. Both positions and
attempts enter the right side. The [direct check](counter.py)
builds the left side instead from the full transfer entries.
In the registered basis the diagonal of C is .01773056,
.06977304, .06977304, with off-diagonal magnitudes below
10⁻¹⁵. This anisotropy is present even with the two
reconstructions in agreement.

Write s(k) for the least singular value. The isolated low
planes at small k have smooth frames obtained by projecting
S onto each plane and taking the polar factor. For example
the spectral projector of Q†Q is the integral of its
resolvent around the isolated pair. The changing frames
make zero contribution to the first derivative of the
reduced transfer since S†Q(0) = Q(0)S = 0. Both singular
values of σ·Cv equal ‖Cv‖. Therefore on a fixed ray k = uv,

    s(uv) = |u| ‖Cv‖ + O(u²),
    E(uv) − m = u² ‖Cv‖²/(2m) + O(|u|³).

Here E = √(m²+s²) is the cost of the same additional
charge on balanced forks, m > 0 its resting value.
Neutral low frequencies give the slope. The charged
curvature is CᵀC/m on this ruler. The finite predictions
use the measured s(k), without dropping the remainder.
Counting endpoints instead gives no kinetic coefficient.
The result is a response to a path phase. Equating k to
momentum on a unique external spatial chart would require
further measurements.

## Can the same mode be followed between stops?

On each straight segment from zero to k, sample at u = j/32.
Write Q as a constant diagonal minus a sum of the weighted
directional effects times the reciprocal permutations.
Multiplication by phases preserves each permutation's norm.
The column of square roots of w_d P_d has squared norm W/2,
where W is the sum of the attempt weights. In the derivative
the other factor has squared norm at most
Σ w_d (d·k)² / 2 by pairing opposite effects. Reflections
contribute zero. Cauchy therefore gives the bound

    L = √(W Σ w_d (d·k)²) / 2

on the derivative norm. Every u lies within δ = L/64 in
operator norm of a sample. Singular values move by at most
δ by the variational principle. At the nearest sample let
s be the upper value of the low pair and h the next singular
value. The gap stays at least h−s−2δ.

On either rail let ρ be the lesser of the two minimum
singular values of the sampled frames against S. Every unit
vector in the intervening low plane has sampled transfer
norm at most s+2δ. Its component outside the sampled low
plane has norm at most b with

    b² = ((s+2δ)²−s²)/(h²−s²).

This follows by resolving its squared transfer norm above
and below the gap. S† on the complement has norm at most
√(1−ρ²). Thus the intervening overlap is at least
ρ√(1−b²) − b√(1−ρ²). Both bounds are positive throughout
the measured segments.

| End setting | Lower gap | Lower overlap |
| --- | ---: | ---: |
| X/8 | .000479 | .359 |
| Y/16 | .000261 | .259 |
| (2Y+Z)/64 | .000670 | .765 |
| (X−2Y+2Z)/80 | .000645 | .744 |

The endpoints and every intermediate grid value are
numerical. The inequalities control interpolation. Floating
point errors are checked by a separate singular decomposition
at the endpoints, without a machine interval certificate.

At Y/8 the lowest pair has frequency .00637836, the next
.00662223 and minimum resting overlap below 10⁻⁸. A separate
singular decomposition also loses the projection. The
instrument excludes that setting from its identification.
This does not prove a disappearance of charge or classify
the entire intervening spectrum.
