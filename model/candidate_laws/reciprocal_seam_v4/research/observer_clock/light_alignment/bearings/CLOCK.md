# Can a clock isolate the same three responses?

[Observer experiment](README.md) · [Graph inference](VOLUME.md) ·
[Finite pulse filter](clock.py) · [Prediction and work](reading.py)

## A finite survey

On the seven links around each three-home group send
separate changes. On all fourteen read the normalized
electric differences Eₙ from count 0 through 6916 on
matched repetitions. The [pulse construction](../pair_source/PULSE.md)
gives Eₙ = cos((n+1/2)θ)/cos(θ/2) on a unit mode.
Take C₀ = E₀ and Cₙ = (Eₙ₋₁+Eₙ)/2 for n ≥ 1.
Then Cₙ = cos(nθ). These identities also cover the
static mode.

Choose cutoff .074 and M = 384. For the power p = 18
let d be the sum distribution of p independent uniform
draws from 0 through M−1. Use the autocorrelation k of d
to define the finite window

    h₀ = .074/π,
    hₙ = (kₙ/k₀) sin(.074 n)/(π n),    n = 1,…,6894.

On each of the lags ℓ = 0, 1, 21 read the polynomial

    (2−2 cos θ) cos(ℓθ) (h₀ + 2 Σ hₙ cos(nθ)).

Expand products into sums of cosines and replace each
by its C reading. The last count is 6894+21+1.
On the full chart the lag-zero result represents the
low part of the signed drop G. The lagged readings
multiply each retained term by cos(ℓθ).

The window is the circular convolution of the indicator
of |θ| ≤ .074 with the kernel

    |sin(Mφ/2)/(M sin(φ/2))|^(2p) / k₀

using normalized circular measure. The kernel integrates
to one, with k₀ ≥ 1/6895 by Cauchy. The [frequency
counts](VOLUME.md) put every frequency at least .016
from either endpoint. Outside that distance the kernel
is at most 6895/(384 sin(.008))³⁶. Multiplying by the
[certified upper drop](../pair_source/pulse.py) 4/3
bounds the response error by 2.61 × 10⁻¹⁴. The actual
coefficient sums in absolute value are below .009 on
each lag. A uniform absolute error ε on each reported
mean therefore adds at most .009 ε per filtered entry.
For ε = 10⁻⁸ the five-port square error in operator norm
is below 4.51 × 10⁻¹⁰. Its least resolved third
eigenvalue exceeds 10⁻⁹ on both groups.

Use the actual measured means if available. Here the
[replay](reading.py) computes their predictions by
iterating the original two shears. No bank of physical
detectors at this precision is assumed. The numerical
errors below compare calculations on ideal means. They
are distinct from the measurement allowances. In
particular, inversion of the small third eigenvalue
can amplify errors.

## Predict the other nine links

For each initial pair use its own five links A and the
nine others T. From lag zero on A keep the d leading
orthonormal columns divided by the square roots of their
eigenvalues, forming U. Recover the target coordinates
and common one-step response by

    Y = G₀[T,A] U,     B = Uᵀ G₁[A,A] U.

For d = 3 with exact band selection the whitened anchor
coordinates are orthogonal. Therefore YYᵀ predicts the
held square G₀[T,T]. For lag n predict Y Tₙ(B) Yᵀ,
where T₀ = I, T₁ = B and Tₙ₊₁ = 2B Tₙ−Tₙ₋₁.
Only the overlap at lag zero enters from T. These
are held blocks and lag combinations on the same
survey. The lag filters share some underlying stops.

| Fit homes | Components | Largest error on held square | At lag 21 |
| --- | ---: | ---: | ---: |
| 1207, 1204 | 2 | 1.79 × 10⁻⁸ | 7.03 × 10⁻⁹ |
| 1207, 1204 | 3 | 1.50 × 10⁻¹⁷ | 3.55 × 10⁻¹⁵ |
| 1197, 1189 | 2 | 2.97 × 10⁻⁸ | 1.24 × 10⁻⁸ |
| 1197, 1189 | 3 | 1.41 × 10⁻¹⁶ | 2.20 × 10⁻¹⁴ |

The complete measured square also tests a separate
forecast using the eigenvectors recovered from first
drops across the whole screen. Keeping the lowest two
or four modes in that forecast misses by over 10⁻⁷.
Keeping the chosen three matches to 10⁻¹⁴. Adding
arbitrary dormant coordinates to a successful fit
leaves it indistinguishable.

The [changed control](test_survey.py) keeps the first
visit and reverses the order and signs of the shears
at the next. It preserves the same wiring, reports
and initial signed drop. At the second stop both
contact returns are one instead of 41/81. Frequency
interpretation needs the repeated forward operation.

## Which part of the moving charge is visible?

Assume one signed full write of known magnitude at an
unknown link. Use the graph to predict the five filtered
values on each bank for every candidate link and both
signs. Compare with the [independently propagated](clock.py)
readings. At tolerance 10⁻¹⁰ either bank recovers link
1622 with negative sign and 1601 with positive sign on
the respective launches. The next closest distinct link
is more than 1.5 × 10⁻⁸ away in maximum entry distance.
Other releases, including parallel links, need not have
unique identifications.

For the energy use the five anchors only. Diagonalize B
to infer cos θ and rotate each recovered target row y
into those axes. The [principal continuous generator](../joint_price/SPECTRUM.md)
assigns transverse energy to an electric displacement
from the held minimum. Each measured coordinate contains
the square root of the drop 2−2 cos θ. With the actual
write three and χ = 1/108, the low contribution is

    9χ Σ yᵢ² θᵢ / ((2−2 cos θᵢ) sin θᵢ).

| Charged write | Slow work from either bank | Full transverse work |
| --- | ---: | ---: |
| 1207 to 1204 | .000046402 | .03013982 |
| 1197 to 1189 | .000033954 | .02972255 |

The [independent calculation](test_survey.py) projects
the actual displacements onto all 1677 oscillators.
Both banks recover the slow price within 10⁻¹⁰ on
ideal means. The ratio is below .00155 on both moves.
This is the transverse contribution of a sharp write,
separate from the static price, the stationary line and
the work of a mark.

There are two precise limits to using these coordinates
for weighing. Every stationary gradient field is
orthogonal to the columns of C by closure of each face.
Consequently all slow drops vanish on such a field.
Also the response vector of a move is a difference
between two **survey nodes**. Summing those vectors
around an original face gives the corresponding row of
LX/3 = AX diag(μ)/3. For each of the four faces touching
the tested contacts its norm exceeds .00028. Differences
of actual holder positions would sum to zero. Assigning
a spatial displacement to each charge move needs a
different measured correspondence.
