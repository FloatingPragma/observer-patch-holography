# Which readings require three directions?

**2a · The original mass measurements fit a plane. Six
further settings distinguish it from a three-direction
response.** Both receivers find the same rest price even
when a control fails to deliver the third pulse. Inferring
the dimension and reading the symmetric price pose
different questions.

[Two-dimensional construction and forecast](PLANE.md) ·
[Detector and reader](plane.py) · [Independent checks](test_plane.py)

## What do L and R have to learn?

Use the [filled source](WORK.md) and the [free guide](TRAVEL.md).
Label the pulse controls A, B and C. The receivers get a
matched release, the sign s, internal depth n, control
settings, a neutral debit and fresh blank and loaded
arrival counts. They receive neither a speed nor a
dimension. Take three singles and three pairwise sums.
Each control uses phase q = π/(4T) before folding.

For each setting L and R use the two direct stops of the
[recoil comparison](RECOIL.md). Write B₁ and B₂ for one
minus the signed excess on the input port at T and 2T.
For a vector k of applied phases set y² = (vT)²Σ sin² kᵢ,
x = mT and z² = x²+y². In either construction |kᵢ| ≤ q,
x < .35 and z < π/2. Squaring the mirror generator
makes the return independent of spin direction. The
two rates therefore give

    z = arccos √[B₂/(4B₁)],
    y² = B₁(z/sin z)²,        x² = z²−y².

Enclose z by the extreme ratios. The factor z/sin z
increases on this interval. Bound the two terms in
x² separately. The [count and fourth-order allowances](RECOIL.md)
apply because q < 1/T and there are at most three terms.
Each price interval meets the same neutral interval in
a common intersection on its bank.

## 1 · What the six settings determine

Assume a linear conversion from the three control amounts
u into phase displacements with a positive inner product.
The squared response in the linear limit is Q(u) = uᵀGu.
The two constructions use Q = (vT)²Σ kᵢ². Since
t²(1−q²/3) ≤ sin² t ≤ t² for |t| ≤ q, a y² interval
[l,h] gives [l,h/(1−q²/3)] for Q. No input speed is
needed for this step.

The three single responses give Gᵢᵢ. Subtract the two
singles from each pair response and divide by two to
get Gᵢⱼ. Call the centre matrix M and the matrix of
entry half widths E. For any compatible G,

    ‖G−M‖₂ ≤ ‖E‖_F = ε.

Each eigenvalue differs from its ordered estimate by
at most ε. A positive metric on d response directions
gives rank at most d by factorization. Each eigenvalue
above ε therefore requires a direction. The product
of the square roots of the three bounded eigenvalues,
with lower bounds clipped at zero, encloses the
parallelepiped volume in **response units**.

The [tests](test_plane.py) check attainment against
the six intervals individually. Put h = (πv/4)².
The full guide gives G = hI. The folded guide gives
G₁₁ = G₂₂ = G₁₂ = h/2, G₃₃ = h and no coupling to
C. It annihilates A−B. Both matrices fit their own
counts. Thus the lower bounds are attained in this
class. The error bars permit a weak third direction
in the folded data.

## 2a · The comparison that separates the two

Use seed 4077605818 and 2⁵⁰ synthetic attempts per
marginal. The results enclose both depths and both
receivers. The eigenvalue error ε stays below .0000022.

| Construction | Directions required | Response volume | Squared response to A−B+C |
| --- | ---: | ---: | ---: |
| Three controls delivered separately | 3 | .0214099 to .0214118 | .2313177 to .2313193 |
| A and B folded into one control | 2 | 0 to .0001137 | .0771056 to .0771067 |

For a held word u, use uᵀMu with half width |u|ᵀE|u|.
The planned A+B−C passes in all eight banks. It lies
in the common plane and both guides predict the same
answer. Omitting the reversed pulse changes the result
to about .15421 and fails all eight forecasts. The
rest price agrees even on those trials.

The follow-up A−B+C uses separate draws after the
planned comparison. Here the two models make different
predictions. Each of the eight banks agrees with its
own forecast and excludes the other. This also
illustrates why simply testing more points in the
original plane cannot answer the dimension question.

## What would identify a spatial volume?

The reconstruction describes a metric on calibrated
**control differences**. The quantity √det G above
has no assigned conversion to a surveyed volume.
A controller with additional internal labels or
nonlinear response lies outside the rank argument.
The [three-home directions](../../../openwave/row_02/recorded_transfer/monitored.md)
and [four preparations](../../../openwave/row_27/range_dimension.md)
likewise concern distinguishable records.

For a spatial interpretation the same controls would
have to predict independently measured translations
or two-way ranges between identified events. The
observers would have to agree on their event matches
and on the maps between local frames, including a
clock for each observer. The [three-speed test](../../../openwave/row_26/boost_dial.md)
excludes one direct identification of a finite-window
statistic with an instantaneous metric rate. The
[shared metric argument](../../../openwave/row_26/shared_metric.md)
states which additional premises connect a source to
a release and a light return. Neither premise follows
from the dimension of a control response.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid
python -B -m "$p.plane" --raw
~~~
