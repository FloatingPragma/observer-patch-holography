# Can different positive edge weights rescue the three signals?

**At delays 20 and 21 they can satisfy every available local trace
equation. At delays 0 through 19 and 22 they cannot.** This tests
all three signals together. The [orientation comparison](README.md#test-without-a-wave-speed-or-a-laplacian-calibration)
still rejects both surviving delays if the indicated triples describe
adjacent small geodesic triangles. The two tests use different premises.

[Plan](DESIGN.md) · [Exact replay](reweight.py) · [Certificate](weights.json) ·
[Independent checks](test_reweight.py) · [Two-motion theorem](PAIR.md)

## What is varied

Keep the [three field launches and their free evolution](README.md#launch-and-calibration)
on the two Level 202 surveys of release `20261203-electric-seams-v1`.
The certificate records the same two manifest hashes and port digest.
Observer 0 and the rim owners compare signed electric changes against
a parked copy. Write yᵢ for the three readings on rim i at one common
delay. Test the interpretation of these responses as three independent
proper normal velocities on a common surveyed surface.

Allow uᵢ = aᵢ yᵢ with arbitrary positive gains aᵢ, including division
by the face weight. An invertible common mixing of the three launches
cancels. Allow an unknown positive coefficient on every neighbouring
pair of faces in the spatial Laplacian. Parallel sides can be combined
because they see the same two rows. The trace of the shape equation
requires, with one scalar λᵢ per receiving site,

    Σⱼ cᵢⱼ (uᵢ − uⱼ) = λᵢ uᵢ.

A free local normalization of the Laplacian is included in λᵢ.
On the round branch, a positive λᵢ is required for the displayed
choice of sign. We test each delay separately. All results use exact
simulated means. No finite sampling tolerance is claimed.

## A local sign test

Taking the cross product with uᵢ gives

    Σⱼ wᵢⱼ (yᵢ × yⱼ) = 0,      wᵢⱼ = cᵢⱼ aᵢ aⱼ > 0.

Fix one neighbour k. If det(yᵢ,yₖ,yⱼ) has the same weak sign for
every neighbour j and is nonzero for at least one, the equation is
impossible. Even directed positive coefficients fail. For example at
release, i = 0, k = 3, the signs at neighbours 1, 3, 4, 5 are −, 0,
0, −. At delays 1 through 19, face 17 alone supplies a contradiction
at every delay, using a choice of k recorded in the certificate.
Face 2 supplies it at delay 22.

## Exact positive controls on the same readings

Use every receiving face with its entire neighbourhood inside the
retained aperture d + t ≤ 23. At delay 20 this includes four centres
on the last retained layer (25, 27, 29 and 41). At 21 it includes
one (10). No complete neighbourhood remains at delay 23.

| Delay | Complete centres | Distinct edges | Independent equations solved | Upper bound on largest w divided by smallest |
|---:|---:|---:|---:|---:|
| 20 | 28 | 105 | 56 | 799 |
| 21 | 9 | 39 | 18 | 467 |

Use one unknown w per **undirected** edge so both endpoints agree.
Each cross product is perpendicular to yᵢ. Drop its component along
the largest nonzero coordinate of yᵢ. A numerical feasibility calculation
suggested the edge indices in `BASIS`. Starting with all weights one,
solve for increments on those edges by exact integer elimination.
Clear denominators and remove the common divisor. The certificate
includes a digest of the resulting primitive positive integers in
lexicographic edge order. No numerical tolerance enters the result.

To verify the actual sign and normalization, take hᵢ = Σₖ |yᵢₖ|,
aᵢ = 1/hᵢ and cᵢⱼ = wᵢⱼ hᵢ hⱼ. All participating hᵢ are positive.
The Laplacian becomes the integer row

    Lᵢ = Σⱼ wᵢⱼ (hⱼ yᵢ − hᵢ yⱼ).

The replay checks λᵢ = sign(yᵢ) · Lᵢ > 0 and hᵢ Lᵢ = λᵢ yᵢ
in all three coordinates, with the common signal denominator cleared.
The three rows at 0, 1 and 2 have nonzero determinant. Changing
the recovered weight of edge (0,3) by one breaks the equality at both
delays. A complete octahedral control passes. Folding one of its
opposite directions onto the other triggers the local sign test.

The coefficients are constructed from the responses. They give
feasibility for this **trace comparison** on the stated neighbourhoods.
They supply no independently calibrated operator, no continuation
across the unmeasured surface and no shear comparison. The sign test
on three motions leaves the question of a single pair open under
reweighting. The [original pair exclusion](README.md#test-of-any-pair-on-the-registered-wave-operator)
uses the registered operator. OW-28 still needs the physical premises
and the proper area of the same surface.

From the RER root with the research environment run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/moving_surface
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface.reweight | diff - "$d/weights.json"
python3 -B -m pytest -p no:cacheprovider -q "$d"
~~~
