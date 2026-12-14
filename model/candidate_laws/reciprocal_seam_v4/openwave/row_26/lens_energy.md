# Can observers infer the common volume from the price of shared contacts?

**The contact readings leave none of the middle region to itself. Three equal balls consistent with the adjacent shares require over 4.6% of that region to belong to it alone.** This rules out assigning volume by the recorded contact prices under the stated spatial and energy assumptions. It applies even with the centres free to move and the absolute price conversion unknown.

[Rates](lens_energy.json) · [Replay](lens_energy.py) · [Exact endpoint tests](test_lens_energy.py) · [Finite comparisons in Lean](SharedVolume.lean) · [Spatial construction](lens_ruler.md) · [Alternative allocations](lens_support.md)

## 2a · Observer 481 predicts the two overlaps

Use [Level 4](shared_relays.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Number 291–290–481–483–480 from 1 to 5. Simulate the [stationary reference and uniform comparison](overlap_reference.md) with all four contacts active. Denote the consecutive triples 123,234,345 by A,B,C.

Observer 481 uses the [delayed repeats](single_history.md) through 19 continuing counts on separate copies. From the reference to the uniform comparison, let x denote the **increase** of each outer odd frequency, y that of each inner frequency. Each link contributes π/4 times its increase per continuing count. With .0001 absolute error per raw rate, x and y are both above .083 and |x−y|<.00162. The shared contact 23 would then supply y/(x+y) of A and 34 the same fraction of C, between .495 and .505. B splits equally. The estimate uses no colour reports from the other four.

Independently, on fresh releases ask each pair whether its two colours agree in a common basis, retaining all outcomes. On the common rotation average a pair is uniform within each swap sign. The same-colour outcome occupies three of the six even directions. Hence odd probability equals one minus twice the agreement rate. This verifies all four increments (.08381626 each) and tests a non-neighbour comparison below. The second harmonic on the same contacts gives different inner and outer odd frequencies, .237705 and .178689. A single instantaneous colour at 481 distinguishes none of these preparations.

## 2b · The uncovered part of the middle ball

Test equal geodesic balls in the [common spatial patch](lens_ruler.md) of constant nonnegative sectional curvature, angular radius b≤.95. Distances below use the proper ball radius as unit. Test that the same uniform proper excess energy density accounts for the measurements in each region and their intersections. Thus the price fractions give volume fractions under this hypothesis. This is stronger than the premise for a single entropy derivative. The [two-centre argument](overlapping_balls.md) gives uniformity on a static overlap under additional spherical assumptions.

Let u,v be the fractional volumes of AB and BC. Write T for ABC. Since F(.95,.8)<.487, the two shares require both centre separations below .8. The triangle inequality gives AC separation below 1.6, hence AC volume above F(0,1.6)=.056. There is a separate lower bound on the **triple** overlap.

On a shell in B, A and C cover two angular caps. Their fractions decrease with centre separation. For angular shell radius r and angular separation d, the cap threshold is (cos b−cos r cos d)/(sin r sin d), clipped at the poles. Its derivative has the sign of cos r−cos b cos d, positive away from degenerate endpoints. The flat formula gives the same ordering. The intersection of two caps of shares p,q is at least max(0,p+q−1). Opposite poles attain this bound simultaneously on every shell.

Move A and C to opposite sides at separation .8 from B. The two caps have only shrunk and their overlap now attains the shell minimum. Their whole intersection lies inside B since a ball about any common point is geodesically convex and contains the segment joining A and C. Thus T≥F(b,1.6)≥.056 in the original placement. Consequently

    fraction of B outside both A and C = 1−u−v+T > .046.

Every single holder and every adjacent pair in B belongs to A or C. No additive pricing of these supports can give such a contribution exclusive to B. The [finite proof](SharedVolume.lean) checks the rate, cap and inclusion-exclusion inequalities. The shell geometry is a separate calculation.

## Does the pair 290 and 483 supply the missing contribution?

Try the [redistribution](lens_support.md#a-control-with-free-placement) with a term on pair 24 and the same amount on 3. Reduce terms 23 and 34 by that amount. This preserves each contiguous price involving at least two holders. Give the long pair the same increment conversion as one adjacent contact. Its measured odd rate rises from .28027545 to .30769231, a fraction **.163553** of the two-contact increment. Allow .00001 error per odd rate, or .000005 per same-colour frequency, to bound that fraction between .1633 and .1638. This is a proposed allocation. There is no active 24 contact.

Even with free centres this specific assignment fails for both [zero-offset area predictions](lens_ruler.md). It requires AC and ABC to be identical in volume, both priced by 3. Here is a geometric check allowing the adjacent shares independently in [.495,.505]. Put M at the midpoint of AC, h=AM, m=BM. The [rational bounds](test_lens_energy.py) give

| Calibration | b | Each of AB and BC distances above | h below | m above | Test distance u from M |
|---|---:|---:|---:|---:|---:|
| Reciprocal | .8134–.8307 | .745 | .686 | .290 | .722 |
| Linear curvature | .9056–.9298 | .760 | .700 | .295 | .710 |

The distance bounds follow from the monotone overlap fraction with .6<h since F(0,1.2)=.208. In normal coordinates at M the spherical metric is bounded above by the Euclidean metric. Thus m²+h² is at least the mean square distance from B to the two outer centres. Also m<.8 by convexity. The difference of the two spherical cosine laws gives an absolute axial direction cosine at M of at most (.8²−.745²)/(4·.9²·.6·.29)<.152, using sin z≥.9z up to .76. Project the direction away from B perpendicular to AC. Its cosine with that direction exceeds .988.

Go distance u in this perpendicular direction. Both outer distances are below one by h²+u²<1. The cosine of angular distance to B is at most cos((m₀+u)b)+.012 m₀ u b², using the lower m₀ from the table and monotonicity in m. This is below cos b because .012 m₀u < .83(m₀+u−1) and sin z≥.83z through one. An open set of AC therefore lies outside B, contradicting the assignment.

This experiment excludes the specific direct and extended price rules. A [different allocation](lens_support.md) fits with free placement. A measured membership comparison on actual surveyed regions is still needed. The observations alone establish neither a spherical geometry nor a gravitational source.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.lens_energy"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_lens_energy"
~~~
