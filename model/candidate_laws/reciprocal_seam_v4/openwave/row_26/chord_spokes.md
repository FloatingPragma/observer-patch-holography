# Can one observer time both sides of a shell comparison?

**Observer 482 can distinguish a response that depends on both remote stations.** Ten single returns first appear at count two. Every one of their 45 joint responses first appears at four. Substitute 279 for 276 and the comparison with 278 moves to three even though the direct returns agree in both strength and time. This gives a transverse test using one local clock. Calling those times proper optical lengths would require further evidence.

[Readings](chord_spokes.json) · [Full face replay](chord_spokes.py) · [Exact check](test_chord_spokes.py) · [Geometric bounds](ChordRadius.lean) · [Independent radius estimator](chord_bounds.md) · [Level 3 comparison](../row_27/chord_loop.md)

## 2a · How to identify the joint response

Use the [registered Level 4 field experiment](word_ranges.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Observer 482 uses face 105. The other stations are 278, 276, 285, 300, 309, 400, 489, 486, 530 and 705. The archive supplies the chart. Use simulated field follow-ups on equivalent copies, with matter fixed, continuing records for the field updates and the supplied face mirrors. These instruments cover whole faces. The face weights are coefficients of the field step.

Select two stations A and B. At release 482 launches ±.1 in its face potential. At every count propagate the [free field](../row_27/triangle_echo.md) and at each enabled station add its local raw flux to its potential after the update. At each terminal stop 482 reads its own raw flux. Subtract the two drive signs and divide by .2 for each choice of enabled mirrors, obtaining R. Use

    single A = R_A − R_empty,      single B = R_B − R_empty,
    joint    = R_AB − R_A − R_B + R_empty.

All histories missing either interaction cancel from the joint comparison. This is a difference of signed means across eight arms. It tags the dependence on both settings without specifying which station was reached first.

| Remote stations | First A | First B | First joint |
|---|---:|---:|---:|
| 278, 276 | 1/9 at 2 | 4/9 at 2 | 232/9477 at 4 |
| 278, 279 | 1/9 at 2 | 4/9 at 2 | 4/27 at 3 |

On this linear chart the leading one-way coefficient to a neighbour sharing m seams is m/3. At two steps with no direct link it is the sum of the products of the two multiplicities divided by 27 times the intervening face weight, one term per intermediate face. All relevant leading coefficients are positive and reciprocal. At the first joint return the two possible orders each give the product of the three one-way coefficients. Each further interaction at these distinct stations would require another step. The code checks the product and total delay on every pair against independent propagation. The tests also propagate exact edge increments for the table above.

The smallest joint onset on the ten stations is 2/3159. With exact launch and mirror strength, absolute error 10⁻⁸ per raw mean gives at most 4×10⁻⁷ after the eight-arm comparison. A threshold of 10⁻⁵ separates the predicted zero and onset. These are precision requirements. A time bin or a finite detection threshold does not by itself specify an optical delay.

## 2b · A quantitative check before inferring area

Propose a static optical ball around 482. Assume the single replies are prompt radial round trips and the mixed response is a shortest crossing plus the two radial legs. Correct for instrument delays. Require **total error at most .2 of a central count per duration**, including binning. All ten optical radii then lie in [.9,1.1]. Every perimeter is at least 3.8.

Among ten unit directions in three dimensions some pair has dot product w≥1/6. Indeed their Gram matrix has trace 10, rank at most three, sum of squares at least 100/3 and nonnegative entry sum. If all off-diagonal entries were below h=1/6, summing (w+1)(w−h) over all entries gives at least 100(1/3−h). But the diagonal alone gives exactly 20(1−h), the same number, and some off-diagonal term must be negative.

For that pair let a,b be the optical radii. Suppose the optical length of the Euclidean chord in these polar coordinates is at most 1.1 times its flat length, for example if dσ²=da²+ρ(a)²dΩ² with ρ(a)≤1.1a throughout. The shortest crossing c satisfies

    c² ≤ 1.1² [(a−b)²+2ab(1−w)] ≤ 1.1² [.04+(5/3)1.1²] < 1.6².

Then a+b+c<3.8, a contradiction. [Lean](ChordRadius.lean) checks this last finite implication. This excludes that joint reading of the detector under the specified error budget without any synchronization or rate assumption about remote clocks.

**With ceiling bins alone, a flat counterexample survives.** Place ten stations at any ten vertices of a unit circumradius icosahedron. Every direct return takes two. All chords are longer than one and at most two. All perimeters therefore fall in (3,4]. A replacement on that unit sphere at chord length 1/2 from the first station gives a perimeter in (2,3]. The [test](test_chord_spokes.py) verifies this explicitly for the timing data. It does not reproduce the measured amplitudes.

This distinction matters for [the area experiment](angular_area.md). The mixed response carries information beyond the direct returns. The supplied field protocol has no measured bearing, calibrated delays or demonstrated coupling to the six-holder changes. The [guide bridges](../rest_reference/field_blind.md) have zero signed face incidence. No weight, contraction or absence of gravity follows from this timing comparison.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mod=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$mod.chord_spokes"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$mod.test_chord_spokes"
~~~
