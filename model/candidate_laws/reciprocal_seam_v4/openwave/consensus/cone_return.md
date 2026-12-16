# Which projected readings form a sharp pulse?

**A measured lag and evenly spaced delays give exact cancellation in the interior.** With one fixed set of 24 directions the cancellation can hold on three orthogonal axes and fail on a diagonal. This separates a prediction of the field comparison from a physical measurement of distance.

[Signed bins](cone_return.json) · [Replay](cone_return.py) · [Checks](test_cone_return.py) · [Finite proof](ConeReturn.lean) · [Earlier two-bin test](../row_27/angular_pulse.md)

## 2a → 2b · Repeat the contact, then change the projection

Use the [single-mark reader](screen_return.md) with H=26, central taps 54…57 and two continuing writes per sweep. After the common gate orientation is fixed, the imaginary part of W is −½ at lag +1 and zero at every other nonnegative lag. Reverse order denotes complex conjugation. The [guide formula](../row_28/guide_current.md) gives this for arbitrary horizon. Erasing the order removes the comparison.

Let h=1/N be the supplied delay per sweep. Choose a direction of separation, length R=mh and J projected midpoints uᵢ=−R+(2i+1)R/J. These are weights and shifts applied when combining records. They are not observations of places. The imaginary part of the [normalized field comparison](../row_28/current_field.md) acts on a test f by

    S(f) = N/(8πJ) Σᵢ [f(uᵢ−h) − f(uᵢ+h)].

This uses the distributional normalization πN and the angular convention 1/(4π²). For J=md, uᵢ+h=uᵢ₊d−h. [Finite cancellation](ConeReturn.lean) leaves

    S(f) = 1/(8πR) Σₐ [f(−R+eₐ)−f(R+eₐ)] / d,
    eₐ=(2a+1−d)h/d,     0 ≤ a < d.

The centroids are exactly ±R. Each group has variance h²(1−1/d²)/3. Only d=1 gives point evaluations. The total weights are ±1/(8πR), and twice the imaginary part gives the commutator divided by i in this convention. For bounded second derivative the error from replacing each group by its centre is at most h²(1−1/d²)‖f″‖∞/(24πR) in the combined answer.

For one choice N=J=12 and m=3,4,6,12, the [replay](cone_return.json) uses all measured lags through 26. It reports times in sweeps and weights in units of N/(8π). The positive-time groups have magnitudes 1/3, 1/4, 1/6, 1/12 and means 3,4,6,12. At m=12 the reading at sweep 10 cancels. Keeping only replies after each local launch gives exactly the same nonzero contribution there as at sweep 12. Doubling the weight of both extreme directions and renormalizing instead leaves +1/14 at sweep 10 and −1/7 at sweep 12. The positive-lag restriction is the [causal control](../row_27/angular_pulse.md). A pulse derived by reversing the comparison order is insufficient evidence for a signal delivered between two stations.

## One shared set of directions

Let projections come from a common set of unit directions ν and positive weights of total one. For a separation vector x set u=ν·x. Use the linear and cubic tests over the full sampled interval. Then

    S(t³)/S(t) = h² + 3 xᵀ M x,      M = Σ w ννᵀ,     tr M=1.

On three orthogonal axes of length R the average ratio must be R²+h². For the midpoint groups above every axis would instead give R²+h²(1−1/d²). Thus the exact finite midpoint grid cannot be silently rotated into three identical measurements on a single fixed sky. At least one cubic ratio must differ by h²/d² or more.

A common finite sky can still give three narrow returns. For R=2h take the 24 signed cyclic permutations of

    (1/2−1/(2√2), 1/2, 1/2+1/(2√2)).

Every vector has length one and M=I/3. Every axial group has three equal weights at offsets 0,±h/√2 about its centre. The cubic ratio is 5h². Now use the same directions on the reserved bisector (1,1,0)/√2. The cubic ratio remains 5h², yet a negative atom at **t=h/2** survives with a third of the axial group weight. Equal low moments miss this failure. The result concerns this finite angular sample. It places no such obstruction on a uniform angular limit.

## What would establish a physical light front?

Identify independent sends and receptions at the interior and edge appointments and compare actual responses to a local intervention. Preserve the distinction between [a station's early replies](../row_26/early_ruler.md) and a sum with supplied angular delays. For gravity the same source must affect the light and free-motion comparisons with independently derived strength. A 1/R field coefficient alone supplies neither a source law nor a measured acceleration. See the [unchanged-front control](../row_27/field_front.md).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.cone_return"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_cone_return"
~~~
