# Can the far pair share the two score bands?

**One extra pair effect generates the entire triple algebra.** This
strengthens the [invariance test](score_algebra.md) when all comparisons
inside each band are retained. With a different terminal instrument the
observers can still infer all four score frequencies and the vertex
pressure from the same trials. The first measurement then reduces the
contrast of the second.

[Exact test](test_pressure_algebra.py) · [Survey reference](survey_kernel.md) ·
[Entropy comparison](coherent_slope.md) · [Other-region test](overlap_pressure.md)

## 2a · What the restricted observer can miss

Use the Level 4 follow-up on 288–291–290–481–483–480 indexed 0…5,
release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Keep equal charges, fixed exterior and aligned colours. Stop just before
B on 01,23,45, counting continuing records including waits. Use fresh
copies. On 123 let X be the swap of 291 and 481 and P=(I−X)/2.
These holders' match probability c in a shared random basis from the
[four settings](one_visit.md) has effect (I+X)/4. Thus p₁₃=1−2c.
After a preceding A visit the [vertex reading](overlap_pressure.md)
at 290 is p₁₃ plus the ordered correction. The active face pressure
uses a different pair.

Let L,H project on the two mixed score sectors in increasing order.
Write F for the flag q<3/2. The swap X interchanges L and H. Choose a
unit v in L, for example √3 L|100⟩ with letters numbered from zero.
Supply the two launches (v ± Xv)/√2. All comparisons retained by F
agree because the cross term disappears. Yet the far odd probabilities
are zero and one, and the match rates are 1/2 and zero. Even a nonlinear
estimate from perfect restricted data must err by at least 1/2 on one
arm. The constant estimate 1/2 attains that worst error. A .01 error
per match probability easily resolves the raw control.

## 1 · Why even weak extra access changes the algebra

The block algebra contains every matrix within each of the 18 and 9
dimensional bands. The part B=FP(I−F) satisfies BB†=L/4 and B†B=H/4.
Take any nonzero entry of B. Multiplying on both sides by within-band
matrix units moves this entry to any desired cross-band position and
isolates it there. Taking adjoints gives the reverse positions. Hence
the unital algebra closed under products and adjoints contains every
27 by 27 matrix. The argument needs only one nonzero cross-band entry,
so it applies to the match effect and to any nonzero gain on that effect
added to a block-diagonal observable.

This conclusion assumes **all** within-band operators. Four frequencies
alone do not generate those operators. A list of separate experiments
need not be closed under products. On the survey reference the full
algebra has the [different coherent slope](coherent_slope.md). The
restricted generator βq plus a constant therefore cannot cover this
larger set of comparisons.

## 2a · One joint terminal protocol

Supply a coherent binary instrument with the same hit probability c.
With E=I−P its two measurement operators are

    hit = E/√2,       miss = P + E/√2.

These are the positive square roots of the hit and miss effects. Keeping
two individual colour records would implement a different disturbance.
Immediately read the four ordered score bins on that triple. Pool both
first outcomes, keeping every trial. The symmetric and alternating
probabilities stay fixed. For mixed frequencies l,h and second readings
l′,h′ the exact rule is

    h′+l′ = h+l,        h′−l′ = (h−l)/√2.

Indeed X reverses the ordered correction D = √3(H−L)/2. The meter
preserves the parts diagonal in X and multiplies the other parts by
1/√2. Hence on arbitrary inputs the single set of trials recovers
the original four frequencies and

    T₂ = 1−2c + √(3/2)(h′−l′).

For absolute error ε per rate the vertex error is at most 4.45ε.
At ε=.005 this separates the [survey prediction](overlap_pressure.md)
+.02739 from the early-flag control −.04988, allowing errors on both.
This is a required precision with the meter calibrated. The inversion
recovers means. It gives neither simultaneous sharp answers nor the
entropy of a coherent triple from four counts.

**Sharp contrast limit.** Require the exact match effect on all inputs.
On the mixed sectors ask for a joint flag with signed mean u(L−H)
where u≥0. In the two-dimensional space of the two launch vectors
above, X is diagonal and L−H interchanges the vectors. The flag contrast
is the off-diagonal element of its signed effect. Group the joint
outcomes according to hit or miss. In either group the difference of
the two positive flag effects has off-diagonal magnitude at most the
geometric mean of the group's two diagonal probabilities. This follows
by bounding each positive matrix entry and using Cauchy–Schwarz over
the two outcomes. Hit has diagonals (1/2,0), miss has (1/2,1). Thus
u≤1/√2, attained above. A sharp swap read instead has diagonals
(1,0) and (0,1), forcing u=0. Recording a sharp band first likewise
reduces P to the mean of the three odd projectors.

## 2b · Scope

The meter is supplied and its first effect already lies outside the
restricted algebra. Joint estimation alone cannot identify the
physical regional entropy, a common geometry or the stress in the
Einstein comparison.

~~~sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_pressure_algebra
~~~
