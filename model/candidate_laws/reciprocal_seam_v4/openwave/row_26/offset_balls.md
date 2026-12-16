# Weighing a source with displaced regions

**Two enlargements can eliminate both unknown spatial moments.** The
centres need only bracket the original centre. On the tested stationary
guide, interpreting two such groups of registers as enclosing balls would
assign zero and positive energy to the same preparation, even allowing
signed density. A displaced control shows why the bracket matters.

[Inputs and counts](offset_inputs.json) · [Calculation](offset_balls.py) ·
[Bounds](offset_balls.json) · [Tests](test_offset_balls.py) ·
[Lean algebra](OffsetBalls.lean) · [Independent source detector](crossing_bit.md)

## 2a · Compare the same outcomes in six ways

Use the [six-holder experiment](crossing_bit.md) at entries 1235, 1544 and
21352, same release and seed, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The input file gives the named holders, order, slots and priorities, the
witness matrices, outcome order and both terminal histograms. The source
digests identify the preparation certificate and original simulated panels.
The pairing of 3 and 4 reports odd versus even. Compare it with the
simultaneous exterior letters on separate copies from the crossing detector.
Use the appointment just before B or one continuing record later, separately.

For a register outcome with m completions among the twenty uniform
possibilities assign ln(20/m). K below denotes the **change** in its
expectation. On the entire matched family, grouping by m gives the following
identities at both appointments. The [calculation](offset_balls.py) verifies
the coefficients before logarithms by exact matrix arithmetic.

| Record | Added letters beyond the central sign | K |
|---|---|---|
| 2 | none | c ln(7/3) |
| 3L, 3R | 2 or 5 | c ln(7/3) |
| 4 | 2 and 5 | c ln 3 − (b/2) ln(3/2) |
| 5L, 5R | 2 and 5 plus 1 or 6 | c ln 2 |

In particular R has c=0, b=1/4096. All its entries vanish except
K₄ = −0.000049495 nats to the shown precision. On each three-holder
panel even the full joint distribution of that sign and one extra letter
is unchanged. A [different comparison on only two holders](crossing_bit.md)
detects R.

## 2b · A conditional mass comparison without concentricity

Use a common flat rest section and the vacuum modular kernel of a
relativistic conformal field theory on a ball
([Casini, Huerta and Myers, Eq. 2.20](https://arxiv.org/pdf/1102.0440#page=10)).
This is a proposed calibration for both surface and volume readings. The
formula works in either spatial dimension. Applying it to these registers
requires a separate identification in each case. A curved background, a
different reference or a changing apparatus requires its own error bound.

Let the signed change in stress density be supported in the small ball of
radius r. Call its integral E, its first moment along the line of centres D
and its radial second moment M, all about the small centre. Use units with
light speed and reduced Planck constant one. For k=K/π the kernel gives

    r k₀ = r² E − M
    L k₋ = (L²−d²) E − M − 2d D
    R k₊ = (R²−e²) E − M + 2e D.

Here L and R denote radii, and the larger centres are at −d and +e,
d,e>0. Require L≥r+d and R≥r+e. Multiply the last two equations by
e and d respectively and subtract (e+d) times the first. This gives

    e L k₋ + d R k₊ − (e+d) r k₀ = A E,
    A = e(L²−d²−r²) + d(R²−e²−r²) > 0.

This [finite identity](OffsetBalls.lean) handles either sign of total energy.
Only the line within each triple must be shared. The two triples can use
different centres, axes, offsets and radii. They must enclose the same
source change on the same section.

On R, the first triple 2,3L,3R forces E=0. The second triple 4,5L,5R
forces E>0. Even independent positive rescalings of the six ideal readings
preserve this conflict. The proof excludes their joint identification on
that domain. The holder labels do not establish the spatial assumptions.

### What the finite counts resolve

Now require a common conversion for the six readings and the same geometry
across preparations. Since K₃L=K₃R=K₂ exactly, the first bracket forces E
to be one common multiple of K₂. Use two arms X and F. Set

    Vⱼ = Kⱼ(X) K₂(F) − Kⱼ(F) K₂(X).

Eliminating E from the second bracket gives V₄=p V₅L+q V₅R with
p=eL/[(e+d)r], q=dR/[(e+d)r] at that bracket. If V₄≤−u<0 and
both outer values are at least −m, then p+q≥u/m. This avoids dividing by
a nearly zero reading. The exact first-bracket equality follows from the
completion counts for any sample.

For 20 settings at two appointments, evaluate the scores from 2³⁸ simulated
copies per input. Apply a simultaneous 99% Hoeffding bound to 1,920 means,
scaling by each score's range. Propagate both signs through products.
Across all 40 comparisons even the smallest necessary weighted ratio p+q
exceeds **1.61** using R and **3.64** using Z. A common pitch giving 5/4
fails both tests. These are resolution checks on existing samples. They
include sampling uncertainty only. The exact sign argument above needs no
upper bound on the ratios.

### Controls and the missing measurement

Two unequal brackets recover E=1 for weights +2 and −1 at x=±1/4.
For opposite unit weights there, take the small centre at the origin and
the first two enlarged centres at y=±1. Move the four-holder centre to
x=−1/2 and put both final centres at x=0, y=±1/2. With radii 1,2,4,5
all inclusions hold. The second pair misses the four-holder centre.
The six readings divided by π are then 0,0,0,−1/8,0,0. This reproduces
the sign pattern at zero total energy.

Use matched light and clock marks on these same holders to locate the centres,
check inclusion and test whether the measured register is the ball algebra.
The [separate surface survey](../row_27/mark_phase.md) cannot supply those
marks across a change of registration. The kernel alone supplies no
[fixed-volume stationarity](https://arxiv.org/abs/1505.04753) or curvature.

From RER run both comparisons and the scalar checks with

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
for f in crossing_bit offset_balls
do
  .venv/bin/python -B -m "$m.$f"
  .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_$f"
done
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/OffsetBalls.lean
~~~
