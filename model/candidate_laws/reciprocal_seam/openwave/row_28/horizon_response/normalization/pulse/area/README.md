# Which angular labels can represent one sky?

[Four stops](ruler/README.md) exclude the entropy of the first failure as the full stationary entropy in the tested comparison.

[The interior survey](bearings/README.md) recovers the bearings from returned directions in a calibrated optical geometry.

**A single stored label can answer all twelve port questions with
conditional sign contrast 0.79465447. This is the maximum.** At
that limit the labels have to denote the twenty triangular faces.
Twelve acceptance rates and eight additional sign comparisons then
fix every face probability at **1/20**.

A second test distinguishes this record from an area measurement.
A uniformly sampled point inside one whole face gives a shorter
mean sign than a report of its centre. The [pulse flags](../README.md)
also fail the test for selecting their own area fraction on a round
sky. Neither result calibrates an area in Planck units.

[Design](DESIGN.md) · [Instrument and exact bounds](read.py)
· [Rates](record.json) · [Checks](test_area.py) · [Scalar proofs](Area.lean)

## One record before the question

Use the [twelve calibrated colour directions](../../../../record_ball/recovery/ports/README.md)
at observer 0, a = 1597151118, with b = 1597151106, j = 1597150785
and spare 1597150787. Release **20261203-electric-seams-v1** supplies
the enrolled path in both Level 202 surveys. The free-pulse run
**level202-r3000** has manifest SHA-256
**4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**.
The [archived comparison](../../../../record_ball/recovery/ports/cover/README.md)
on **level202-r7904** has one angular cover with the same incidence
list. Its manifest SHA-256 is
**c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**.
The exact regular angles here use the declared calibration. The
archived covering count alone cannot give those angles. The joint
measurements below are calculated follow-ups.

In the original experiment the probe preparation depends on the
requested port i. The 01 result has probability 1/4, and the three
mean signs at home on that outcome form the unit vector $n_i$.
The means refer to separate trials of the three calibrated sign
readings. All four probe outcomes count in the denominator.

For the new experiment commit one classical label **before** the
port question. Let that label select which ports receive a yes.
Keep the same calibrated signs at home, independent of the question,
with conditional mean vector w for each label, $|w|≤1$. Include all
classical information used to give the answer in the label. Private
randomness for each potential question can be sampled ahead of time.
This tests a common classical selection of trials. It excludes a new
interrogation of a retained quantum probe after the question.

For each i measure the yes fraction $p_i$ and the sum $v_i$ of the
home signs on yes trials **per initial trial**. Require $p_i=1/4$.
The contrast is the average of $n_i·v_i/p_i$ over the twelve ports.

## Why exactly twenty answers win

For a label accepting a subset S, put $s=\sum_{i∈S}n_i$. With
$D=\sqrt{3+6/\sqrt5}$, the sharp bound is

$$
w·s-|S|/2 ≤ |s|-|S|/2 ≤ D-3/2 .
$$

The [integer enumeration](read.py) checks all 4,096 subsets.
Each $|s|^2$ is $a+b/\sqrt5$ with integer a,b. The twenty triangular
faces alone attain the upper bound. Every other subset has score
below 0.753, leaving a gap above 0.13. Averaging gives

$$
\sum_i (n_i·v_i - p_i/2) ≤ D-3/2 .
$$

Hence the maximum contrast is $D/3$. The original port-dependent
preparations score 1.5 on the left against a ceiling below 0.884.
Even absolute errors of 0.03 on each projected sum and each acceptance
rate leave a contradiction. If a common experiment falls short of the
ceiling by ε, the chance of a nonface answer is at most ε/0.13.
The exact identification below uses equality.

At equality every label of positive weight accepts the three corners
of a face f and has $w=u_f=\sum_{i∈f} n_i/D$. Labels with the same
answers are grouped. This conclusion used no bound on the number of
labels. It permits point bearings on an arbitrary carrier.

### Realize the maximum and check the weights

Pair the twenty face directions into ten antipodal axes. Choose one
axis uniformly before the question. On the same balanced opening
rotate the partner and use the [full probe exchange](../../../../record_ball/recovery/screen/README.md).
The two unnormalized tables at home are $(I±u_f·σ)/4$ conditional
on that choice. Record the face selected by the sign. Answer yes
exactly for its three ports. The code propagates the exchanges and
checks $p_i=1/4$ and $4v_i=(D/3)n_i$ for all twelve i. This construction
supplies the ten settings, the random choice and the disclosure.
It establishes attainability.

An independent reader can infer the weights from the output. Let
$q_f$ be the frequency of each winning face. The twelve equations
$\sum_{f∋i} q_f=p_i$ have rank twelve, leaving unequal alternatives.
Use the following eight ordered pairs (i,j), reading the home
projection along j on the trials accepting i.

    (0,1) (0,4) (1,0) (1,4) (2,0) (2,4) (3,1) (3,4)

The extra rows are
$D n_j·v_i=\sum_{f∋i} q_f\sum_{a∈f}n_j·n_a$.
The resulting determinant reduces to **8 modulo 11** on substituting
3 for $1/\sqrt5$, valid since $5·3²=1$ modulo 11. Thus it is
nonzero in the exact calibration. The uniform solution verified by
the probe is unique. Eight is the least number of additional scalar
linear constraints on the twenty weights when only the twelve
acceptance rates have been imposed. The measurement uses no individual
face counter in this inversion.

## A direction versus the area it labels

Here is a distinct hypothesis the observers can test. Suppose the
trials sample proper area uniformly on a round horizon. Each direction
n gives the same local sign response, transformed by rotations.
Rotations around n then force that mean to be $b n$ with common
$|b|≤1$. A passive selection accepts with probability $p(n)$ in
$[0,1]$, without changing that response. For a selected fraction f
and conditional mean x,

$$ |x| ≤ 1-f . $$

Indeed take the height z along the mean, reversing the axis for
negative b. Heights are uniform on $[-1,1]$. For $t=1-2f$,

$$
z p(n) ≤ t p(n) + \max(z-t,0),
\qquad f |x| ≤ t f + (1-t)^2/4 = f(1-f).
$$

A cap attains the bound for unit response. It applies also to curved,
disconnected or overlapping masks considered separately. Rotation
covariance here is a hypothesis about the physical response to a
bearing. It is stronger than the finite port symmetry.

* **First pulse flag.** On the four-probe record the first change
  selects $f=\sin^2(h/2)/2$ and a unit sign along −X. The measured
  directional sum exceeds the mask bound by $f^2$. For Near and
  Far these differences are about $8.85×10^{-13}$ and $1.35×10^{-16}$.
  The strict result follows for every positive h in the calibrated
  intervals. It uses the exact rank-one flag implication. The phase
  uncertainty by itself gives no experimental resolution of that
  small difference.
* **One face.** Treating the winning face as a passive selection of
  1/20 of the physical sky would require length at most 0.95, while
  the winning label gives 1. A uniform unresolved spherical triangle
  with the same corners and unit response gives **0.94312463**.
  On two independent copies in that face, the home odd probability
  $(1-|x|^2)/4$ is **0.027629** for the triangle and zero for its
  centre. An absolute error below 0.013 separates them. This is a
  possible discriminating comparison on a separately identified
  angular survey.

For the last number, integrate the unit direction over the triangle.
The vector area equals half the boundary integral of $n×dn$.
Each shorter arc contributes its length $\arccos c$ times its unit
plane normal to that integral, with $c=1/\sqrt5$. By symmetry the
sum points to the centre. Each inward normal has projection
$\sqrt{(1-c)/(3(1+c))}$ on that centre. Divide by twice the solid
angle $π/5$. A separate numerical integration projects points in a
planar triangle onto the sphere and checks the result.

## Which area would close the normalization?

On the [regular horizon interpretation](../../README.md), one such
triangular sector of measured proper area $A_f$ and solid angle
$π/5$ gives $Λ A_f=3π/5$. On the ordinary coupling branch, an
independent sector entropy $S_f=A_f/(4ℓ_P²)$ would equivalently give
$Λℓ_P²=3π/(20S_f)$. The [finite entropy implication](../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean)
compares variations with a specified edge term. The [area formula](../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean)
requires the readback of the physical area. A differential alone
leaves a constant undetermined.

If every Level 202 primitive address occurred equally often and
each had a fixed unique winning label, the measured weights would
force $4^{202}$ addresses per face. If one such class realizes
the same angular sector with the additive [calibrated proper cell area](../../../../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex),
then $A_f=4^{202}P_\starℓ_P²$ gives the proposed absolute value.
These conditions are substantive. In the working instrument the
**same** home address receives all twenty labels. Independent assays
there agree on the label with probability 1/20, whereas a deterministic
address label would repeat with probability one. A code may report
a region's centre instead of averaging its bearings. Such a code
would need its own comparison with the physical region.

Run from RER.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization.pulse.area
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.read" | cmp - "$d/record.json"
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Area.lean")
~~~
