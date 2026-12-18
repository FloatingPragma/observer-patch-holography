# The loop ruler after discarding the detector phase

**2a · Observer measurements.** Use the [same first-write hexagons](RULER_PLAN.md)
delivered to homes 0 and 79 or 319. Keep the radius R of the two noisy
doublet quadratures. The comparator settings still specify the paths,
but the detector needs no phase reference. The resulting local distance
is round on a smaller scale. **Antipodes are indistinguishable.**

[Calculation](blind.py) · [Scores on every delivery](blind.json) ·
[Independent checks](test_blind.py)

## What remains measurable

Let \(x,n\in S^3\) be the [two half paths](ruler.py) and \(t=x\cdot n\).
The noiseless complex reading has modulus \(a=2|t|\). Equivalently
\(a^2=1+\operatorname{tr}(R_x^\top R_n)\) for the corresponding
three-dimensional rotations. Any sign conventions for the two lifts
give the same prediction. The code uses neither the common phase nor
the corrected real reading. Each real quadrature has independent
Gaussian noise of variance 3. Integrating its joint density over the
detector angle gives the Rice law

\[
 f(r\mid a)=\frac r3 e^{-(r^2+a^2)/6} I_0(ar/3),\qquad
 I_R(a)=E_a\left[\left(-\frac a3+
 \frac R3\frac{I_1(aR/3)}{I_0(aR/3)}\right)^2\right].
\]

At \(t=0\) the density is even and differentiable in t and its first
derivative vanishes. There is zero ordinary first-order sensitivity
there. At \(|t|=1\) every tangent has zero derivative of t.

## Exact supremum for the supported questions

For \(v\perp x\) the information from a fixed question is
\(4 I_R(2|t|)(n\cdot v)^2\). At fixed t the squared dot product is
at most \((1-t^2)|v|^2\), attained with the tangential part of n
parallel to v. Thus the [spacetime paper's](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
maximal single-question prescription in **prop:ruler** gives

\[
 d\ell^2=L^2 C |dx|^2,\qquad
 C=4\max_{0\le t\le1}(1-t^2)I_R(2t).
\]

In a hemisphere \(x=(\sqrt{1-|u|^2},u)\) this has the same local
shape \( |du|^2+(u\cdot du)^2/(1-|u|^2)\). Globally the full magnitude
menu determines \(xx^\top\) by its quadratic forms and thus lives on
real projective three-space. It cannot supply the signed radial answers
of the paper's paired clock.

**Support matters.** One triple of rotations about axes A, B, D
in that order reaches exactly the rotations Q satisfying
\(D\cdot Q A\in[-3/5,1]\). Indeed rotating A around B sweeps
\(1/5+(4/5)\cos\theta\) in this coordinate up to a phase shift,
since every pair of different axes has dot product \(-1/\sqrt5\).
Rotating last around D fixes the azimuth, and rotating first around A
sets the remaining twist. Both quaternion lifts occur by shifting an
angle by \(2\pi\).

For a fixed last axis D and any target, at least one first axis A or B
suffices. Otherwise the unit vector \(Q^\top D\) would have dot product
below \(-6/5\) with \(A+B\), whose norm is
\(\sqrt{2-2/\sqrt5}<6/5\). Both orderings of the first two axes occur
independently on both halves, as checked by the twelve path labels
at each level. Apply the same argument to the inverse reference path.
The six first-write contrasts on a given ring are independent normals
with full support. This proves the **support** assertion under pooling
of common calibrated frames. Exact repeats of continuous settings have
zero probability. No controller selected optimal directions here.

**Quadrature.** Substitution \(w=r^2/6\) leaves the Laguerre weight
\(e^{-w}\). Orders 48, 96 and 192 and a scan followed by local refinement
give \(t_*\simeq0.635220\), \(C\simeq0.284731\) and
\(\sqrt C\simeq0.533601\). These are numerical estimates. The 600 L2
settings have mean \(4(1-t^2)I_R(2|t|)=0.182934\). Even this factor is
for the best tangent at each setting. Each observed question alone
has rank at most one.

## Measured differences

All entries are log likelihood gains in nats for \(a=2|x\cdot n|\).
The constant amplitude fitted on the 120 L1 readings was 0.92953.
Refitting allows one common amplitude in [0,2] on each reporting panel.
The last two columns omit the vector part and the scalar part of the
dot product respectively.

| Panel | Readings | Zero | L1 constant | Refitted constant | Scalar only | Vector only |
|---|---:|---:|---:|---:|---:|---:|
| L1 | 120 | 2.49 | 1.32 | 1.32 | 0.01 | 1.63 |
| L2 | 600 | 25.64 | 8.97 | 4.81 | 3.09 | 17.83 |
| L2 without L2-6093 | 450 | 20.69 | 6.31 | 1.84 | 1.30 | 14.40 |

The constant fit maximizes likelihood in squared amplitude. Concavity
follows from the series for \(I_0(\sqrt z)\). Its logarithmic derivative
is the average of \(1/[4(k+1)]\) with weights proportional to
\((z/4)^k/(k!)^2\), decreasing as weight shifts to larger k.
A one-place cyclic shift of the reference list within each run loses
14.37 nats on L2. Antipodal substitution loses exactly zero. L2-9093
alone favours its fitted constant by 1.15 nats. The separate detector
errors are independent conditional on the design even where rings share
settings. This retrospective check establishes neither a physical
length unit nor a spacetime interpretation of the preparations.

~~~sh
python -B -m model.candidate_laws.unison_loom.blind
python -B -m pytest -q model/candidate_laws/unison_loom/test_blind.py
~~~
