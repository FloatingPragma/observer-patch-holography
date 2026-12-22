# Which group do the observers need?

**For the operations on Loom's calibrated code, identify transformations
that give identical outcomes in every allowed comparison.** The resulting
faithful image is \(S(U(3)\times U(2))\). The loop detector can even
see a common fifth-root phase that every hand sign misses. A separate
choice among global covering theories needs a stronger test. On these
records, counting short phase differences around the sphere gives false
positives for that inference.

[Local forcing](GAUGE.md) · [Gauge paper's proposed sweep](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1982)
· [Lean status of global selection](../../../Lean/Screen/SMStructureAdequacySurface.lean#L449)
· [Sweep proof](Sweep.lean) · [Checks](test_sweep.py)

## 2a · One loop tests the whole operator in its frame

On the first active write, follow the existing five-edge comparison
round corner 0, starting at its least home and visiting its smaller
ring neighbour first. The [reader](quotient.py) checks the ordered labels
\(1,0,5,1,5\) in all eight deliveries. The orientation sign is absorbed
in each pulse angle. Call the last crossing \(X\), and the product
of the preceding four \(R\). The complex detector means are
\(\mathrm{tr}(X_3 R_3)\) and \(\mathrm{tr}(X_2 R_2)\). Each angle is
the observed opening contrast in the chosen units. Its variation is
independent across seams conditional on admission to the first write.

Hold the last setting fixed. At the other four edges take zero or a
quarter turn in the traversal direction. The [exact certificate](quotient.json)
exhibits nine of the resulting products spanning the complex three-block
matrix space and four spanning the two-block space. Under the
[same algebraic reduction](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/algebra.py) the row
determinants are respectively 15 and 80 modulo 101. The square roots
and imaginary unit satisfy their defining relations there. Thus the
original minors cannot be zero. The complex trace pairing is
nondegenerate. Two operators giving the same means in every such
context must agree block by block. A common change of frame conjugates
the whole comparison and changes no trace.

These are settings in the support of the instrument. Exact target
angles have probability zero. If two continuous response laws differ
at one of them they differ on an open set of positive probability.
The certificate is a statement about identifiability given the other
four calibrated turns. The last native opening pulse itself has only
one parameter. We did not apply sixteen extra settings, reconstruct an
arbitrary unknown matrix from a single noisy report or assume an
observer can choose the draws.

For the [generated group](GAUGE.md) acting in that operator slot,
a covered operation remains invisible in all these contexts precisely
when its image on the code is identity. The kernel is exactly the
six elements of the gauge paper. The effective group is therefore
the quotient by the whole kernel. This uses the calibrated
representation and its phase reference. It does not prove that
arbitrary generated words occur as a single opening seam, nor
that these are all possible physical sectors.

## 2a · A check with no inferred trajectory

Use only opening contrasts and the separate noisy imaginary and real
two-block readings at the first write. The signed boundary sum
\(\Phi\) of the measured angles gives the proposed three-block determinant
\(e^{i\Phi}\). For the two-block trace \(b\), unitarity and the determinant
constraint give \(b=e^{-i\Phi}\bar b\). Therefore
\[
 \sqrt s\,\mathrm{Im}(e^{i\Phi/2} b_{\rm obs})
\]
is a unit normal residual conditional on those contrasts. The test
needs no hidden amplitude or link trajectory. Squaring it loses every
whole turn. Replace \(\Phi\) by zero or its negative to test sensitivity.

| Panel | Independent loop reports | Predicted phase χ² | Zero phase | Reversed phase |
|---|---:|---:|---:|---:|
| 80 homes | 168 | 145.48 | 195.81 | 238.45 |
| 320 homes | 648 | 661.93 | 866.99 | 867.74 |

The larger panel gives an upper-tail probability 0.344 under the
specified detector. The two alternatives each give less than
\(2\times10^{-8}\) under their own nulls. At 80 homes the zero-phase
control has upper tail 0.070. This supplementary test concerns a
projected determinant. Any branch choice gives the same squared residual.

[The longer comparison](sweep.json) uses the existing 24-write window.
Predict both complex block traces in each ring, oriented at its first
seam from the lower home. A control multiplies the entire return by a
fixed nonidentity fifth root of unity in that frame. This changes the
interferometer phase while leaving projective hand outcomes untouched.
On 15,552 L2 ring observations the smallest log advantage over the four
alternatives is 24,779 nats. This tests a detector calibration error.
It does not constitute four alternative sphere evolutions. The six
elements of the covering kernel change neither block.

## 2b · Can a whole-sphere sweep eliminate the other global forms?

Orient every face coherently. The determinant of the boundary of a
union of faces is the product of their determinants because internal
edges occur in opposite orientations. The following computation uses
that abelian identity. No large-loop probe was launched. For each
matched write the [reader](sweep.py) takes the three-block determinant
phase of edge \(e\) to be
\[
 \alpha_e(t)=z_e(0)+h\sum_{u<t}\mathrm{Im}\,\mathrm{tr}_3 E_e(u+1).
\]
Here \(z_e(0)\) is an actual contrast. The later electric means are
conditional reconstructions from the transfer history, checked against
the separately reconstructed matrix products. Only the first sweep
uses no dynamical replay. The coherently signed face sums
\(\Phi=C^T\alpha\) have total zero. Replacing each by its principal
angle gives \(\theta_f=\Phi_f-2\pi b_f\), and hence the index
\(w=\sum_f\theta_f/(2\pi)=-\sum_f b_f\).

| Sample | Matched writes | Apparent indices ±1 | Face sums outside the principal interval |
|---|---:|---:|---:|
| 80 homes | 57 | 26 | 656 of 2,394 |
| 320 homes | 96 | 27 | 4,120 of 15,552 |
| 320 without longest | 72 | 22 | 3,247 of 11,664 |

The original sums give a closed zero-winding alternative for every
write. At the very first write 136 of 648 L2 sums already cross the
cut. The independent Wilson cost average is 0.559 ± 0.019, compared
with an upper bound 0.5 if every eigenangle were within \(\pi/3\).
This is a detector check against one small-turn criterion. A small
projected cost by itself cannot bound turns hidden by projection.

### The missing implication is testable in principle

For the order-\(k\) subgroup of the six-element kernel put
\(n=6/k\), with \(k=1,2,3,6\). The primitive character is \(z^k\)
and its nth power is the observed determinant \(z^6\). Let a closed
sweep of that character have true increments \(\phi_f\) and winding
\(m\). Then \(w=nm-\sum b_f\), where here \(b_f\) is the integer
removed from \(n\phi_f\). **If both \(|\theta_f|<\pi\) and
\(|n\phi_f|<\pi\) for every face**, \(w=nm\). One certified
\(w=\pm1\), or two certified values with an integer combination of
one, would select \(k=6\) from the four. The [Lean proof](Sweep.lean)
also gives a uniform sufficient bound \(|\phi_f|<\pi/6\).

The converse safeguard matters. Suppose a list of strictly principal
angles sums to \(2\pi\). For any \(n=2,3,6\), subtract \(2\pi\)
from one positive angle before dividing all angles by n. The resulting
primitive increments each have magnitude less than \(\pi\), sum to
zero and give exactly the original powered phases. One powered step
crosses the cut. The Lean theorem **aliases** proves this even when
every observed step looks small. Reversal covers negative winding.

A physical application requires a continuous deformation witnessed by
the same transport law, with a bound on its lifted increments from an
independent calibration. For example, a separately established
integrated squared curvature bound \(E_f\) would give
\(|\int_f nF|^2\le A_f E_f\) by Cauchy–Schwarz. It would suffice to
bound each right side strictly below \(\pi^2\), including errors.
A fitted smooth interpolation or a declaration that every observed
increment takes the short arc would build in the needed premise.

[Port period and six-axis comparison](PERIOD.md) · [Full sweep numbers](sweep.json)
