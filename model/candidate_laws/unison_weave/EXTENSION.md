# Completing the three measured directions of a face

**1 · Reversible operations and 2a · Conditional signs.** For the Weave candidate, give home 0 and the last receiver the labelled [cell incidence](../../executable_model/carrier.py), the order of one triangular face and the ideal sign probabilities in the [three-write experiment](HANKEL.md). Within the generated current there is **exactly one extension of the three sign slopes to twelve labelled slopes that implements all proper cell turns by inner conjugation**. The other nine matrices need not be supplied. The theorem assumes the Weave response class and this covariance requirement. The final OPH law remains open.

The consequence is a prediction for the probability of a sign after a coherent sequence with a specified generated action. Weave has three native pulse types. The result concerns their supported compositions. It supplies neither nine further contacts per write nor a propagating gauge field. The [eight settlements](manifest.json) contain only two qualifying three-write signs even before binning. The [numerical check](extension.json) uses ideal probabilities calculated on the law. It is separate from the [responses tested on the delivered histories](RESPONSES.md).

## The observable input

Use L1 home 0, two quiet writes from preparation then a strict read without exchange, ordered by its own contacts. Use the configuration in [HANKEL.md](HANKEL.md), local order \(a,b,c=5,1,0\) and positive local contrasts. Keeping the double at home 0 in the first two writes permits all those signs. On the last write the strict repair and the subsequent single pairs also permit them. Average over independent half-normal magnitudes in each of five intervals per slot. Keep the comparison pattern fixed and integrate out subsequent meter values.

Let \(M(x)\) be a nonsingular-at-zero 24 by 24 minor of positive-sign probabilities, with prefix columns, suffix rows and signed middle angles \(x\). Use the degree-two trigonometric dependence per angle to interpolate zero and the slopes from bin averages. In the ideal Weave class the [rank and similarity argument](HANKEL.md) gives
\[
 A_j=\partial_j M(0) M(0)^{-1}
     =E\,\operatorname{ad}_{X_j}\,E^{-1},\qquad
 X_j=i(P_j\oplus -Q_j).
\]
The two factors are rank-one orthogonal projectors on the triplet and doublet respectively. The commutator acts on the balanced Hermitian matrices. The matrix \(E\) is unknown and need not be orthogonal. All three slopes together generate the faithful [twelve-dimensional Lie algebra](ALGEBRA.md). We use the known representation class, with the native signed angle calibration. A rank tally alone does not imply it.

## Recovering the two factors in the sign coordinates

[The decoder](extension.py) takes only the three \(A_j\), their labels and the seams. The following operations commute with a common change of the sign coordinates.

1. Generate the Lie span by brackets and orthonormalize it for \(-\operatorname{Tr}_{24}(AB)/10\). This is \(-\operatorname{tr}_5(XY)\) by expanding the two commutators on all complex matrices. The generators are traceless and the one discarded line commutes. For such a basis \(B_k\), put \(\mathcal C(Y)=-\sum_k[B_k,[B_k,Y]]\). On the centre, triplet ideal and doublet ideal its eigenvalues are \(0,6,4\). Indeed for a trace-orthonormal Hermitian basis of \(d\) by \(d\) matrices the completeness identity \(\sum T_k Z T_k=\operatorname{tr}(Z)I\) gives \(2dZ-2\operatorname{tr}(Z)I\) for the double commutator sum. Scalar terms vanish.
2. Project each slope to \(A_j^{(3)}=\mathcal C(\mathcal C-4)A_j/12\) and \(A_j^{(2)}=\mathcal C(6-\mathcal C)A_j/8\). The common remainder \(Z\) represents the commutator with \(i\,\operatorname{diag}(I_3/3,-I_2/2)\). Its \(+5i/6\) eigenspace \(W\) in the complexification consists in carrier coordinates of the upper-right 3 by 2 block. On \(W\) recover
   \[
   p_j=I/3-iA_j^{(3)}|_W\simeq P_j\otimes I_2,\qquad
   q_j=I/2-iA_j^{(2)}|_W\simeq I_3\otimes Q_j^{T}.
   \]
   The transpose comes from right multiplication. Both identities use one similarity. An arbitrary numerical basis for \(W\) can make these idempotents non-Hermitian.
3. The restriction \(Y\mapsto-iY|_W\) on the current is injective. A block pair acting trivially on every rectangular matrix must consist of equal scalars, which tracelessness removes. Thus each recovered sum \(p_j+q_j\) determines a unique slope in the **original** sign coordinates by solving a linear system in the bracket basis.

## Why two fifth turns are forced

Consider a cell rotation fixing \(a\) and taking \(b\) to \(c\). Any inner implementation acts by block unitaries. Its fifth power centralizes the three generators since it returns every label. These generate the whole current, so the fifth power is scalar on each block. The common phase on either block has no effect on conjugation. Work in one factor, taking the conjugate action for the transposed doublet, and normalize the turn \(T\) to act as identity on the ray at \(a\).

Use unit representatives \(a,b,c\) in this factor with \(\langle a,b\rangle=\langle a,c\rangle=\sqrt{x}>0\). Write \(b=\sqrt{x}\,a+\sqrt{1-x}\,u\) and \(c=\sqrt{x}\,a+\sqrt{1-x}\,v\). Then \(Tu=v\), \(T^5=I\). For the three ray projectors \(D_a,D_b,D_c\), the required matrix element is
\[
 r=\langle u,v\rangle
 =\frac{\operatorname{tr}(D_aD_bD_c)/x-x}{1-x},
 \qquad x=\operatorname{tr}(D_aD_b)=\operatorname{tr}(D_aD_c).
\]
Divide the six-dimensional trace by the multiplicity, two or three. This ordered triple trace retains phase information.

For order \(5,1,0\) put \(t=1/\sqrt5,\ h=(1+t)/2,\ \zeta=e^{-2\pi i/5}\). The three native rays give

| Factor | \(x\) | \(r\) |
|---|---:|---:|
| Triplet | \(h^2\) | \((2h\zeta+(1-h)\zeta^2)/(1+h)\) |
| Transposed doublet | \(1-h\) | \(\zeta^2\) |

To check these expressions directly, the ordinary and twisted axis triples have off-diagonal dots \(t,-t\) and positive determinants \(d_\pm=(1\mp t)\sqrt{1\pm2t}\). Multiplying the [three projectors](extension_check.py) gives ordered traces \((1+3t-i d_+)^2/16\) and \((1-3t-i d_-)/4\). Substitution gives the table. Cyclic orders preserve it and reversal conjugates it.

In the doublet \(a^\perp\) has dimension one and the multiplier is \(r\). In the triplet \(r=\langle u,Tu\rangle\) is a convex combination of fifth roots of unity. The table puts it strictly inside the line segment joining two neighbouring roots \(\zeta,\zeta^2\). This is an exposed edge of the regular pentagon. Only those two spectral values can occur with nonzero weight, and both must occur. They exhaust \(a^\perp\). Since \(|r|<1\), \(u,v\) are independent, and
\[
 Tu=v,\qquad Tv=(\zeta+\zeta^2)v-\zeta^3 u
\]
fixes the entire action there. The implementation uses the maps \(F=(I-D_a)D_bD_a/\sqrt{x(1-x)}\), \(G=(I-D_a)D_cD_a/\sqrt{x(1-x)}\) from \(a\) to \(u,v\). It acts on the orthogonal pair \(u,v-ru\) using the displayed equations. For adjoints of \(F,G\) reverse the projector factors before changing basis.

Repeat with \(b,c,a\). These two rotations generate all proper cell turns. The orbit of \(a\) reaches \(c\) by a turn about \(b\), then every neighbour of \(a\) by its stabilizer. Conjugating the stabilizer gives the same property at each reached vertex. Connectedness gives twelve vertices, each stabilizer has at least five elements, and there are only sixty proper turns. Hence all images are forced. Existence follows independently from the [explicit fifth turns](ALGEBRA.md) of the Weave realization. Computationally we propagate the two recovered conjugations along the labelled incidence and check every repeated image. This proves uniqueness of the slopes, leaving lifts by block phases unspecified. It does not assert that the native schedule itself has sixty symmetries.

## A finite comparison and its limit

[The check](extension_check.py) builds \(125^3\) ideal probabilities from just the three local pulse matrices. It uses intervals \([k,k+1)\) for \(k=0,\ldots,4\) to improve conditioning over narrower bins. The baseline minor has condition number about 1,059. After inferring the twelve slopes, and only then, the check imports the [full menu](../chime/ports.py). For the nine omitted labels it compares \(A_jM(0)\) and \(\exp(0.73 A_j)M(0)\) with direct differentiation and a finite pulse respectively. Maximum absolute discrepancies are below \(3\times10^{-11}\) in the [saved calculation](extension.json). These are numerical errors on the probability law. Rare bins and inversion of the minor would require independent error control on measured probabilities.

Exchanging labels 4 and 7 preserves all three inputs and the **entire** twelve-port trace Gram, since they are opposites. It violates the required cell covariance and changes one predicted probability by 0.451. Without that covariance the contacts alone would not distinguish these dictionaries. [Tests](test_extension.py) also change the sign basis and incidence labels, reverse face order and reject a full-rank triple with the wrong face overlaps.

To interpret a finite pulse comparison within Weave, replace the middle write by a coherent sequence implementing its generated action. Use a number of middle writes congruent to one modulo twelve so the central clock phase agrees. Keep odd allocations in place until the last middle write, then move the vacancy to the neighbour as in the three-write preparation. The [word and support argument](ALGEBRA.md) permits every open neighbourhood of the required angles modulo \(2\pi\) in this context. Exact angle lists have probability zero. Comparing final signs on sufficiently narrow recorded neighbourhoods is an observer test. No such nine-pulse panel was taken on the eight settlements.

~~~sh
python -m model.candidate_laws.unison_weave.extension_check
python -m pytest -q model/candidate_laws/unison_weave/test_extension.py
~~~
