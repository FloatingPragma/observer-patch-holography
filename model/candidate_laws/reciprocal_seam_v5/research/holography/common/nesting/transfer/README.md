# From independent observer comparisons to the finite Einstein bound

**2a → 2b.** [`Return.lean`](Return.lean) invokes OPH’s [`small_ball_tensor_bound`](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175). The new part states the comparison to supply in place of an assumed stationarity residual. It does not supply a missing detector reading.

## A minimal test for one ball

Fix one rest frame, a ball, a reference and the source intervention. At constant proper volume measure the area **loss** $L$ and a corrected entropy response $q$ on separate matched cohorts. For a radial family one can instead measure the normalized volume deficit and use [its proper radial derivative](../volume/README.md#deriving-the-test-from-two-volumes). Let $b>0$ be the independently measured area loss for an ordinary calibration and $q_*>0$ its entropy response. Fix $\eta=q_*/b$ before the test. The quantity to compare is
$$
 bq-q_*L .
$$
It requires no absolute normalization of area or entropy if each instrument retains the same units and calibration. An inferred $L$ defined by $q/\eta$ cannot test this equation. If the ordinary calibration has uncertainty, propagate its allowed ratios through the comparison. The Lean statement uses a fixed ratio.

On the [binary comparison](../../loggate/README.md), $q=\ln(m_1/m_0)$ applies to the flag. For the same pair with additional measurements include $H(Y|1)-H(Y|0)$ or bound the omitted term. For example 346→340 gives $\ln(4/3)$ on the flag, $-(\ln3)/4$ on the full two-home reading and zero on the three-home reading. A change in [pooled correlations](../volume/README.md) has its own reference and tangent. It is not one of those conditional derivatives.

On a spherical, optically flat static comparison the [rim's return](../../lapse/rim/README.md) gives $L=\pi(T_0^2-T_1^2)$ for two sharp arms whose areas are averaged at fixed volume. The $T_j$ must be proper prompt return times. For a smooth family use the corresponding first derivative. General optical geometry requires the transverse factor or a separate [angular instrument](../angular/README.md). A v5 visit number alone cannot supply this area. The [timing test](../optics/README.md) gives a quantitative resolution target.

## Error transfer

Let $s,a$ be the physical regional entropy and area variations, with the area **change** $a$ opposite in sign to a deficit. If
$$
 |bq-q_*L|\le b e_d,\qquad |s-q|\le e_h,\qquad |a+L|\le e_r ,
$$
then
$$
 |s+\eta a|\le e_h+\eta e_r+e_d=e_s .
$$
This follows by writing $s+\eta a=(s-q)+\eta(a+L)+(q-\eta L)$. In particular $s>e_s$ forces $a<0$. Establishing this reading is enough for the sign on the measured domain even below direct resolution, provided the bounds come from independent evidence.

## What it would take to infer the tensor

For the [ten prescribed probe frames](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1174) the common geometry, proper volume, tetrad, ordinary calibration and material stress have to match. Write $C=4\pi\ell^4/15$. In addition to the three inequalities above, supply
$$
 |s_u-2\pi C T_{uu}|\le e_b,\qquad
 |a_u+C(G_{uu}-\Lambda)|\le e_a .
$$
The [finite theorem](Return.lean) then bounds each component of $G+\Lambda g-(2\pi/\eta)T$ by
$$
 \frac{17}{8}\frac{e_b+\eta e_a+e_h+\eta e_r+e_d}{\eta C}.
$$
The ten-frame condition is about different timelike observers. Ten radii or ten detector settings in one frame cannot replace it. The current results supply conditional outcomes and identify measurements that fail. They leave the proper survey, calibration, physical stress and common-frame inputs open. A continuum assertion needs the error scaling of the original theorem.

## Verify

The direct project route uses the prebuilt OPH module. The lightweight replay below needs a smaller Mathlib cache. [`check.py`](check.py) builds a temporary Lean file containing the full declaration bodies of `Tensor.lean` and `QuantitativeSmallBall.lean` and this implication, with their import headers replaced by the explicitly used Mathlib modules. It skips the independent integral proof in `SmallBall.lean`, which the finite bound does not call. No theorem body is changed. Lean checks the original proofs and the new one together, including the axiom report for `from_records`. From the RER root run

~~~sh
.venv/bin/python -B model/candidate_laws/reciprocal_seam_v5/research/holography/common/nesting/transfer/check.py
~~~

The reported axioms were `propext`, `Classical.choice` and `Quot.sound`.
