# What the twelve port responses force

[Return Vote](README.md) · [Four conditions](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L260-L280) · [Current-algebra theorem](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L381-L449)

**On the declared continuous actuator the Standard Model Lie algebra is forced.** This theorem uses the response and the inner turns in A1 and A2. It requires neither A3 nor a Born sampler.

$$
D(\mathbb R^{12})\simeq\mathfrak u(1)\oplus\mathfrak{su}(2)\oplus\mathfrak{su}(3).
$$

The [repair](law.py) calls this [actuator](instrument.py) for the provisional signs and for the agreed words. It remains open whether the repair selects the entire command family. A discrete vote at one exposure tests only part of it.

## Discharging the four hypotheses

On the complexification of the 13 real slots put $D(v)=\sum_i v_i D_i$. The two integer arrays `A0` and `A1` encode $D_i=A0_i+\phi A1_i$ with $\phi^2=\phi+1$.

| Hypothesis | Evidence on the same actuator |
|---|---|
| Faithful | The map is real-linear by construction. The Gram determinant of the twelve flattened generators is strictly positive by 160-bit interval enclosure. |
| Reversible | Both coefficient arrays are skew-symmetric, checked exactly. Thus $D(v)^*=-D(v)$ for every real setting, and the inverse at exposure $t$ is the answer at $-t$. The [numerical check](CALIBRATION.md#precision-of-the-command) separates this exact identity from the finite precision of the evaluator. |
| Closed | All 144 ordered brackets satisfy $[D_i,D_j]=D(\pi D_i e_j)$ by integer coefficient comparison, where $\pi$ drops slot 13. Bilinearity covers all strengths. |
| Turns are answers | The [pentagon identity](CALIBRATION.md#supplied-command-and-exact-turns) exponentiates opposed strengths into a fivefold turn. Products of at most three such commands cover all 60 proper permutations. Conjugation of both coefficient arrays is checked for each permutation. |

**Independent dimension check.** The equal push has zero angular block and last row $(12,\ldots,12,0)$. The bracket identity makes this nonzero direction central. A setting is central exactly when its angular block vanishes, by injectivity and the same identity. On the first eleven ports the Gram determinant of the angular blocks alone is strictly positive. Hence the centre has dimension exactly one. With compactness from the invariant positive trace form, the compact simple dimensions at most twelve are 3, 8 and 10 as used in the paper. Only $3+8$ sums to eleven. The [Lean theorem](../../../Lean/Screen/SMStructureAdequacySurface.lean#L179-L199) checks the dimension implication given its premises. The compact classification enters separately.

## What can a receiver tell?

At the calibrated hold observers translate the complete two-column words. The [calibration](CALIBRATION.md#readback-and-replay) verifies all 24 commands and the silent exposure. To test an inner turn, conjugate a signed command by an opposed pulse and compare with the directly permuted command on the same probes.

**Why that access matters.** Put $t_0=p-\phi$ at the standard hold. Consider a competing continuous answer $\widetilde D(v)=D(v)+2\pi i v_0 I/t_0$. Every signed single-port pulse at $t_0$ and every zero-duration pulse has exactly its original exponential. That agreement includes every seeded run. Yet this family cannot conjugate port 0 to another port because their traces differ. A half-duration command on port 0 reverses both probe columns relative to the declared family. The [control](test_return_vote.py) checks this distinction.

## Why the global group remains open

On the eleven-dimensional space of port differences, $D(v)$ acts by the adjoint action via the bracket identity. On the equal-port direction and the last slot it acts by a plane rotation proportional to $\sum_i v_i$. The two actions separate because the equal push spans the centre. The connected matrix image on these probes sees only the adjoint images of the simple factors and a circle. The centres of the simply connected simple groups are invisible in the adjoint action. The [group on the matter code](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L669-L692) requires that code and its joint kernel. Identifying transported matter and testing [large loops](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L2020-L2038) are further tasks.

Run `python -m model.candidate_laws.return_vote.instrument` from the repository root to check the calibration and the matrix conditions.
