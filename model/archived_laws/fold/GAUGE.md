# Gauge algebra of the supplied response

[Scorecard](SCORECARD.md) · [Four hypotheses](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L260-L280) · [Current-algebra theorem](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L381-L449)

**The installed real command family has Lie algebra $\mathfrak u(1)\oplus\mathfrak{su}(2)\oplus\mathfrak{su}(3)$.** This is the consequence of the OPH theorem for this apparatus. The input is the full response, even though these particular experiments send only one signed axis.

1. On the complexification of the thirteen slots put $D(v)=\sum_i v_i(A_i+\phi B_i)$ using the two integer arrays in [instrument.py](instrument.py). This is real-linear. The [two-column rank test](test_instrument.py) already separates all twelve infinitesimal directions.
2. The arrays are skew-symmetric. The exponential is unitary, with the opposite exposure as inverse.
3. For every ordered pair the integer coefficient check gives $[D_i,D_j]=D(\pi D_i e_j)$, where $\pi$ removes the last slot. This implies closure by bilinearity.
4. Opposite commands generate pentagonal turns. Their products give all 60 proper permutations. The [exact turn calculation](PROBES.md#supplied-command-and-exact-turns) and coefficient checks implement the required inner action on the same response.

As a dimension check, equal strengths have zero angular block and a nonzero last row. By the bracket identity and injectivity, the centre is exactly the kernel of the angular block. That block has rank eleven. The positive invariant trace form gives a compact algebra. The compact simple dimensions up to eleven used in the paper are 3, 8 and 10. Only 3+8 sums to eleven. [Lean checks the dimension implication](../../../Lean/Screen/SMStructureAdequacySurface.lean#L179-L199) given the classification hypotheses.

The calibrated sign readings do not determine the whole actuator. The [alternative continuous generator](PROBES.md#what-the-signed-commands-leave-open) illustrates the ambiguity. A measured current transported by matter, its representations and the [global group quotient](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L669-L692) all require further records. No coupling or field follows from the sign of a single pulse.
